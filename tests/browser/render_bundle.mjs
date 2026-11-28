#!/usr/bin/env node
/**
 * Render a quickalign bundle in pinned JBrowse Web 4.3.0 (tests only).
 *   node render_bundle.mjs --bundle DIR --artifacts DIR [--densest] [--expect-full-failure] [--stranded]
 * Always: the default view must render every track (reference excepted) with no error.
 * --densest: the default view moved to the first read group's densest window must render.
 * --expect-full-failure: that read group's full BAM alone at that window must fail (track error, page crash or
 *   hang), which proves a fixture is dense enough to need the display track.
 * --stranded: open the signed track and mixed overlay from the tests/stranded_coverage.sh fixture, and
 *   read the signed scores JBrowse used to render the plot at plasmid base 430.
 * Writes <case>.json and <case>.png per case to --artifacts; exits 1 on any unmet expectation.
 */
import { readFileSync, writeFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { serve } from './server.mjs';

const { chromium } = createRequire(import.meta.url)('playwright');
const REFERENCE_TRACK = 'assembly-ReferenceSequenceTrack';
const STRANDED_LOC = 'plasmid:410..480';
const PLATEAU_BASE = 429; // JBrowse coordinates are zero-based in the loaded features.
const STRANDED_EXPECTED = {
  'rep:coverage-stranded': { 'rep (single) +': 2, 'rep (single) −': -1 },
  'overlay:coverage-stranded': {
    'rep (single) +': 2, 'rep (single) −': -1,
    'rep.plus (paired) +': 3, 'rep.plus (paired) −': -2,
    'interleaved (interleaved) +': 4, 'interleaved (interleaved) −': -3,
    'ont (single) (unstranded)': 1,
  },
};
const TIMEOUT_MS = Number(process.env.RENDER_TIMEOUT_MS || 300000);

function parseArgs(argv) {
  const args = { densest: false, expectFullFailure: false, stranded: false };
  for (let i = 0; i < argv.length; i += 1) {
    const key = argv[i];
    if (key === '--densest') args.densest = true;
    else if (key === '--stranded') args.stranded = true;
    else if (key === '--expect-full-failure') args.expectFullFailure = true;
    else if (key === '--bundle' || key === '--artifacts') args[key.slice(2)] = argv[++i];
    else throw new Error(`unknown argument ${key}`);
  }
  if (!args.bundle || !args.artifacts) throw new Error('--bundle and --artifacts are required');
  return args;
}

// The bundle is served under /bundle/: prefix every relative location.
function served(value) {
  if (Array.isArray(value)) return value.map(served);
  if (value && typeof value === 'object') {
    const out = Object.fromEntries(Object.entries(value).map(([key, item]) => [key, served(item)]));
    if (typeof value.uri === 'string') out.uri = `/bundle/${value.uri}`;
    return out;
  }
  return value;
}

function withView(config, loc, tracks) {
  const copy = structuredClone(config);
  const init = copy.defaultSession.views[0].init;
  init.loc = loc;
  if (tracks) init.tracks = tracks;
  return copy;
}

async function render(browser, url, name, artifacts) {
  const page = await browser.newPage({ viewport: { width: 1600, height: 1000 } });
  const pageErrors = [];
  let crashed = false;
  page.on('crash', () => { crashed = true; });
  page.on('pageerror', error => pageErrors.push(error.message.slice(0, 200)));
  const started = Date.now();
  const result = { case: name, outcome: 'timeout', forceLoad: false, hangs: 0 };
  await page.goto(`${url}/?config=/cfg/${name}.json`);
  const probe = () => page.evaluate(({ reference, plateau }) => {
    const view = window.JBrowseSession?.views?.[0];
    if (!view || !view.tracks.length) return null;
    const parts = [];
    for (const track of view.tracks) {
      const id = track.configuration.trackId;
      if (id === reference) continue;
      const display = track.displays[0];
      for (const part of display.PileupDisplay ? [display.PileupDisplay, display.SNPCoverageDisplay] : [display]) {
        const blocks = [...(part.blockState?.values() || [])];
        parts.push({
          id, type: part.type, tooLarge: Boolean(part.regionTooLarge),
          error: part.error ? String(part.error).slice(0, 200) : null,
          blockError: blocks.map(block => block.error && String(block.error).slice(0, 200)).find(Boolean) || null,
          filled: blocks.length > 0 && blocks.every(block => block.filled && !block.isRenderingPending),
          ...(plateau != null && part.type === 'MultiLinearWiggleDisplay' ? {
            domain: part.domain,
            scaleType: part.scaleType,
            sources: part.sources?.map(({ name, color }) => ({ name, color })),
            plateau: Object.fromEntries(blocks.flatMap(block => [...(block.features?.values?.() ?? [])]
              .map(feature => typeof feature.toJSON === 'function' ? feature.toJSON() : feature)
              .filter(f => f.refName === 'plasmid' && f.start <= plateau && plateau < f.end)
              .map(f => [f.source, f.score]))),
          } : {}),
        });
      }
    }
    return parts;
  }, { reference: REFERENCE_TRACK, plateau: name === 'stranded' ? PLATEAU_BASE : null });
  while (Date.now() - started < TIMEOUT_MS) {
    await page.waitForTimeout(2000);
    if (crashed) { result.outcome = 'page-crash'; break; }
    let state;
    try {
      state = await Promise.race([probe(), new Promise((_, reject) => setTimeout(() => reject(new Error('unresponsive')), 20000))]);
    } catch (error) {
      if (crashed) { result.outcome = 'page-crash'; break; }
      if (name === 'stranded' && error.message !== 'unresponsive') {
        result.outcome = 'probe-error';
        result.probeError = error.message;
        break;
      }
      result.hangs += 1;
      if (result.hangs >= 3) { result.outcome = 'hang'; break; }
      continue;
    }
    if (!state) continue;
    result.state = state;
    if (state.some(part => part.tooLarge)) {
      // JBrowse's byte-size guard: click through, as a user would, and record that it appeared.
      const button = page.getByRole('button', { name: /force load/i }).first();
      if (await button.count()) { await button.click().catch(() => {}); result.forceLoad = true; }
      continue;
    }
    const failed = state.filter(part => part.error || part.blockError);
    if (failed.length) { result.outcome = 'error'; result.errors = failed; break; }
    // [].every() is true: a view with no track besides the reference has rendered nothing to judge.
    if (state.length > 0 && state.every(part => part.filled)) { result.outcome = 'rendered'; break; }
  }
  if (name === 'stranded') result.signed = verifyStranded(result.state);
  result.seconds = Math.round((Date.now() - started) / 1000);
  result.pageErrors = pageErrors.slice(0, 10);
  if (!crashed && result.outcome !== 'hang') {
    await Promise.race([page.screenshot({ path: `${artifacts}/${name}.png` }).catch(() => {}),
      new Promise(done => setTimeout(done, 15000))]);
  }
  writeFileSync(`${artifacts}/${name}.json`, JSON.stringify(result, null, 1));
  await Promise.race([page.close().catch(() => {}), new Promise(done => setTimeout(done, 10000))]);
  return result;
}

function verifyStranded(state) {
  const ids = Object.keys(STRANDED_EXPECTED);
  if (state?.length !== ids.length) return false;
  return state.every((part, index) => {
    if (part.id !== ids[index] || part.type !== 'MultiLinearWiggleDisplay' || !part.filled
        || part.error || part.blockError || part.scaleType !== 'linear') return false;
    const expected = STRANDED_EXPECTED[part.id];
    const sources = Object.keys(expected);
    return part.domain?.length === 2 && part.domain.every(Number.isFinite)
      && part.domain[0] < 0 && part.domain[1] > 0
      && JSON.stringify(part.sources?.map(source => source.name)) === JSON.stringify(sources)
      && new Set(part.sources.map(source => source.color)).size === sources.length
      && Object.keys(part.plateau).length === sources.length
      && sources.every(source => part.plateau[source] === expected[source]);
  });
}

const args = parseArgs(process.argv.slice(2));
const manifest = JSON.parse(readFileSync(`${args.bundle}/manifest.json`, 'utf8'));
const config = served(JSON.parse(readFileSync(`${args.bundle}/config.json`, 'utf8')));
const first = manifest.read_groups[0];
const densestWindow = first.full.densest_window;
const densestLoc = `${densestWindow.contig}:${densestWindow.start + 1}..${Math.min(densestWindow.end, densestWindow.start + 100000)}`;
// The failure case goes last: a crashed renderer must not affect the cases that have to render.
const cases = [['default', config, 'rendered']];
if (args.stranded) cases.push(['stranded', withView(config, STRANDED_LOC,
  [REFERENCE_TRACK, ...Object.keys(STRANDED_EXPECTED)]), 'rendered']);
if (args.densest) cases.push(['densest', withView(config, densestLoc, null), 'rendered']);
if (args.expectFullFailure) cases.push(['full-at-densest', withView(config, densestLoc, [REFERENCE_TRACK, first.track_id]), 'failure']);

const server = await serve(args.bundle, new Map(cases.map(([name, cfg]) => [`/cfg/${name}.json`, cfg])));
const browser = await chromium.launch();
let ok = true;
for (const [name, , expected] of cases) {
  const result = await render(browser, server.url, name, args.artifacts);
  const met = expected === 'rendered'
    ? result.outcome === 'rendered' && (name !== 'stranded' || result.signed)
    : ['error', 'page-crash', 'hang'].includes(result.outcome);
  ok = ok && met;
  console.log(`${met ? 'ok  ' : 'FAIL'} ${name}: ${result.outcome} (expected ${expected}; ${result.seconds}s${result.forceLoad ? ', force-load clicked' : ''})`);
}
await Promise.race([browser.close(), new Promise(done => setTimeout(done, 10000))]);
await server.close();
process.exit(ok ? 0 : 1);
