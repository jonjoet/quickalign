#!/usr/bin/env node
/**
 * Render a quickalign bundle in pinned JBrowse Web 4.3.0 (tests only).
 *   node render_bundle.mjs --bundle DIR --artifacts DIR [--densest] [--expect-full-failure]
 * Always: the default view must render every track (reference excepted) with no error.
 * --densest: the default view moved to the first read group's densest window must render.
 * --expect-full-failure: that read group's full BAM alone at that window must fail (track error, page crash or
 *   hang), which proves a fixture is dense enough to need the display track.
 * Writes <case>.json and <case>.png per case to --artifacts; exits 1 on any unmet expectation.
 */
import { readFileSync, writeFileSync, existsSync } from 'node:fs';
import { createRequire } from 'node:module';
import { serve } from './server.mjs';

const { chromium } = createRequire(import.meta.url)('playwright');
const REFERENCE_TRACK = 'assembly-ReferenceSequenceTrack';
const TIMEOUT_MS = Number(process.env.RENDER_TIMEOUT_MS || 300000);

function parseArgs(argv) {
  const args = { densest: false, expectFullFailure: false };
  for (let i = 0; i < argv.length; i += 1) {
    const key = argv[i];
    if (key === '--mixed') args.mixed = true;
    else if (key === '--densest') args.densest = true;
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

async function render(browser, url, name, artifacts, checks) {
  const page = await browser.newPage({ viewport: { width: 1600, height: 1000 } });
  const pageErrors = [];
  const requests = [];
  page.on('request', request => requests.push(request.url()));
  let crashed = false;
  page.on('crash', () => { crashed = true; });
  page.on('pageerror', error => pageErrors.push(error.message.slice(0, 200)));
  const started = Date.now();
  const result = { case: name, outcome: 'timeout', forceLoad: false, hangs: 0 };
  await page.goto(`${url}/?config=/cfg/${name}.json`);
  const probe = () => page.evaluate(reference => {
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
        });
      }
    }
    return parts;
  }, REFERENCE_TRACK);
  while (Date.now() - started < TIMEOUT_MS) {
    await page.waitForTimeout(2000);
    if (crashed) { result.outcome = 'page-crash'; break; }
    let state;
    try {
      state = await Promise.race([probe(), new Promise((_, reject) => setTimeout(() => reject(new Error('unresponsive')), 20000))]);
    } catch {
      if (crashed) { result.outcome = 'page-crash'; break; }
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
    if (state.length > 0 && state.every(part => part.filled)) { result.outcome = 'rendered'; break; }
  }
  try {
  if (checks && result.outcome === 'rendered') {
    result.requests = requests.filter(url => url.includes('/bundle/'));
    if (result.requests.some(url => /\.bam(?:\?|$)/.test(url))) throw new Error(`${name}: mixed-only view fetched a BAM`);
    result.features = await page.evaluate(async ({ tracks, region }) => {
      const session = window.JBrowseSession;
      const output = {};
      for (const trackId of tracks) {
        const track = session.views[0].tracks.find(t => t.configuration.trackId === trackId);
        const adapterConfig = JSON.parse(JSON.stringify(track.configuration.adapter));
        output[trackId] = await session.rpcManager.call('mixed-acceptance', 'CoreGetFeatures', {
          adapterConfig, regions: [region], sessionId: 'mixed-acceptance',
        });
      }
      return output;
    }, checks);
    if (checks.truth) {
      const { truth, variants, composition, depth } = checks;
      const features = result.features[variants].map(f => f.data || f);
      for (const row of truth.accepted) {
        const match = features.find(f => Number(f.start) === Number(row.pos) - 1 && f.REF === row.ref &&
          (Array.isArray(f.ALT) ? f.ALT.includes(row.alt) : f.ALT === row.alt));
        if (!match) throw new Error(`${name}: missing accepted allele ${JSON.stringify(row)} in ${JSON.stringify(features)}`);
        const info = match.INFO || match.info;
        for (const [key, value] of Object.entries({ QA_DP: row.dp, QA_RO: row.ro, QA_SOURCE_RECORD: row.source_record, QA_SOURCE_ALT: row.source_alt, QA_AO: row.ao, QA_SAF: row.alt_forward, QA_SAR: row.alt_reverse, QA_AF: row.observed_alt_fraction })) {
          const actual = Array.isArray(info[key]) ? info[key][0] : info[key];
          if (Math.abs(Number(actual) - Number(value)) > 1e-6) throw new Error(`${name}: ${key} differs`);
        }
      }
      if (!truth.accepted.length && features.length) throw new Error(`${name}: no-call track contains features`);
      const pos = truth.position - 1;
      const total = Object.values(truth.bases).reduce((a,b) => a+b, 0);
      const depths = result.features[depth].map(f => f.data || f).filter(f => f.start <= pos && f.end > pos);
      if (!depths.length || depths.some(f => Math.abs(f.score-total) > 1e-5)) throw new Error(`${name}: wrong depth at ${pos}`);
      if (composition) {
        const values = result.features[composition].map(f => f.data || f).filter(f => f.start <= pos && f.end > pos);
        if (values.length !== 4) throw new Error(`${name}: expected four fraction features, got ${JSON.stringify(values)}`);
        for (const f of values) {
          const base = f.source || f.name;
          if (!(base in truth.bases) || Math.abs(f.score-truth.bases[base]/total) > 1e-6) throw new Error(`${name}: wrong fraction ${JSON.stringify(f)}`);
        }
      }
    }
  }
  } catch (error) { result.outcome = 'assertion-error'; result.assertion = String(error); }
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

const args = parseArgs(process.argv.slice(2));
const manifest = JSON.parse(readFileSync(`${args.bundle}/manifest.json`, 'utf8'));
const config = served(JSON.parse(readFileSync(`${args.bundle}/config.json`, 'utf8')));
const first = manifest.read_groups[0];
const densestWindow = first.full.densest_window;
const densestLoc = `${densestWindow.contig}:${densestWindow.start + 1}..${Math.min(densestWindow.end, densestWindow.start + 100000)}`;
// The failure case goes last: a crashed renderer must not affect the cases that have to render.
const cases = [['default', config, 'rendered']];
if (args.densest) cases.push(['densest', withView(config, densestLoc, null), 'rendered']);
if (args.mixed) {
  const truth = existsSync(`${args.bundle}/browser-truth.json`) ? JSON.parse(readFileSync(`${args.bundle}/browser-truth.json`, 'utf8')) : {};
  for (const group of manifest.read_groups) {
    if (group.mixed_population) {
      const t = group.mixed_population.tracks;
      const tracks = [t.variants, t.composition, t.composition_depth].filter(Boolean);
      const locus = truth[group.track_id];
      const region = locus ? { assemblyName: 'assembly', refName: locus.contig, start: locus.start, end: locus.end } :
        { assemblyName: 'assembly', refName: group.full.densest_window.contig, start: group.full.densest_window.start,
          end: Math.min(group.full.densest_window.end, group.full.densest_window.start + 1000) };
      cases.push([`mixed-${group.track_id}`, withView(config, `${region.refName}:${region.start+1}..${region.end}`, [REFERENCE_TRACK, ...tracks]),
        'rendered', { tracks, region, truth: locus, variants: t.variants, composition: t.composition, depth: t.composition_depth }]);
    }
  }
}
if (args.expectFullFailure) cases.push(['full-at-densest', withView(config, densestLoc, [REFERENCE_TRACK, first.track_id]), 'failure']);

const server = await serve(args.bundle, new Map(cases.map(([name, cfg]) => [`/cfg/${name}.json`, cfg])));
const browser = await chromium.launch();
let ok = true;
for (const [name, , expected, checks] of cases) {
  const result = await render(browser, server.url, name, args.artifacts, checks);
  const met = expected === 'rendered' ? result.outcome === 'rendered' : ['error', 'page-crash', 'hang'].includes(result.outcome);
  ok = ok && met;
  if (result.assertion) console.log(result.assertion);
  console.log(`${met ? 'ok  ' : 'FAIL'} ${name}: ${result.outcome} (expected ${expected}; ${result.seconds}s${result.forceLoad ? ', force-load clicked' : ''})`);
}
await Promise.race([browser.close(), new Promise(done => setTimeout(done, 10000))]);
await server.close();
process.exit(ok ? 0 : 1);
