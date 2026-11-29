#!/usr/bin/env node
/**
 * Render a quickalign bundle in pinned JBrowse Web 4.3.0 (tests only).
 *   node render_bundle.mjs --bundle DIR --artifacts DIR [--densest] [--expect-full-failure]
 *     [--stranded] [--scaled] [--long-labels] [--grouped] [--width PX]
 * Always: the default view must render every track (reference excepted) with no error.
 * --densest: the default view moved to the first read group's densest window must render.
 * --expect-full-failure: that read group's full BAM alone at that window must fail (track error, page crash or
 *   hang), which proves a fixture is dense enough to need the display track.
 * --stranded: open the signed track and mixed overlay from the tests/stranded_coverage.sh fixture, and
 *   read the signed scores JBrowse used to render the plot at plasmid base 430.
 * --scaled: inspect both scaled signed displays and the individual scaled quantitative track at the same locus.
 * --grouped: check the loaded default IDs, legend lines and colours, then the scores at that locus.
 * Writes <case>.json and <case>.png per case to --artifacts; exits 1 on any unmet expectation.
 */
import { readFileSync, writeFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { serve } from './server.mjs';

const { chromium } = createRequire(import.meta.url)('playwright');
const REFERENCE_TRACK = 'assembly-ReferenceSequenceTrack';
const STRANDED_LOC = 'plasmid:410..480';
const PLATEAU_BASE = 429; // JBrowse coordinates are zero-based in the loaded features.
const padded = text => text + ' '.repeat([...text].length);
const longLabel = 'a long single-end Illumina label';
const LONG_LABEL_EXPECTED = {
  'a-long-single-end-illumina-label:coverage-stranded': {
    [padded(`+ ${longLabel} (single)`)]: 2, [padded(`− ${longLabel} (single)`)]: -1,
  },
  'overlay:coverage-stranded': {
    [padded(`+ ${longLabel} (single)`)]: 2, [padded(`− ${longLabel} (single)`)]: -1,
    [padded('± ont (single)')]: 1,
  },
};
const STRANDED_EXPECTED = {
  'rep:coverage-stranded': { [padded('+ rep (single)')]: 2, [padded('− rep (single)')]: -1 },
  'overlay:coverage-stranded': {
    [padded('+ rep (single)')]: 2, [padded('− rep (single)')]: -1,
    [padded('+ rep.plus (paired)')]: 3, [padded('− rep.plus (paired)')]: -2,
    [padded('+ interleaved (interleaved)')]: 4, [padded('− interleaved (interleaved)')]: -3,
    [padded('± ont (single)')]: 1,
  },
};
const SCALED_REP = { [padded('+ rep (single)')]: Math.fround(2e6 / 3), [padded('− rep (single)')]: Math.fround(-1e6 / 3) };
const SCALED_EXPECTED = {
  'rep:coverage-stranded-scaled': SCALED_REP,
  'overlay:coverage-stranded-scaled': {
    ...SCALED_REP,
    [padded('+ rep.plus (paired)')]: Math.fround(3e6 / 10), [padded('− rep.plus (paired)')]: Math.fround(-2e6 / 10),
    [padded('+ interleaved (interleaved)')]: Math.fround(4e6 / 14), [padded('− interleaved (interleaved)')]: Math.fround(-3e6 / 14),
    [padded('± ont (single)')]: 500000,
  },
};
const SCALED_QUANTITATIVE = 'rep:coverage-scaled';
const SCALED_UNIT = 'depth per million mapped reads';
const TIMEOUT_MS = Number(process.env.RENDER_TIMEOUT_MS || 300000);

function groupedExpectations(reference) {
  const group = 'Biological replicates under the same experimental treatment';
  const signed = (label, color, plus, minus, n) => ['+', '−'].map((sign, i) => ({
    name: padded(`${sign} ${label} · ${group}`), color, score: Math.fround((i === 0 ? plus : minus) * 1e6 / n),
  }));
  const ont = { name: padded('ont · Nanopore'), color: '#959609', score: 500000 };
  const rep = signed('rep', '#458bfe', 2, -1, 3);
  const replicates = 'overlay:group:Replicates';
  const comparison = 'overlay:group:Comparison';
  if (reference === 'ont-only') return { alignment: 'ont', overlays: { [comparison]: [ont] }};
  if (reference === 'mixed') return { alignment: 'rep', overlays: {
    [replicates]: [...rep, ...signed('rep.plus', '#003482', 3, -2, 10), ...signed('interleaved', '#236ade', 4, -3, 14)],
    [comparison]: [...rep, { ...ont, name: padded('± ont · Nanopore') }],
  }};
  if (reference === 'plasmid') {
    const colors = ['#458bfe', '#003482', '#236ade', '#024cb7'];
    const sources = Array.from({ length: 9 }, (_, i) => signed(`replicate-${i + 1}`, colors[i % 4], 2, -1, 3)).flat();
    return { alignment: 'replicate-1', overlays: { [replicates]: sources }};
  }
  throw new Error(`no grouped browser fixture for ${reference}`);
}

function parseArgs(argv) {
  const args = { densest: false, expectFullFailure: false, stranded: false, scaled: false, width: 1600 };
  for (let i = 0; i < argv.length; i += 1) {
    const key = argv[i];
    if (key === '--densest') args.densest = true;
    else if (key === '--stranded') args.stranded = true;
    else if (key === '--scaled') args.scaled = true;
    else if (key === '--long-labels') args.longLabels = true;
    else if (key === '--grouped') args.grouped = true;
    else if (key === '--width') args.width = Number(argv[++i]);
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

async function legendLines(page, names) {
  return page.evaluate(names => [...document.querySelectorAll('svg text')].flatMap(text => {
    const name = text.textContent.trimEnd();
    if (!names.includes(name)) return [];
    const bounds = text.getBoundingClientRect();
    const svg = text.ownerSVGElement.getBoundingClientRect();
    const row = [...text.parentElement.querySelectorAll(':scope > text')].indexOf(text);
    const swatch = text.parentElement.querySelectorAll(':scope > rect')[row + 1];
    const container = text.closest('[data-testid^="trackRenderingContainer-"]');
    return [{
      name, width: bounds.width, color: swatch?.getAttribute('fill'),
      trackId: container?.getAttribute('data-testid').replace('trackRenderingContainer-linearGenomeView-', ''),
      inside: bounds.width > 0 && bounds.height > 0 && bounds.left >= svg.left && bounds.right <= svg.right
        && bounds.top >= svg.top && bounds.bottom <= svg.bottom + 1,
    }];
  }), names);
}

async function render(browser, url, name, artifacts, width, grouped) {
  const page = await browser.newPage({ viewport: { width, height: 1000 } });
  const pageErrors = [];
  let crashed = false;
  page.on('crash', () => { crashed = true; });
  page.on('pageerror', error => pageErrors.push(error.message.slice(0, 200)));
  const started = Date.now();
  const result = { case: name, outcome: 'timeout', forceLoad: false, hangs: 0 };
  const plateauCase = ['stranded', 'scaled', 'long-labels', 'grouped-locus'].includes(name);
  const longNames = name === 'long-labels' && Object.values(LONG_LABEL_EXPECTED).flatMap(Object.keys);
  const legendIds = Object.keys(grouped?.overlays ?? (longNames ? LONG_LABEL_EXPECTED : {}));
  const legendNames = (grouped ? Object.values(grouped.overlays).flat().map(source => source.name) : longNames)
    || [];
  await page.goto(`${url}/?config=/cfg/${name}.json`);
  const probe = () => page.evaluate(({ reference, plateau, showSources }) => {
    const view = window.JBrowseSession?.views?.[0];
    if (!view || !view.tracks.length) return null;
    const parts = [];
    for (const track of view.tracks) {
      const id = track.configuration.trackId;
      if (id === reference) continue;
      const display = track.displays[0];
      for (const part of display.PileupDisplay ? [display.PileupDisplay, display.SNPCoverageDisplay] : [display]) {
        const blocks = [...(part.blockState?.values() || [])];
        const multi = part.type === 'MultiLinearWiggleDisplay';
        const wiggle = multi || part.type === 'LinearWiggleDisplay';
        const features = plateau != null && wiggle ? blocks.flatMap(block => [...(block.features?.values?.() ?? [])]
          .map(feature => typeof feature.toJSON === 'function' ? feature.toJSON() : feature)
          .filter(f => f.refName === 'plasmid' && f.start <= plateau && plateau < f.end)) : [];
        parts.push({
          id, type: part.type, tooLarge: Boolean(part.regionTooLarge),
          error: part.error ? String(part.error).slice(0, 200) : null,
          blockError: blocks.map(block => block.error && String(block.error).slice(0, 200)).find(Boolean) || null,
          filled: blocks.length > 0 && blocks.every(block => block.filled && !block.isRenderingPending),
          ...(wiggle && (showSources || plateau != null) ? {
            title: track.configuration.name.value,
            domain: part.domain,
            scaleType: part.scaleType,
            sources: part.sources?.map(({ name, color }) => ({ name, color })),
            plateau: multi ? Object.fromEntries(features.map(f => [f.source, f.score]))
              : [...new Set(features.map(f => f.score))],
          } : {}),
        });
      }
    }
    return { parts, trackIds: view.tracks.map(track => track.configuration.trackId) };
  }, { reference: REFERENCE_TRACK, plateau: plateauCase ? PLATEAU_BASE : null, showSources: Boolean(grouped) });
  while (Date.now() - started < TIMEOUT_MS) {
    await page.waitForTimeout(2000);
    if (crashed) { result.outcome = 'page-crash'; break; }
    let state;
    try {
      state = await Promise.race([probe(), new Promise((_, reject) => setTimeout(() => reject(new Error('unresponsive')), 20000))]);
    } catch (error) {
      if (crashed) { result.outcome = 'page-crash'; break; }
      if (plateauCase && error.message !== 'unresponsive') {
        result.outcome = 'probe-error';
        result.probeError = error.message;
        break;
      }
      result.hangs += 1;
      if (result.hangs >= 3) { result.outcome = 'hang'; break; }
      continue;
    }
    if (!state) continue;
    result.trackIds = state.trackIds;
    state = state.parts;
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
    if (state.length > 0 && state.every(part => part.filled)) {
      if (legendIds.length) {
        result.legend = await legendLines(page, legendNames.map(name => name.trimEnd()));
        // JBrowse can mark a block filled before mounting its SVG.
        const mounted = legendIds.every(id => result.legend.some(line => line.trackId === id && line.width > 0));
        if (!mounted && Date.now() - started < 15000) continue;
      }
      result.outcome = 'rendered';
      break;
    }
  }
  if (name === 'stranded') result.signed = verifyStranded(result.state);
  if (name === 'long-labels' && result.outcome === 'rendered') {
    const names = longNames.map(name => name.trimEnd());
    result.signed = verifyStranded(result.state, LONG_LABEL_EXPECTED)
      && result.legend.every(line => line.inside)
      && JSON.stringify(result.legend.map(line => line.name).sort()) === JSON.stringify(names.sort());
  }
  if (name === 'scaled' && result.outcome === 'rendered') {
    const single = result.state.find(part => part.id === SCALED_QUANTITATIVE);
    const signed = result.state.filter(part => part.id !== SCALED_QUANTITATIVE);
    const titles = await Promise.all(result.state.map(part =>
      typeof part.title === 'string' && part.title.includes(SCALED_UNIT)
        && page.getByText(part.title, { exact: true }).first().isVisible()));
    result.scaled = verifyStranded(signed, SCALED_EXPECTED) && titles.every(Boolean)
      && single?.type === 'LinearWiggleDisplay' && single.scaleType === 'linear'
      && single.domain?.[0] === 0 && single.domain?.[1] >= 1000000
      && single.plateau.length === 1 && single.plateau[0] === 1000000;
  }
  if (grouped && result.outcome === 'rendered') {
    result.grouped = verifyGrouped(result, grouped, plateauCase);
  }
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

function verifyStranded(state, scores = STRANDED_EXPECTED) {
  const ids = Object.keys(scores);
  if (state?.length !== ids.length) return false;
  return state.every((part, index) => {
    if (part.id !== ids[index] || part.type !== 'MultiLinearWiggleDisplay' || !part.filled
        || part.error || part.blockError || part.scaleType !== 'linear') return false;
    const expected = scores[part.id];
    const sources = Object.keys(expected);
    const depths = Object.values(expected);
    return part.domain?.length === 2 && part.domain.every(Number.isFinite)
      && part.domain[0] < 0 && part.domain[1] > 0
      && part.domain[0] <= Math.min(...depths) && part.domain[1] >= Math.max(...depths)
      && JSON.stringify(part.sources?.map(source => source.name)) === JSON.stringify(sources)
      && new Set(part.sources.map(source => source.color)).size === sources.length
      && Object.keys(part.plateau).length === sources.length
      && sources.every(source => part.plateau[source] === expected[source]);
  });
}

function verifyGrouped(result, { alignment, overlays }, includeScores) {
  const trackIds = [REFERENCE_TRACK, ...Object.keys(overlays), alignment];
  if (JSON.stringify(result.trackIds) !== JSON.stringify(trackIds)) return false;
  return Object.entries(overlays).every(([id, sources]) => {
    const part = result.state.find(item => item.id === id);
    const legend = result.legend.filter(line => line.trackId === id);
    return part?.type === 'MultiLinearWiggleDisplay' && part.sources?.length === sources.length
      && legend.length === sources.length
      && (!includeScores || Object.keys(part.plateau).length === sources.length)
      && sources.every(({ name, color, score }, index) => part.sources[index].name === name
        && part.sources[index].color === color && legend[index].name === name.trimEnd()
        && legend[index].color === color && legend[index].inside && (!includeScores || part.plateau[name] === score));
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
const grouped = args.grouped ? groupedExpectations(manifest.reference.id) : null;
if (grouped) cases.push(['grouped-locus', withView(config, STRANDED_LOC), 'rendered']);
if (args.stranded) cases.push(['stranded', withView(config, STRANDED_LOC,
  [REFERENCE_TRACK, ...Object.keys(STRANDED_EXPECTED)]), 'rendered']);
if (args.longLabels) cases.push(['long-labels', withView(config, STRANDED_LOC,
  [REFERENCE_TRACK, ...Object.keys(LONG_LABEL_EXPECTED)]), 'rendered']);
if (args.scaled) cases.push(['scaled', withView(config, STRANDED_LOC,
  [REFERENCE_TRACK, ...Object.keys(SCALED_EXPECTED), SCALED_QUANTITATIVE]), 'rendered']);
if (args.densest) cases.push(['densest', withView(config, densestLoc, null), 'rendered']);
if (args.expectFullFailure) cases.push(['full-at-densest', withView(config, densestLoc, [REFERENCE_TRACK, first.track_id]), 'failure']);

const server = await serve(args.bundle, new Map(cases.map(([name, cfg]) => [`/cfg/${name}.json`, cfg])));
const browser = await chromium.launch();
let ok = true;
for (const [name, , expected] of cases) {
  const result = await render(browser, server.url, name, args.artifacts, args.width, grouped);
  const met = expected === 'rendered'
    ? result.outcome === 'rendered' && (!['stranded', 'long-labels'].includes(name) || result.signed)
      && (name !== 'scaled' || result.scaled)
      && (!grouped || result.grouped)
    : ['error', 'page-crash', 'hang'].includes(result.outcome);
  ok = ok && met;
  console.log(`${met ? 'ok  ' : 'FAIL'} ${name}: ${result.outcome} (expected ${expected}; ${result.seconds}s${result.forceLoad ? ', force-load clicked' : ''})`);
}
await Promise.race([browser.close(), new Promise(done => setTimeout(done, 10000))]);
await server.close();
process.exit(ok ? 0 : 1);
