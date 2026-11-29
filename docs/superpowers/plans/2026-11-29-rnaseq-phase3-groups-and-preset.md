<!--
Approved phase 3 plan (revision r2), copied verbatim from the planner's run directory below.
Planner: Focused Astra Planner (gpt-6.2-astra). Plan review: Opus reviewer (claude-opus-5-5), r1 "approve with changes",
r2 "approve with listed corrections". Planned against 2cd5438 on feature/rnaseq-coverage.
Source: ~/qbk-code/tmp/quickalign/20261129-003547-phase3-plan-3299004/plan-phase3-groups-rnaseq.md
Reviews: ~/qbk-code/tmp/quickalign/20261129-003547-phase3-plan-3299004/review-opus/review-r{1,2}.md

Binding amendments from review r2 (coordinator: take all of them; they override the plan text where they differ):
- C1 (steps 4-6): JBrowse draws 12 px per legend line and clips at the display height (200 px, 16 lines). Grouped
  overlays set `"height": max(200, 12 * len(sources) + 8)` in their display, `sources` being the overlay's subadapters.
  Unit assertions at 8 and 9 stranded members. Existing overlays keep the default height.
- C2 (step 1): the long-label fixture is a new samplesheet (`long-labels.csv`: one single-end Illumina row with a label
  of at least 25 characters, one Nanopore row) in one `add/add` run with its own launch directory. Do not extend
  `collisions.csv`. `render_bundle.mjs` gains a viewport-width argument and a case for this bundle.
- N1 (step 4): no duplicate-`displayId` check; distinct track IDs plus a fixed suffix already give distinct display IDs.
- N2 (step 5): grouped cases must not use `verifyStranded`, which requires one colour per source.
- N3 (step 4): check that `track_id` is a string before testing membership, so a malformed manifest gives
  `ValidationError`.
- N4 (step 6): the colour-repeat and legend sentences appear only in READMEs of bundles with a nonempty projection.
- Coordinator (step 6): the "legend names every line" claim must hold in the browser check of the widest grouped
  fixture (count visible legend lines against sources, not only horizontal bounds). The shipped spec's one-sentence
  "default view" rule stays as written; the README explains the preferred-form difference under `add`.
-->

# Phase 3 implementation plan (r2) · quickalign 0.5.0

Resolve `--rnaseq` defaults before routing so equivalent explicit runs share cached tasks.  
Project `--groups` onto each reference and open its overlays using the existing BigWigs and alignment default.  
Fix clipped signed legends in the unreleased tracks and use the same naming helper for grouped tracks.  
Baseline is clean `feature/rnaseq-coverage` at `2cd5438a267a17b884731d9b63f7afd5cabe4348`. Method changes, TMM, gene/BED tracks, per-group statistics, spliced alignment, bookmarks, hosting and release operations are outside this phase.

## 1. Verified facts

Evidence paths below are relative to `/home/qbk/qbk-code/tmp/quickalign/20261129-003547-phase3-plan-3299004/`.

1. **Parameter resolution.** `scratch/params/run.sh` measured workflow values under Nextflow 26.04.6 with null enum defaults. The review exercised the resolver in `review-opus/params/results.txt`.

| Source | Observed workflow value | Log under `scratch/params/` |
|---|---|---|
| Omitted | Three null enums, Boolean preset `false` | `absent.log` |
| CLI direction, scale, preset | Strings `"reverse"`, `"off"`, `"false"` | `cli.log` |
| `-profile tagged` / `-c extra.config` / both | Both set strings. Extra config wins shared keys, profile-only keys survive | `profile.log`, `config.log`, `combined.log` |
| Both plus `-params-file` | File values win, including quoted `'off'` and Boolean `true` | `paramsfile.log` |
| CLI over file | CLI scale and preset win individually | `override.log` |
| Bare enum or preset / empty CLI argument | String `"true"` | `bare.log`, `empty.log` |
| YAML `null` / `''` / unquoted `off` | Null (can clear profile value) / empty string / Boolean `false` | `types.log`, `null_over_profile.log` |

2. **Bundle inputs.** `readSheet` preserves spaces in labels and skips wholly empty records. `JBROWSE_CONFIG` takes `[bmeta, inputs, contigs, levels]` and base64-encodes the JSON for `val(inputs)`. Compact fixture payloads for `refA/refB/refC` were 1,137/624/954 bytes, with the revised two-member example adding 189/22/189 bytes (`scratch/source/probe.log`, `scratch/source/size-r2.py`, `scratch/source/size-r2.txt`).

3. **Browser.** JBrowse Web 4.3.0 rendered six 200 px multiline overlays in order with scrolling and honoured `adapter.subadapters[].color`. `source` takes precedence over `name`, `group` is metadata, and duplicate source names merge features in the renderer (`scratch/browser/render.json`, `review-opus/browser/probe.json`).

4. **Legends.** Sign-last text clipped a 25-character label. Padded sign-first grouped names showed zero clipping, and a separate probe on existing individual and all-samples signed tracks placed all nine expected, nonzero-width texts inside their SVGs at both 1366 and 1600 px (`review-opus/browser3/probe.log`, `scratch/r2-legend/1366.json`, `scratch/r2-legend/1600.json`).

5. **Forms and colour.** All 279 tested nonempty subsets over nine mode pairs had a member-derived form with available files. The fixed palette’s minimum contrast on white was 3.04:1. Its first shades separated better than r1’s in the reviewer’s deuteranopia simulation, though some cross-group shade pairs remained close (`review-opus/forms/f.txt`, `review-opus/colour/c.txt`).

## 2. Inferences and choices

| Choice | Reason |
|---|---|
| Store resolved settings only | `run.rnaseq` would change bundle hashes for equivalent inputs. |
| Store final colours in the projection | Groovy sees global first appearances before filtering. Python can reconstruct the config without a second palette or a global index map. |
| Preserve sheet order and raw overlay names | Row order lets the author arrange the legend. Distinct raw names survive projection and avoid a collision-allocating slug scheme. The Web probe exercised spaces, case, punctuation and Unicode (`review-opus/browser/probe.json`). |
| Wrap after eight hues or four shades | A colour limit would reject valid runs. The legend identifies every line, including repeats. Colour discrimination on real one-pixel lines and Desktop rendering are inferred from the palette and Web probes. |

## 3. Ordered implementation commits

### 1. Fix existing signed legends in a separate commit

In `bin/qa_bundle.py` add one shared legend-name helper (new). Build the visible text, then return `text + " " * len(text)`. Put one comment there explaining that pinned JBrowse 4.3.0 measures multiline legends at 8 px and draws them at 12 px.

| Existing `series(track, form)` output | Name |
|---|---|
| `stranded` or `stranded_scaled` Illumina | Padded `+ <track.name>` and `− <track.name>`, in plus/minus file order |
| Same forms, Nanopore fallback | Padded `± <track.name>`, one same-unit unstranded file |
| `unstranded` or `unstranded_scaled` | Preserve existing name bytes, including whitespace |

Update the sign descriptions in `README.md` and `_coverage_readme`, and the exact-name expectations in `tests/unit/test_build_bundle.py`, `tests/integration/check_stranded_coverage.py` and `tests/browser/render_bundle.mjs`. Keep viewer-assigned colours on these tracks.

**Check** `bash tests/unit/run_unit.sh tests/unit/test_build_bundle.py && bash tests/stranded_coverage.sh`. In a long-label fixture render both existing signed track types, check full padded source keys and signed scores, and require every expected legend text to have positive width and lie inside its owning SVG at 1366 and 1600 px.

### 2. Resolve the preset eagerly

Declare `rnaseq = false` (new) and the three coverage enums as `null` in `nextflow.config` and `tests/nf/nextflow.config`. Extend the module-level `strandedCoveragePolicy()` in `subworkflows/local/utils_quickalign/main.nf`, the sole production reader of these params. Keep `validateParams()` in `main.nf` and return the existing three resolved fields to routing and `inputs.run`.

| Input | Effective setting or eager error |
|---|---|
| `rnaseq` | Accept Boolean or string true/false. Reject null, empty YAML and other values. |
| Direction missing/null | Preset off gives `none`. Preset on requires explicit `none`, `forward` or `reverse` from any config source, including Nanopore-only runs. |
| Strand mode missing/null | `replace` for preset on with forward/reverse, otherwise `off` |
| Scale mode missing/null | `replace` with preset on, otherwise `off` |
| Explicit enum | `coverageEnum` wins. Reject `none` with strand `add/replace`, bare enums, empty strings and non-string YAML enums. |

Use explicit null tests. `--skip_display_tracks`, `--illumina_aligner` and `--groups` stay independent of the preset.

**Check** `bash tests/lint.sh && bash tests/functions.sh && bash tests/negatives.sh`. Cover explicit `none`, both library directions, preset false, independent overrides, quoted YAML and CLI-over-file precedence in `tests/integration/check_functions.py`.

### 3. Parse and colour the groups sheet before creating channels

Declare optional `groups = null` (new) in both parameter files. In `planRun()`, after `parseReadGroups`, use the existing `readSheet` with the exact header `overlay,group,label`.

| Input | Planner result |
|---|---|
| Omitted/null sheet | Empty list per reference |
| Supplied sheet | Require a nonblank path. Retain CSV/TSV quoting, BOM, CRLF and blank-record handling, including skipping `,,`. |
| Missing file, wrong header, excess fields, zero data rows | Existing eager sheet errors |
| Empty cell on a retained row, including a missing trailing field | Fail with sheet, 1-based data row and field |
| `label` | Match the input label exactly, including case and surrounding spaces. Unknown label fails with row and value. |
| `overlay` and `group` | Trim outer whitespace using the reader’s existing identifier convention. Preserve case and internal text. |
| Repeated `(overlay,label)` | Fail on the second occurrence, even across groups. Allow the same label in another group in another overlay. |
| Duplicate composed `label · group` within an overlay | Fail eagerly with row and ambiguous legend text, including when two distinct field pairs contain the separator. |
| Projection | Skip unassigned members and empty overlays, retain singletons. Use first overlay appearance and within-overlay sheet order, including interleaved groups. |

Assign each distinct group a zero-based row on first appearance run-wide and each distinct label in that group a column on first appearance across overlays. Apply the following **literal table** in Groovy using `row % 8` and `column % 4` before reference filtering.

| Group | Member 1 | Member 2 | Member 3 | Member 4 |
|---|---|---|---|---|
| 1 | `#458bfe` | `#003482` | `#236ade` | `#024cb7` |
| 2 | `#959609` | `#3d3d01` | `#767700` | `#595901` |
| 3 | `#06625f` | `#02a49e` | `#05837e` | `#014441` |
| 4 | `#7525a1` | `#b267e4` | `#9347c2` | `#56017c` |
| 5 | `#7e4503` | `#d07502` | `#a65c03` | `#592e00` |
| 6 | `#d757b3` | `#680052` | `#b43694` | `#930975` |
| 7 | `#06a96f` | `#02472c` | `#028758` | `#056641` |
| 8 | `#c82d40` | `#720119` | `#ec515d` | `#a10128` |

**Check** `bash tests/lint.sh && bash tests/functions.sh && bash tests/negatives.sh`. Exercise each sheet error with `expect_fail` and one through `main.nf` with zero tasks started. Expose the projection via `tests/nf/functions.nf` and assert in `tests/integration/check_functions.py` from planner JSON the exact ordered table, 32 distinct colours, white contrast ≥3:1, both wrap boundaries, cross-reference stability, row order and existing process-meta keys.

### 4. Rebuild grouped tracks and defaults from schema 5

Pass `plan.grouped_overlays` (new), keyed by reference, through `workflows/quickalign.nf` to `subworkflows/local/build_bundles.nf`. Attach only the reference’s list to the existing `inputs` map for `JBROWSE_CONFIG` onward. Keep it out of process meta and reuse existing channels, processes and BigWigs.

| Input | Schema or display output |
|---|---|
| Per-reference sheet content | Required `grouped_overlays: [{name, members: [{track_id, group, color}]}]` (new), or `[]` |
| Overlay members resolved to `BundleTrack` objects | `form = list(_overlay_ids(members))[-1]`. An ONT-only overlay in a mixed bundle gets an unstranded form. |
| Form and title | `<overlay> · coverage` or `<overlay> · stranded coverage`. Append ` · {SCALING_UNIT}` only when scaled. |
| Overlay name | New `trackId` is literal `overlay:group:<name>`. `_check_config_track_ids` rejects duplicate track IDs. Appending the fixed `-MultiLinearWiggleDisplay` suffix to distinct IDs gives distinct display IDs. In the same check reject duplicate explicit `displayId` values across tracks by comparing list and set lengths. |
| Grouped adapters | Reuse `series`’ selected files. Set `group` and `color` on each subadapter and use its `name` as the source. Build text from the original label and file role. Pass `f"{sign} {label} · {group}"` to step 1’s padding helper for `+`, `−` or fallback `±`. For unstranded overlays pad `f"{label} · {group}"` with no sign or leading space. Use the member colour for both Illumina signs. |
| Session | Insert grouped tracks after all-samples forms. Open reference, optional annotation, all projected overlays (otherwise the original first all-samples form), then `tracks[0].default_track_id` if present. Preserve locus and all-samples selector entries. |

Use one Python check from `check_inputs` and `validate_bundle`. Require a list, exact object key sets, nonempty string names/groups, nonempty member lists, known unique track IDs per overlay and `color` fully matching `#[0-9a-f]{6}`.

Thread the record through `config_from_inputs`, `make_config`, `qa_build_bundle.build` and `make_manifest`. Validate by rebuilding the portable config, checking Trix separately, comparing the localized Desktop template and checking all URIs against inventory. The stored colour is the source for reconstruction.

**Check** `bash tests/unit/run_unit.sh tests/unit/test_build_bundle.py && bash tests/lint.sh`. Over all nine mode pairs include ONT-only members in a mixed bundle and assert form, title and every URI. Test raw-name case/punctuation collisions, display IDs, no local overlay, absent alignment default, invalid records, changed colours/order/defaults and coordinated config/template edits against an intact manifest.

### 5. Verify cache reuse, publication and browser defaults

Extend `tests/stranded_coverage.sh` in a separate launch directory using `mixed` and `ont-only` from `tests/lib/make_stranded_coverage.py`. Use two new overlays, `Replicates` with `rep` and `rep.plus` in a group whose legend text exceeds 40 characters, and `Comparison` with `rep` in that group and `ont` in another. Run with `--zip true`, both coverage modes omittable and the preceding published outdir or its copy on warm runs.

| Consecutive transition under `-resume` | Trace and publication assertions |
|---|---|
| Cold explicit `forward/replace/replace` → `--rnaseq true --strandedness forward` | Same hashes and `CACHED` through bundles and ZIPs |
| Add sheet | Only affected bundle stages and downstream consumers may run. Both overlays open on `mixed`, only `Comparison` on `ont-only`. |
| Keep sheet, switch back to equivalent explicit settings | Same hashes, grouped bundles and ZIPs cached |
| Append `interleaved` to `Replicates` in `rep`’s group | Only `mixed` projection changes. ONT config, bundle and ZIP cached. |
| Keep only Illumina members | ONT projection is `[]`. Its config, bundle and ZIP hit the original cache and open the all-samples fallback. |
| Remove sheet | All checked tasks hit cache. Republished directories and ZIPs overwrite the grouped versions and lose stale definitions. |

In `tests/integration/check_rerun.py` assert tags, hashes and statuses for scientific and per-reference tasks, and compare BigWig bytes. Exclude `MAPPING_SUMMARY` and `DUMP_SOFTWARE_VERSIONS` from strict cache assertions, as today (`review-opus/cache/chain.log`).

**Check** `bash tests/stranded_coverage.sh`. Inspect actual default IDs before changing locus in `tests/browser/render_bundle.mjs`, compare colours, swatches, member order, signs and nonzero SVG text bounds, then move only the locus to `plasmid:410..480` and assert both signed scores and same-unit ONT depth. Retain JSON/screenshots for both references and use `check_relocation` to verify nested paths, resolved IDs, colours and names.

### 6. Document and accept 0.5.0

| Surface | Update |
|---|---|
| `nextflow.config`, `tests/unit/test_build_bundle.py` | Set `manifest.version` and fixture `RUN` to `0.5.0`. Assert `application.version` and `run.pipeline_version` in `tests/pipeline.sh`’s capstone. Retain historical mapper-version references. |
| `README.md` | Update overview, quick start, inputs/paths, multi-reference assignment, display/skip/strand/scale defaults, outputs, parameters and Desktop walkthrough. With both modes `add`, the no-sheet default opens raw unstranded coverage while each grouped overlay uses its members’ preferred scaled form, signed when available. |
| `assets/params.example.yaml`, `assets/samplesheets/groups.csv` (new) | Match existing `group1/group2/ont` labels. Comment out the template’s three enum assignments and show an explicit preset direction. |
| `write_readmes`, `README_SAMPLED`, `README_SKIPPED`, `_coverage_readme` | Pass projected overlays. For nonempty projections say “the groups overlays”, list opened titles and locate all-samples overlays in the selector. State “Each group has one hue and each member one shade. After eight hues or four shades, colours repeat. The legend names every line.” Explain `+`, `−` and `±` for signed overlays. For empty projections describe the actual all-samples default. |
| `CLAUDE.md`, `tests/README.md` | Document the resolver, schema, palette, cache and default rules, revised checks, case counts and artifacts. |

**Check** `bash tests/pipeline.sh` and the README walkthrough in final acceptance.

## 4. Final acceptance

1. **Full Verify.** On clean candidate HEAD build the two images from `CLAUDE.md`, record image IDs and retain each script’s exact artifact path with matching `RUN.txt`.

   ```bash
   bash tests/lint.sh && bash tests/unit/run_unit.sh && bash tests/functions.sh &&
   bash tests/sampling.sh && bash tests/window_counts.sh && bash tests/mapper.sh &&
   bash tests/pipeline.sh && bash tests/negatives.sh && bash tests/extreme.sh &&
   bash tests/extreme.sh --skip_display_tracks true && bash tests/strand_depth.sh &&
   bash tests/strand_depth.sh --benchmark && bash tests/stranded_coverage.sh &&
   bash tests/strand_depth.sh --benchmark-full
   ```

2. **Baseline parity.** Compare `make_config()` from an archived `2cd5438a267a17b884731d9b63f7afd5cabe4348` and the candidate over nine strand/scale combinations without either new flag. Transform only the baseline signed subadapter names by step 1’s exact rule, then require complete config equality.

3. **Published parity.** Run both revisions only for defaults and `forward/replace/replace` on identical fixtures covering mixed, ONT-only, annotated and unannotated references without the new flags. Compare tracks, defaults, configs, localized templates, manifest coverage records and BigWig paths/hashes. Allow only the release version, new manifest field and signed-name correction, including its documented wording and derived inventory changes.

4. **README walkthrough.** From fresh launch directories execute the documented CLI and `run.sh` params-file equivalents with two references, stranded Illumina plus Nanopore, `--rnaseq true --strandedness forward` and two grouped overlays. Exercise the shipped example CSV with matching inputs, verify manifests, ZIPs, generated READMEs and relocated sessions, and retain step 5’s legend evidence alongside the commands and clean SHA.

## 5. Open questions

1. None remain after the coordinator’s rulings. Recommend independent sign-off on r2.
