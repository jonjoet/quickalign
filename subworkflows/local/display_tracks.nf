/*
 * Per track: count records per density window in one pass over the BAM (WINDOW_COUNTS), then sample
 * one display BAM per --display_targets value that the track exceeds (SAMTOOLS_DISPLAY; a target the
 * track is already below yields a `not_needed` level record and no BAM) and count, check and record
 * each level (DISPLAY_LEVEL), and full-data coverage (MOSDEPTH -> UCSC_BEDGRAPHTOBIGWIG). With
 * --skip_display_tracks nothing is sampled: DISPLAY_SKIPPED records every level as `skipped` from the
 * window counts, and counts and coverage run as usual. Each track's versions files travel with it
 * (#1 M1/M2). README "Display tracks and coverage" describes the policy.
 */
include { levelTag; strandEligible } from './utils_quickalign'
include { WINDOW_COUNTS         } from '../../modules/local/window_counts/main'
include { SAMTOOLS_DISPLAY      } from '../../modules/local/samtools/display/main'
include { DISPLAY_SKIPPED       } from '../../modules/local/display_skipped/main'
include { DISPLAY_LEVEL         } from '../../modules/local/display_level/main'
include { MOSDEPTH              } from '../../modules/local/mosdepth/main'
include { SCALE_COVERAGE        } from '../../modules/local/scale_coverage/main'
include { UCSC_BEDGRAPHTOBIGWIG } from '../../modules/local/ucsc/bedgraphtobigwig/main'

include { STRAND_DEPTH } from './strand_depth'

workflow DISPLAY_TRACKS {
    take:
    ch_tracks   // [tmeta, bam, bai, flagstat, [versions.yml]]
    ch_windows  // [rmeta, <ref>.windows.bed]
    ch_fai      // [rmeta, assembly.fasta.fai]
    policy      // Map: displayPolicy(). targets keep the user's order; skip_display_tracks only routes here

    coverage    // Validated coverage policy, used only to route products and select the library
    scaleFactors // Map: reference id -> factors by track ID, or null
    strandDescriptor

    main:
    ch_bam = ch_tracks
        .map { tmeta, bam, bai, _flagstat, _versions -> [tmeta.reference, tmeta, bam, bai] }
        .combine(ch_windows.map { rmeta, bed -> [rmeta.id, bed] }, by: 0)
        .map { _refId, tmeta, bam, bai, bed -> [tmeta, bam, bai, bed] }
    WINDOW_COUNTS(ch_bam)
    MOSDEPTH(ch_bam.map { tmeta, bam, bai, _bed -> [tmeta, bam, bai] })
    ch_by_strand = ch_tracks.map { meta, bam, bai, _flagstat, _versions -> [meta.reference, meta, bam, bai] }
        .combine(ch_fai.map { meta, fai -> [meta.id, fai] }, by: 0)
        .map { _ref, meta, bam, bai, fai -> [meta, bam, bai, fai] }
        .join(MOSDEPTH.out.bedgraph, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_tracks.map { meta, _bam, _bai, flagstat, _versions -> [meta, flagstat] },
              failOnMismatch: true, failOnDuplicate: true)
        .branch { meta, _bam, _bai, _fai, _total, _flagstat ->
            signed: strandEligible(meta, coverage)
            unsigned: true
        }
    STRAND_DEPTH(ch_by_strand.signed.map { meta, bam, bai, fai, total, _flagstat -> [meta, bam, bai, total, fai] },
                 coverage.strandedness, strandDescriptor)
    ch_depth = ch_by_strand.signed.map { meta, _bam, _bai, fai, total, flagstat -> [meta, fai, total, flagstat] }
        .join(STRAND_DEPTH.out.depth, failOnMismatch: true, failOnDuplicate: true)
        .mix(ch_by_strand.unsigned.map { meta, _bam, _bai, fai, total, flagstat -> [meta, fai, total, flagstat, [], []] })
    ch_selected = ch_depth.map { meta, fai, total, flagstat, plus, minus ->
        def streams = [:]
        if (plus == [] || coverage.stranded_coverage == 'add') {
            streams[''] = total
        }
        if (plus != []) {
            streams['plus'] = plus
            streams['minus'] = minus
        }
        [meta, fai, flagstat, streams]
    }
    def scaling = coverage.scaled_coverage != 'off'
    ch_expected = ch_selected.map { meta, _fai, _flagstat, streams ->
        def raw = streams.keySet().toList()
        def scaled = raw.collect { product -> product == '' ? 'scaled' : 'scaled/' + product }
        [meta, (coverage.scaled_coverage == 'replace' ? [] : raw) + (scaling ? scaled : [])]
    }
    ch_convert = coverage.scaled_coverage == 'replace' ? channel.empty()
        : ch_selected.flatMap { meta, fai, _flagstat, streams ->
            streams.collect { product, bedgraph -> [meta, product, bedgraph, fai] }
        }
    ch_scale_versions = channel.empty()
    if (scaling) {
        def binDir = file(strandDescriptor).parent
        ch_scale = ch_selected.flatMap { meta, fai, flagstat, streams ->
            def factor = scaleFactors == null ? '' : scaleFactors[meta.reference][meta.track_id]
            streams.collect { product, bedgraph ->
                [meta, product == '' ? 'scaled' : 'scaled/' + product, bedgraph, factor == '' ? flagstat : [], factor, fai]
            }
        }
        SCALE_COVERAGE(ch_scale.map { meta, product, bedgraph, flagstat, factor, _fai -> [meta, product, bedgraph, flagstat, factor] },
                       [binDir.resolve('qa_scale_coverage.py'), binDir.resolve('qa_common.py')])
        ch_convert = ch_convert.mix(SCALE_COVERAGE.out.bedgraph
            .join(ch_scale.map { meta, product, _bedgraph, _flagstat, _factor, fai -> [meta, product, fai] },
                  by: [0,1], failOnMismatch: true, failOnDuplicate: true))
        ch_scale_versions = SCALE_COVERAGE.out.versions
    }
    UCSC_BEDGRAPHTOBIGWIG(ch_convert)
    ch_bigwigs = UCSC_BEDGRAPHTOBIGWIG.out.bigwig
        .join(UCSC_BEDGRAPHTOBIGWIG.out.versions, by: [0,1], failOnMismatch: true, failOnDuplicate: true)
        .combine(ch_expected, by: 0)
        .map { meta, product, bigwig, version, expected -> [groupKey(meta, expected.size()), product, bigwig, version] }
        .groupTuple(remainder: true)
        .map { key, products, bigwigs, versions -> [key.getGroupTarget(), products, bigwigs, versions] }
        .join(ch_expected, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, products, bigwigs, versions, expected ->
            if (products.size() != expected.size() || products.toSet() != expected.toSet()) {
                throw new IllegalStateException("Coverage products for ${meta.id}: expected ${expected}, found ${products}")
            }
            [meta, expected.collectEntries { product -> [product, bigwigs[products.indexOf(product)]] },
             expected.collect { product -> versions[products.indexOf(product)] }]
        }
    ch_strand_info = STRAND_DEPTH.out.method
        .join(STRAND_DEPTH.out.versions, failOnMismatch: true, failOnDuplicate: true)
        .mix(ch_by_strand.unsigned.map { meta, _bam, _bai, _fai, _total, _flagstat -> [meta, '', []] })
    ch_bigwigs_with_scale_versions = ch_bigwigs.map { meta, bigwigs, versions -> [meta, bigwigs, versions, []] }
    if (scaling) {
        ch_scaled_expected = ch_expected.map { meta, products -> [meta, products.findAll { product -> product.startsWith('scaled') }] }
        ch_scale_grouped = ch_scale_versions
            .combine(ch_scaled_expected, by: 0)
            .map { meta, product, version, expected -> [groupKey(meta, expected.size()), product, version] }
            .groupTuple(remainder: true)
            .map { key, products, versions -> [key.getGroupTarget(), products, versions] }
            .join(ch_scaled_expected, failOnMismatch: true, failOnDuplicate: true)
            .map { meta, products, versions, expected ->
                if (products.size() != expected.size() || products.toSet() != expected.toSet()) {
                    throw new IllegalStateException("Scaler versions for ${meta.id}: expected ${expected}, found ${products}")
                }
                [meta, expected.collect { product -> versions[products.indexOf(product)] }]
            }
        ch_bigwigs_with_scale_versions = ch_bigwigs.join(ch_scale_grouped, failOnMismatch: true, failOnDuplicate: true)
    }
    ch_coverage_products = ch_bigwigs_with_scale_versions
        .join(ch_strand_info, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, bigwigs, versions, scaleVersions, method, strandVersions ->
            [meta.id, bigwigs, method, strandVersions + versions + scaleVersions]
        }

    def targets = policy.targets
    def nTargets = targets.size()
    ch_levels = channel.empty()
    ch_level_versions = channel.empty()
    ch_executed_versions = channel.empty()
    if (policy.skip_display_tracks) {
        // No sampling: one skipped level per target from the window counts alone. Counts and coverage still run.
        DISPLAY_SKIPPED(WINDOW_COUNTS.out.windows, targets)
        ch_levels = DISPLAY_SKIPPED.out.levels.map { meta, files -> [meta.id, files, []] }
        ch_level_versions = DISPLAY_SKIPPED.out.versions.map { meta, versions -> [meta.id, [versions]] }
        ch_executed_versions = DISPLAY_SKIPPED.out.versions
    } else {
        SAMTOOLS_DISPLAY(
            ch_bam
                .join(WINDOW_COUNTS.out.windows, failOnMismatch: true, failOnDuplicate: true)
                .combine(channel.fromList(targets))
                .map { tmeta, bam, bai, _bed, counts, target ->
                    [tmeta + [target: target, tag: levelTag(target)], bam, bai, counts]
                }
        )
        DISPLAY_LEVEL(
            SAMTOOLS_DISPLAY.out.sampled
                .map { lmeta, sampled, files -> [lmeta.reference, lmeta, sampled, files] }
                .combine(ch_windows.map { rmeta, bed -> [rmeta.id, bed] }, by: 0)
                .map { _refId, lmeta, sampled, files, bed -> [lmeta, sampled, files, bed] }
        )

        // Regroup each track's levels: exactly one per target, each with its display BAM (if built).
        ch_levels = DISPLAY_LEVEL.out.level
            .map { lmeta, tsv -> [lmeta.id + ':' + lmeta.tag, lmeta, tsv] }
            .join(SAMTOOLS_DISPLAY.out.sampled.map { lmeta, _sampled, files -> [lmeta.id + ':' + lmeta.tag, files] }, failOnMismatch: true, failOnDuplicate: true)
            .map { _key, lmeta, tsv, files -> [groupKey(lmeta.id, nTargets), tsv, files] }
            .groupTuple()
            .map { key, tsvs, files -> [key.toString(), tsvs, files.flatten()] }
        // Two versions files per level: SAMTOOLS_DISPLAY and DISPLAY_LEVEL.
        ch_level_versions = SAMTOOLS_DISPLAY.out.versions
            .mix(DISPLAY_LEVEL.out.versions)
            .map { lmeta, versions -> [groupKey(lmeta.id, 2 * nTargets), versions] }
            .groupTuple()
            .map { key, versions -> [key.toString(), versions] }
        ch_executed_versions = SAMTOOLS_DISPLAY.out.versions.mix(DISPLAY_LEVEL.out.versions)
    }

    ch_out = ch_tracks
        .map { tmeta, bam, bai, flagstat, versions -> [tmeta.id, tmeta, bam, bai, flagstat, versions] }
        .join(WINDOW_COUNTS.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_levels, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_level_versions, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_coverage_products, failOnMismatch: true, failOnDuplicate: true)
        .join(MOSDEPTH.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, tmeta, bam, bai, flagstat, versions, densityVersions, levels, displays, levelVersions,
               bigwigs, method, coverageVersions, mosdepthVersion ->
            [tmeta, bam, bai, flagstat, levels, displays, bigwigs, method,
             versions + [densityVersions] + levelVersions + [mosdepthVersion] + coverageVersions]
        }

    ch_versions = WINDOW_COUNTS.out.versions
        .mix(ch_executed_versions, MOSDEPTH.out.versions)
        .map { _meta, versions -> versions }
        .mix(UCSC_BEDGRAPHTOBIGWIG.out.versions.map { _meta, _product, version -> version },
             ch_scale_versions.map { _meta, _product, version -> version })
        .mix(STRAND_DEPTH.out.versions.flatMap { _meta, versions -> versions })

    emit:
    tracks   = ch_out        // [tmeta, bam, bai, flagstat, [level.tsv], [display bam/bai], bigwigs by product, method, [versions.yml]]
    versions = ch_versions   // versions.yml files (run-wide collation only)
}
