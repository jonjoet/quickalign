/*
 * Per track: count records per density window in one pass over the BAM (WINDOW_COUNTS), then sample
 * one display BAM per --display_targets value that the track exceeds (SAMTOOLS_DISPLAY; a target the
 * track is already below yields a `not_needed` level record and no BAM) and count, check and record
 * each level (DISPLAY_LEVEL), and full-data coverage (MOSDEPTH -> UCSC_BEDGRAPHTOBIGWIG). With
 * --skip_display_tracks nothing is sampled: DISPLAY_SKIPPED records every level as `skipped` from the
 * window counts, and counts and coverage run as usual. Each track's versions files travel with it
 * (#1 M1/M2). README "Display tracks and coverage" describes the policy.
 */
include { levelTag              } from './utils_quickalign'
include { WINDOW_COUNTS         } from '../../modules/local/window_counts/main'
include { SAMTOOLS_DISPLAY      } from '../../modules/local/samtools/display/main'
include { DISPLAY_SKIPPED       } from '../../modules/local/display_skipped/main'
include { DISPLAY_LEVEL         } from '../../modules/local/display_level/main'
include { MOSDEPTH              } from '../../modules/local/mosdepth/main'
include { UCSC_BEDGRAPHTOBIGWIG } from '../../modules/local/ucsc/bedgraphtobigwig/main'

workflow DISPLAY_TRACKS {
    take:
    ch_tracks   // [tmeta, bam, bai, flagstat, [versions.yml]]
    ch_windows  // [rmeta, <ref>.windows.bed]
    ch_fai      // [rmeta, assembly.fasta.fai]
    policy      // Map: displayPolicy(). targets keep the user's order; skip_display_tracks only routes here

    main:
    ch_bam = ch_tracks
        .map { tmeta, bam, bai, _flagstat, _versions -> [tmeta.reference, tmeta, bam, bai] }
        .combine(ch_windows.map { rmeta, bed -> [rmeta.id, bed] }, by: 0)
        .map { _refId, tmeta, bam, bai, bed -> [tmeta, bam, bai, bed] }
    WINDOW_COUNTS(ch_bam)
    MOSDEPTH(ch_bam.map { tmeta, bam, bai, _bed -> [tmeta, bam, bai] })
    UCSC_BEDGRAPHTOBIGWIG(
        MOSDEPTH.out.bedgraph
            .map { tmeta, bedgraph -> [tmeta.reference, tmeta, bedgraph] }
            .combine(ch_fai.map { rmeta, fai -> [rmeta.id, fai] }, by: 0)
            .map { _refId, tmeta, bedgraph, fai -> [tmeta, bedgraph, fai] }
    )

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
        .join(UCSC_BEDGRAPHTOBIGWIG.out.bigwig.map { tmeta, bigwig -> [tmeta.id, bigwig] }, failOnMismatch: true, failOnDuplicate: true)
        .join(MOSDEPTH.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .join(UCSC_BEDGRAPHTOBIGWIG.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, tmeta, bam, bai, flagstat, versions, densityVersions, levels, displays, levelVersions, bigwig, mosdepthVersions, bigwigVersions ->
            [tmeta, bam, bai, flagstat, levels, displays, bigwig,
             versions + [densityVersions] + levelVersions + [mosdepthVersions, bigwigVersions]]
        }

    ch_versions = WINDOW_COUNTS.out.versions
        .mix(ch_executed_versions, MOSDEPTH.out.versions, UCSC_BEDGRAPHTOBIGWIG.out.versions)
        .map { _meta, versions -> versions }

    emit:
    tracks   = ch_out        // [tmeta, bam, bai, flagstat, [level.tsv], [display bam/bai], <track>.bw, [versions.yml]]
    versions = ch_versions   // versions.yml files (run-wide collation only)
}
