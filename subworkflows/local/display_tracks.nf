/*
 * Per track: count records per density window (SAMTOOLS_DENSITY), then sample one display BAM per
 * --display_targets value that the track exceeds (SAMTOOLS_DISPLAY; a target the track is already
 * below yields a `not_needed` level record and no BAM), and full-data coverage (MOSDEPTH ->
 * UCSC_BEDGRAPHTOBIGWIG). Each track's versions files travel with it (#1 M1/M2). README "Display
 * tracks and coverage" describes the policy.
 */
include { levelTag              } from './utils_quickalign'
include { SAMTOOLS_DENSITY      } from '../../modules/local/samtools/density/main'
include { SAMTOOLS_DISPLAY      } from '../../modules/local/samtools/display/main'
include { MOSDEPTH              } from '../../modules/local/mosdepth/main'
include { UCSC_BEDGRAPHTOBIGWIG } from '../../modules/local/ucsc/bedgraphtobigwig/main'

workflow DISPLAY_TRACKS {
    take:
    ch_tracks   // [tmeta, bam, bai, flagstat, [versions.yml]]
    ch_windows  // [rmeta, <ref>.windows.bed]
    ch_fai      // [rmeta, assembly.fasta.fai]
    targets     // List<Long>: --display_targets in the user's order

    main:
    ch_bam = ch_tracks
        .map { tmeta, bam, bai, _flagstat, _versions -> [tmeta.reference, tmeta, bam, bai] }
        .combine(ch_windows.map { rmeta, bed -> [rmeta.id, bed] }, by: 0)
        .map { _refId, tmeta, bam, bai, bed -> [tmeta, bam, bai, bed] }
    SAMTOOLS_DENSITY(ch_bam)
    MOSDEPTH(ch_bam.map { tmeta, bam, bai, _bed -> [tmeta, bam, bai] })
    UCSC_BEDGRAPHTOBIGWIG(
        MOSDEPTH.out.bedgraph
            .map { tmeta, bedgraph -> [tmeta.reference, tmeta, bedgraph] }
            .combine(ch_fai.map { rmeta, fai -> [rmeta.id, fai] }, by: 0)
            .map { _refId, tmeta, bedgraph, fai -> [tmeta, bedgraph, fai] }
    )

    SAMTOOLS_DISPLAY(
        ch_bam
            .join(SAMTOOLS_DENSITY.out.windows, failOnMismatch: true, failOnDuplicate: true)
            .combine(channel.fromList(targets))
            .map { tmeta, bam, bai, bed, counts, target ->
                [tmeta + [target: target, tag: levelTag(target)], bam, bai, bed, counts]
            }
    )

    // Regroup each track's levels: exactly one per target.
    def nTargets = targets.size()
    ch_levels = SAMTOOLS_DISPLAY.out.level
        .map { lmeta, tsv, files -> [groupKey(lmeta.id, nTargets), tsv, files] }
        .groupTuple()
        .map { key, tsvs, files -> [key.toString(), tsvs, files.flatten()] }
    ch_level_versions = SAMTOOLS_DISPLAY.out.versions
        .map { lmeta, versions -> [groupKey(lmeta.id, nTargets), versions] }
        .groupTuple()
        .map { key, versions -> [key.toString(), versions] }

    ch_out = ch_tracks
        .map { tmeta, bam, bai, flagstat, versions -> [tmeta.id, tmeta, bam, bai, flagstat, versions] }
        .join(SAMTOOLS_DENSITY.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_levels, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_level_versions, failOnMismatch: true, failOnDuplicate: true)
        .join(UCSC_BEDGRAPHTOBIGWIG.out.bigwig.map { tmeta, bigwig -> [tmeta.id, bigwig] }, failOnMismatch: true, failOnDuplicate: true)
        .join(MOSDEPTH.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .join(UCSC_BEDGRAPHTOBIGWIG.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, tmeta, bam, bai, flagstat, versions, densityVersions, levels, displays, levelVersions, bigwig, mosdepthVersions, bigwigVersions ->
            [tmeta, bam, bai, flagstat, levels, displays, bigwig,
             versions + [densityVersions] + levelVersions + [mosdepthVersions, bigwigVersions]]
        }

    ch_versions = SAMTOOLS_DENSITY.out.versions
        .mix(SAMTOOLS_DISPLAY.out.versions, MOSDEPTH.out.versions, UCSC_BEDGRAPHTOBIGWIG.out.versions)
        .map { _meta, versions -> versions }

    emit:
    tracks   = ch_out        // [tmeta, bam, bai, flagstat, [level.tsv], [display bam/bai], <track>.bw, [versions.yml]]
    versions = ch_versions   // versions.yml files (run-wide collation only)
}
