/*
 * Check each read group once, then align it to each reference that
 * ch_assignments pairs it with (the samplesheet's explicit assignment).
 * Illumina -> minimap2 sr -B4 (or BWA-MEM2 with --illumina_aligner bwa-mem2), Nanopore -> minimap2 map-ont;
 * every route coordinate-sorts and indexes. The aligner choice only routes: it is in no meta map.
 * tmeta is gmeta plus the reference id only, so adding or removing another
 * assignment leaves every existing alignment cached.
 */
include { CHECK_READS       } from '../../modules/local/check_reads/main'
include { BWAMEM2_MEM       } from '../../modules/local/bwamem2/mem/main'
include { MINIMAP2_ALIGN    } from '../../modules/local/minimap2/align/main'
include { SAMTOOLS_FLAGSTAT } from '../../modules/local/samtools/flagstat/main'

workflow ALIGN_READS {
    take:
    ch_read_groups  // [gmeta{id, track_id, label, technology, layout, read_names}, [reads]]
    ch_assignments  // [track_id, reference id]
    ch_fasta        // [rmeta, assembly.fasta]
    ch_bwa_index    // [rmeta, bwamem2/]  (only references that BWA-MEM2 aligns Illumina reads to)
    illumina_aligner // String: 'minimap2' or 'bwa-mem2' (illuminaAligner())

    main:
    CHECK_READS(ch_read_groups)
    ch_checked = ch_read_groups
        .join(CHECK_READS.out.report, failOnMismatch: true, failOnDuplicate: true)
        .join(CHECK_READS.out.versions, failOnMismatch: true, failOnDuplicate: true)
        .map { gmeta, reads, _report, versions -> [gmeta.track_id, gmeta, reads, versions] }

    // One element per (read group, assigned reference). A read group's check versions go with each of its tracks.
    ch_pairs = ch_assignments
        .combine(ch_checked, by: 0)
        .map { _trackId, refId, gmeta, reads, versions -> [refId, gmeta, reads, versions] }
        .combine(ch_fasta.map { rmeta, fasta -> [rmeta.id, fasta] }, by: 0)
        .map { refId, gmeta, reads, versions, fasta ->
            [gmeta + [id: "${refId}.${gmeta.track_id}".toString(), reference: refId], reads, fasta, versions]
        }
    ch_check_versions = ch_pairs.map { tmeta, _reads, _fasta, versions -> [tmeta.id, versions] }
    ch_branched = ch_pairs
        .map { tmeta, reads, fasta, _versions -> [tmeta, reads, fasta] }
        .branch { tmeta, _reads, _fasta ->
            bwa: tmeta.technology == 'illumina' && illumina_aligner == 'bwa-mem2'
            minimap2: true
        }

    ch_bwa_input = ch_branched.bwa
        .map { tmeta, reads, _fasta -> [tmeta.reference, tmeta, reads] }
        .combine(ch_bwa_index.map { rmeta, index -> [rmeta.id, index] }, by: 0)
        .map { _refId, tmeta, reads, index -> [tmeta, reads, index] }
    BWAMEM2_MEM(ch_bwa_input)
    // MINIMAP2_ALIGN picks its preset from the technology and layout: sr -B4 for Illumina, map-ont for Nanopore.
    MINIMAP2_ALIGN(ch_branched.minimap2)

    ch_bam = BWAMEM2_MEM.out.bam.mix(MINIMAP2_ALIGN.out.bam)
    SAMTOOLS_FLAGSTAT(ch_bam)
    ch_aligner_versions = BWAMEM2_MEM.out.versions.mix(MINIMAP2_ALIGN.out.versions)

    ch_tracks = ch_bam
        .map { tmeta, bam, bai -> [tmeta.id, tmeta, bam, bai] }
        .join(SAMTOOLS_FLAGSTAT.out.flagstat.map { tmeta, flagstat -> [tmeta.id, flagstat] }, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_check_versions, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_aligner_versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .join(SAMTOOLS_FLAGSTAT.out.versions.map { tmeta, versions -> [tmeta.id, versions] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, tmeta, bam, bai, flagstat, checkVersions, alignVersions, flagstatVersions ->
            [tmeta, bam, bai, flagstat, [checkVersions, alignVersions, flagstatVersions]]
        }

    ch_versions = CHECK_READS.out.versions
        .mix(BWAMEM2_MEM.out.versions, MINIMAP2_ALIGN.out.versions, SAMTOOLS_FLAGSTAT.out.versions)
        .map { _meta, versions -> versions }

    emit:
    tracks   = ch_tracks     // [tmeta, bam, bai, flagstat, [versions.yml]]
    versions = ch_versions   // versions.yml files (run-wide collation only)
}
