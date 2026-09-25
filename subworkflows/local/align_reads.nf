/*
 * Check each read group once, then align it to each reference that
 * ch_assignments pairs it with (the samplesheet's explicit assignment).
 * Illumina -> BWA-MEM2, Nanopore -> minimap2 map-ont; both coordinate-sort and index.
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
    ch_bwa_index    // [rmeta, bwamem2/]  (only references that receive Illumina reads)

    main:
    CHECK_READS(ch_read_groups)
    ch_checked = ch_read_groups
        .join(CHECK_READS.out.report)
        .map { gmeta, reads, _report -> [gmeta.track_id, gmeta, reads] }

    // One element per (read group, assigned reference).
    ch_pairs = ch_assignments
        .combine(ch_checked, by: 0)
        .map { _trackId, refId, gmeta, reads -> [refId, gmeta, reads] }
        .combine(ch_fasta.map { rmeta, fasta -> [rmeta.id, fasta] }, by: 0)
        .map { refId, gmeta, reads, fasta ->
            [gmeta + [id: "${refId}.${gmeta.track_id}".toString(), reference: refId], reads, fasta]
        }
        .branch { tmeta, _reads, _fasta ->
            illumina: tmeta.technology == 'illumina'
            nanopore: true
        }

    ch_bwa_input = ch_pairs.illumina
        .map { tmeta, reads, _fasta -> [tmeta.reference, tmeta, reads] }
        .combine(ch_bwa_index.map { rmeta, index -> [rmeta.id, index] }, by: 0)
        .map { _refId, tmeta, reads, index -> [tmeta, reads, index] }
    BWAMEM2_MEM(ch_bwa_input)
    MINIMAP2_ALIGN(ch_pairs.nanopore)

    ch_bam = BWAMEM2_MEM.out.bam.mix(MINIMAP2_ALIGN.out.bam)
    SAMTOOLS_FLAGSTAT(ch_bam)

    ch_versions = CHECK_READS.out.versions
        .mix(BWAMEM2_MEM.out.versions, MINIMAP2_ALIGN.out.versions, SAMTOOLS_FLAGSTAT.out.versions)

    emit:
    tracks   = ch_bam.join(SAMTOOLS_FLAGSTAT.out.flagstat)   // [tmeta, bam, bai, flagstat]
    versions = ch_versions
}
