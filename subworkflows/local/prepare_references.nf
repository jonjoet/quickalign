/*
 * Validate and index every reference once. Annotation is prepared only for
 * references with a GFF (meta.has_gff); BWA-MEM2 indexing only for the references
 * in bwa_references (those that receive Illumina read groups when --illumina_aligner
 * is bwa-mem2; none by default). Both are decided before launch. rmeta holds only facts about the reference itself, so assignment
 * changes leave these tasks cached.
 */
include { PREPARE_REFERENCE } from '../../modules/local/prepare_reference/main'
include { SAMTOOLS_FAIDX    } from '../../modules/local/samtools/faidx/main'
include { TABIX_BGZIPTABIX  } from '../../modules/local/tabix/bgziptabix/main'
include { BWAMEM2_INDEX     } from '../../modules/local/bwamem2/index/main'
include { DISPLAY_WINDOWS   } from '../../modules/local/display_windows/main'

workflow PREPARE_REFERENCES {
    take:
    ch_references   // [rmeta{id, fasta_name, gff_name, has_gff}, fasta, gff | []]
    bwa_references  // List<String>: reference ids that need a BWA-MEM2 index

    main:
    PREPARE_REFERENCE(ch_references)
    SAMTOOLS_FAIDX(PREPARE_REFERENCE.out.fasta)
    TABIX_BGZIPTABIX(PREPARE_REFERENCE.out.gff)
    BWAMEM2_INDEX(PREPARE_REFERENCE.out.fasta.filter { meta, _fasta -> meta.id in bwa_references })
    DISPLAY_WINDOWS(PREPARE_REFERENCE.out.contigs)

    // Every reference gets exactly one annotation entry: real files, or [] placeholders.
    ch_annotation = TABIX_BGZIPTABIX.out.gz_tbi.mix(
        PREPARE_REFERENCE.out.fasta
            .filter { meta, _fasta -> !meta.has_gff }
            .map { meta, _fasta -> [meta, [], []] }
    )

    // Each reference's preparation versions, as one list: PREPARE_REFERENCE, SAMTOOLS_FAIDX and
    // DISPLAY_WINDOWS always, TABIX_BGZIPTABIX when annotated, BWAMEM2_INDEX when it is in bwa_references. A wrong count
    // would drop the group, and the failOnMismatch join below turns that into a failed run.
    ch_ref_versions = PREPARE_REFERENCE.out.versions
        .mix(SAMTOOLS_FAIDX.out.versions, TABIX_BGZIPTABIX.out.versions, BWAMEM2_INDEX.out.versions, DISPLAY_WINDOWS.out.versions)
        .map { meta, versions ->
            [groupKey(meta.id, 3 + (meta.has_gff ? 1 : 0) + (meta.id in bwa_references ? 1 : 0)), versions]
        }
        .groupTuple()
        .map { key, versions -> [key.toString(), versions] }

    ch_assets = PREPARE_REFERENCE.out.fasta
        .join(SAMTOOLS_FAIDX.out.fai)
        .join(ch_annotation)
        .join(PREPARE_REFERENCE.out.contigs)
        .map { meta, fasta, fai, gff, tbi, contigs -> [meta.id, meta, fasta, fai, gff, tbi, contigs] }
        .join(ch_ref_versions, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, fasta, fai, gff, tbi, contigs, versions -> [meta, fasta, fai, gff, tbi, contigs, versions] }

    ch_versions = PREPARE_REFERENCE.out.versions
        .mix(SAMTOOLS_FAIDX.out.versions, TABIX_BGZIPTABIX.out.versions, BWAMEM2_INDEX.out.versions, DISPLAY_WINDOWS.out.versions)
        .map { _meta, versions -> versions }

    emit:
    fasta     = PREPARE_REFERENCE.out.fasta   // [rmeta, assembly.fasta]
    fai       = SAMTOOLS_FAIDX.out.fai        // [rmeta, assembly.fasta.fai]
    bwa_index = BWAMEM2_INDEX.out.index       // [rmeta, bwamem2/]
    windows   = DISPLAY_WINDOWS.out.windows   // [rmeta, <ref>.windows.bed]
    assets    = ch_assets                     // [rmeta, fasta, fai, gff.gz|[], tbi|[], contigs.json, [versions.yml]]
    versions  = ch_versions                   // versions.yml files (run-wide collation only)
}
