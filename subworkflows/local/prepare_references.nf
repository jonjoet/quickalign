/*
 * Validate and index every reference once. Annotation is prepared only for
 * references with a GFF (meta.has_gff); BWA-MEM2 indexing only for the references
 * in bwa_references (those that receive Illumina read groups). Both are decided
 * before launch. rmeta holds only facts about the reference itself, so assignment
 * changes leave these tasks cached.
 */
include { PREPARE_REFERENCE } from '../../modules/local/prepare_reference/main'
include { SAMTOOLS_FAIDX    } from '../../modules/local/samtools/faidx/main'
include { TABIX_BGZIPTABIX  } from '../../modules/local/tabix/bgziptabix/main'
include { BWAMEM2_INDEX     } from '../../modules/local/bwamem2/index/main'

workflow PREPARE_REFERENCES {
    take:
    ch_references   // [rmeta{id, fasta_name, gff_name, has_gff}, fasta, gff | []]
    bwa_references  // List<String>: reference ids that need a BWA-MEM2 index

    main:
    PREPARE_REFERENCE(ch_references)
    SAMTOOLS_FAIDX(PREPARE_REFERENCE.out.fasta)
    TABIX_BGZIPTABIX(PREPARE_REFERENCE.out.gff)
    BWAMEM2_INDEX(PREPARE_REFERENCE.out.fasta.filter { meta, _fasta -> meta.id in bwa_references })

    // Every reference gets exactly one annotation entry: real files, or [] placeholders.
    ch_annotation = TABIX_BGZIPTABIX.out.gz_tbi.mix(
        PREPARE_REFERENCE.out.fasta
            .filter { meta, _fasta -> !meta.has_gff }
            .map { meta, _fasta -> [meta, [], []] }
    )

    ch_assets = PREPARE_REFERENCE.out.fasta
        .join(SAMTOOLS_FAIDX.out.fai)
        .join(ch_annotation)
        .join(PREPARE_REFERENCE.out.contigs)

    ch_versions = PREPARE_REFERENCE.out.versions
        .mix(SAMTOOLS_FAIDX.out.versions, TABIX_BGZIPTABIX.out.versions, BWAMEM2_INDEX.out.versions)

    emit:
    fasta     = PREPARE_REFERENCE.out.fasta   // [rmeta, assembly.fasta]
    bwa_index = BWAMEM2_INDEX.out.index       // [rmeta, bwamem2/]
    assets    = ch_assets                     // [rmeta, fasta, fai, gff.gz|[], tbi|[], contigs.json]
    versions  = ch_versions
}
