/*
 * QUICKALIGN — plan the run eagerly from the samplesheets, then prepare
 * references, align each read group to its assigned references, and build one
 * bundle per reference.
 */
include { planRun; checkOutdir } from '../subworkflows/local/utils_quickalign'
include { PREPARE_REFERENCES } from '../subworkflows/local/prepare_references'
include { ALIGN_READS        } from '../subworkflows/local/align_reads'

workflow QUICKALIGN {
    main:
    def plan = planRun()
    checkOutdir(plan.bundles.collect { bmeta -> bmeta.prefix })

    PREPARE_REFERENCES(
        channel.fromList(plan.references),
        plan.bundles.findAll { bmeta -> bmeta.needs_bwa }.collect { bmeta -> bmeta.id }
    )
    ALIGN_READS(
        channel.fromList(plan.groups),
        channel.fromList(plan.assignments),
        PREPARE_REFERENCES.out.fasta,
        PREPARE_REFERENCES.out.bwa_index
    )
}
