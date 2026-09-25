#!/usr/bin/env nextflow
/*
 * quickalign — align Illumina and Oxford Nanopore read groups to one or more
 * references and publish one portable JBrowse 2 Desktop bundle per reference.
 */

include { QUICKALIGN     } from './workflows/quickalign'
include { validateParams } from './subworkflows/local/utils_quickalign'

workflow {
    main:
    validateParams()
    QUICKALIGN()

    onComplete:
    if (workflow.success) {
        log.info("quickalign complete. Bundles: ${params.outdir}/jbrowse")
    } else {
        log.info("quickalign FAILED. Read the failing task's .command.err in the work directory named above.")
    }
}
