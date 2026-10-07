include { CALL_MIXED_VARIANTS } from './call_mixed_variants'
include { COUNT_COMPOSITION } from './count_composition'

workflow MIXED_POPULATION {
    take:
    ch_tracks // canonical ALIGN_READS [tmeta, bam, bai, flagstat, versions]
    ch_assets // prepared reference assets, per reference (no run-wide barrier)
    policy

    main:
    ch_versions = channel.empty()
    ch_out = ch_tracks.map { meta, _bam, _bai, _flagstat, _versions -> [meta, [], [], []] }
    if (policy.enabled) {
        ch_inputs = ch_tracks.map { meta, bam, bai, _flagstat, _versions -> [meta.reference, meta, bam, bai] }
            .combine(ch_assets.map { meta, fasta, fai, _gff, _tbi, _contigs, _versions -> [meta.id, fasta, fai] }, by: 0)
            .map { _ref, meta, bam, bai, fasta, fai -> [meta, bam, bai, fasta, fai] }
        CALL_MIXED_VARIANTS(ch_inputs, policy.caller)
        COUNT_COMPOSITION(ch_inputs, policy.composition)
        // Anchor each result on the canonical expected IDs, so missing or duplicate products fail closed.
        ch_out = ch_tracks.map { meta, _bam, _bai, _flagstat, _versions -> [meta.id, meta] }
            .join(CALL_MIXED_VARIANTS.out.products.map { meta, directory, versions -> [meta.id, directory, versions] }, failOnMismatch: true, failOnDuplicate: true)
            .join(COUNT_COMPOSITION.out.products.map { meta, directory, versions -> [meta.id, directory, versions] }, failOnMismatch: true, failOnDuplicate: true)
            .map { _id, meta, caller, callerVersions, composition, compositionVersions ->
                [meta, caller, composition, callerVersions + compositionVersions]
            }
        ch_versions = CALL_MIXED_VARIANTS.out.versions.mix(COUNT_COMPOSITION.out.versions)
    }

    emit:
    products = ch_out
    versions = ch_versions
}
