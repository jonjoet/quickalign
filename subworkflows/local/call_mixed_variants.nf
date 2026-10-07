include { SAMTOOLS_CALLING_INPUT } from '../../modules/local/samtools/calling_input/main'
include { FREEBAYES_CALL } from '../../modules/local/freebayes/call/main'
include { FREEBAYES_SUMMARY } from '../../modules/local/freebayes_summary/main'
include { HTSLIB_CALLED_VARIANTS } from '../../modules/local/htslib/called_variants/main'
include { FREEBAYES_PRODUCTS } from '../../modules/local/freebayes_products/main'

// This boundary receives the complete, normalized schema-1 caller policy, never raw user values.
def validateCallerPolicy(Map policy) {
    def keys = ['min_mapping_quality', 'min_base_quality', 'exclude_flags', 'use_best_n_alleles',
        'haplotype_length', 'min_depth', 'min_alt_count', 'min_alt_strand', 'mode', 'min_alt_fraction',
        'coverage_limit', 'overlap_policy', 'read_group_policy'] as Set
    if (policy.keySet() != keys) error('Caller policy has missing or unknown keys')
    def limits = [min_mapping_quality: [0, 255], min_base_quality: [1, 93], min_depth: [1, 2147483647],
        min_alt_count: [1, 2147483647], min_alt_strand: [0, 2147483647]]
    limits.each { key, bounds ->
        def value = policy[key]
        if (!(value instanceof Integer || value instanceof Long) || value < bounds[0] || value > bounds[1])
            error("Caller policy ${key} must be an integer in ${bounds[0]}..${bounds[1]}")
    }
    if (!(policy.min_alt_fraction instanceof String) || !(policy.min_alt_fraction ==~ /(?:0\.[0-9]{0,11}[1-9]|1)/))
        error('Caller policy min_alt_fraction must be a canonical decimal string')
    [exclude_flags: 1796, use_best_n_alleles: 0, haplotype_length: 3].each { key, value ->
        if (!(policy[key] instanceof Integer || policy[key] instanceof Long) || policy[key] != value)
            error("Caller policy ${key} must be ${value}")
    }
    [mode: 'pooled-continuous', overlap_policy: 'freebayes_native', read_group_policy: 'track_id'].each { key, value ->
        if (!(policy[key] instanceof String) || policy[key] != value) error("Caller policy ${key} must be ${value}")
    }
    if (policy.coverage_limit != null) error('Caller policy coverage_limit must be null')
    return policy
}

workflow CALL_MIXED_VARIANTS {
    take:
    ch_inputs // [tmeta, canonical bam, bai, prepared fasta, fai]
    caller_policy

    main:
    def policy = validateCallerPolicy(caller_policy)
    def filterPolicy = policy.subMap(['min_mapping_quality', 'exclude_flags', 'read_group_policy'])
    def callPolicy = policy.subMap(['min_mapping_quality', 'min_base_quality', 'min_depth', 'min_alt_count',
        'min_alt_fraction', 'mode', 'use_best_n_alleles', 'haplotype_length', 'coverage_limit', 'overlap_policy'])
    def derivedPolicy = policy.subMap(['min_depth', 'min_alt_count', 'min_alt_fraction', 'min_alt_strand'])
    SAMTOOLS_CALLING_INPUT(ch_inputs.map { meta, bam, bai, _fasta, _fai -> [meta, bam, bai, filterPolicy] })
    ch_call = ch_inputs.map { meta, _bam, _bai, fasta, fai -> [meta.id, fasta, fai] }
        .join(SAMTOOLS_CALLING_INPUT.out.bam.map { meta, bam, bai, _provenance -> [meta.id, meta, bam, bai] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, fasta, fai, meta, bam, bai -> [meta, bam, bai, fasta, fai, callPolicy] }
    FREEBAYES_CALL(ch_call)
    ch_summary = FREEBAYES_CALL.out.calls.map { meta, vcf, stderr, _provenance -> [meta.id, meta, vcf, stderr] }
        .join(ch_inputs.map { meta, _bam, _bai, fasta, _fai -> [meta.id, fasta] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, vcf, stderr, fasta -> [meta, vcf, stderr, fasta, derivedPolicy] }
    FREEBAYES_SUMMARY(ch_summary)
    HTSLIB_CALLED_VARIANTS(FREEBAYES_SUMMARY.out.summary.map { meta, vcf, _tsv, _counts, _provenance -> [meta, vcf] })
    ch_versions = SAMTOOLS_CALLING_INPUT.out.versions.map { meta, version -> [meta.id, [version]] }
        .join(FREEBAYES_CALL.out.versions.map { meta, version -> [meta.id, version] }, failOnMismatch: true, failOnDuplicate: true)
        .join(FREEBAYES_SUMMARY.out.versions.map { meta, version -> [meta.id, version] }, failOnMismatch: true, failOnDuplicate: true)
        .join(HTSLIB_CALLED_VARIANTS.out.versions.map { meta, version -> [meta.id, version] }, failOnMismatch: true, failOnDuplicate: true)
        .map { id, filterVersions, callVersion, summaryVersion, compressVersion -> [id, filterVersions + [callVersion, summaryVersion, compressVersion]] }
    ch_products = FREEBAYES_CALL.out.calls.map { meta, vcf, stderr, provenance -> [meta.id, meta, vcf, stderr, provenance] }
        .join(SAMTOOLS_CALLING_INPUT.out.bam.map { meta, _bam, _bai, provenance -> [meta.id, provenance] }, failOnMismatch: true, failOnDuplicate: true)
        .join(FREEBAYES_SUMMARY.out.summary.map { meta, _vcf, tsv, counts, provenance -> [meta.id, tsv, counts, provenance] }, failOnMismatch: true, failOnDuplicate: true)
        .join(HTSLIB_CALLED_VARIANTS.out.vcf.map { meta, vcf, tbi, provenance -> [meta.id, vcf, tbi, provenance] }, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_versions, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, native_vcf, stderr, callProv, filterProv, tsv, counts, summaryProv, vcf, tbi, compressProv, versions ->
            [meta, native_vcf, stderr, tsv, counts, vcf, tbi, filterProv, callProv, summaryProv, compressProv, versions, policy]
        }
    FREEBAYES_PRODUCTS(ch_products)
    ch_results = FREEBAYES_PRODUCTS.out.products
        .map { meta, directory, versions -> [meta.id, meta, directory, versions] }
        .join(FREEBAYES_PRODUCTS.out.versions.map { meta, version -> [meta.id, version] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, directory, versions, packageVersion -> [meta, directory, versions + [packageVersion]] }

    emit:
    products = ch_results
    versions = SAMTOOLS_CALLING_INPUT.out.versions.mix(FREEBAYES_CALL.out.versions, FREEBAYES_SUMMARY.out.versions,
        HTSLIB_CALLED_VARIANTS.out.versions, FREEBAYES_PRODUCTS.out.versions).map { _meta, version -> version }
}
