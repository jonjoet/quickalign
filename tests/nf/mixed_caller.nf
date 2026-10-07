include { CALL_MIXED_VARIANTS } from '../../subworkflows/local/call_mixed_variants'

workflow {
    main:
    def inputs = new groovy.json.JsonSlurper().parseText(file(params.inputs.toString()).text)
    def policy = [min_mapping_quality: 20, min_base_quality: 20, exclude_flags: 1796, use_best_n_alleles: 0,
        haplotype_length: 3, min_depth: 20, min_alt_count: 5, min_alt_strand: params.strand.toString() == '1' ? 1 : 0, mode: 'pooled-continuous',
        min_alt_fraction: '0.05', coverage_limit: null, overlap_policy: 'freebayes_native', read_group_policy: 'track_id']
    if (!(params.strand.toString() in ['0', '1'])) error('Harness strand must be 0 or 1')
    def badPolicies = [numeric_string: [min_mapping_quality: '20'], boolean: [min_depth: true],
        extra_key: [extra: 1], fraction_trailing: [min_alt_fraction: '0.050'], policy_cap: [coverage_limit: 100]]
    def policyCase = params.policy_case.toString()
    if (policyCase in badPolicies.keySet()) policy.putAll(badPolicies[policyCase])
    else if (policyCase == 'missing_key') policy.remove('min_depth')
    else if (policyCase == 'fraction_gstring') {
        def fraction = '0.05'
        // Explicit construction avoids Nextflow strict-syntax interpolation yielding a String.
        def fragments = java.lang.reflect.Array.newInstance(''.getClass(), 2)
        fragments[0] = ''
        fragments[1] = ''
        policy.min_alt_fraction = new org.codehaus.groovy.runtime.GStringImpl([fraction].toArray(), fragments)
    }
    else if (policyCase != 'none') error('Unknown harness policy case')
    if (!(params.ext_case.toString() in ['none', 'call_cap', 'call_reorder', 'filter_mask', 'index_bed']))
        error('Unknown harness ext case')
    ch_inputs = channel.fromList(inputs).map { row ->
        // JsonSlurper's LazyMap is unsafe when fanned out onto concurrent operator threads.
        [row.meta.collectEntries { key, value -> [key, value] }, file(row.bam, checkIfExists: true), file(row.bai, checkIfExists: true),
            file(row.fasta, checkIfExists: true), file(row.fai, checkIfExists: true)]
    }
    CALL_MIXED_VARIANTS(ch_inputs, policy)
}
