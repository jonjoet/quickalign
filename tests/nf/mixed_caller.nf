include { CALL_MIXED_VARIANTS } from '../../subworkflows/local/call_mixed_variants'

workflow {
    main:
    def inputs = new groovy.json.JsonSlurper().parseText(file(params.inputs.toString()).text)
    def policy = [min_mapping_quality: 20, min_base_quality: 20, exclude_flags: 1796, use_best_n_alleles: 0,
        haplotype_length: 3, min_depth: 20, min_alt_count: 5, min_alt_strand: 0, mode: 'pooled-continuous',
        min_alt_fraction: '0.05', coverage_limit: null, overlap_policy: 'freebayes_native', read_group_policy: 'track_id']
    ch_inputs = channel.fromList(inputs).map { row ->
        // JsonSlurper's LazyMap is unsafe when fanned out onto concurrent operator threads.
        [row.meta.collectEntries { key, value -> [key, value] }, file(row.bam, checkIfExists: true), file(row.bai, checkIfExists: true),
            file(row.fasta, checkIfExists: true), file(row.fai, checkIfExists: true)]
    }
    CALL_MIXED_VARIANTS(ch_inputs, policy)
}
