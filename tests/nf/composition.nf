include { COUNT_COMPOSITION } from '../../subworkflows/local/count_composition'

workflow {
    main:
    // Eager maps are shared across concurrent channel consumers; avoid LazyMap initialization races.
    def records = new groovy.json.JsonSlurperClassic().parseText(file(params.inputs.toString()).text)
    def policy = [min_mapping_quality: params.min_mapping_quality as Integer,
        min_base_quality: params.min_base_quality as Integer, exclude_flags: 1796,
        max_depth_argument: 0, baq: false, count_orphans: true, reverse_del: true,
        overlap_policy: 'htslib_1.22.1_proper_pair_adjustment',
        positions: 'all_reference_positions', fraction_denominator: 'acgt_depth']
    if (params.negative == 'bad_policy') { policy.min_base_quality = 0 }
    if (params.negative == 'caller_key') { policy.min_alt_count = 5 }
    ch_inputs = channel.fromList(records).map { record ->
        [record.meta, file(record.bam, checkIfExists: true), file(record.bai, checkIfExists: true),
         file(record.fasta, checkIfExists: true), file(record.fai, checkIfExists: true)]
    }
    COUNT_COMPOSITION(ch_inputs, policy)
    COUNT_COMPOSITION.out.products.view { meta, product, versions ->
        "composition product: ${meta.id} ${product} owned_versions=${versions.size()}"
    }
    COUNT_COMPOSITION.out.products.map { meta, _product, versions ->
        groovy.json.JsonOutput.toJson([id: meta.id, versions: versions.collect { version -> version.toString() }])
    }.collectFile(name: 'owned-versions.jsonl', storeDir: params.outdir, newLine: true, sort: false)
}
