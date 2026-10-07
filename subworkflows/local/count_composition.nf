include { SAMTOOLS_COMPOSITION_PILEUP } from '../../modules/local/samtools/composition_pileup/main'
include { COMPOSITION_SUMMARY } from '../../modules/local/composition_summary/main'
include { HTSLIB_COMPOSITION_COUNTS } from '../../modules/local/htslib/composition_counts/main'
include { UCSC_COMPOSITION_BIGWIG } from '../../modules/local/ucsc/composition_bigwig/main'
include { COMPOSITION_PRODUCTS } from '../../modules/local/composition_products/main'

// The complete producer exchange policy is validated before creating any process inputs.
def validateCompositionPolicy(policy) {
    def constants = [exclude_flags: 1796, max_depth_argument: 0, baq: false, count_orphans: true,
        reverse_del: true, overlap_policy: 'htslib_1.22.1_proper_pair_adjustment',
        positions: 'all_reference_positions', fraction_denominator: 'acgt_depth']
    if (!(policy instanceof Map) || policy.keySet() != (constants.keySet() + ['min_mapping_quality', 'min_base_quality']).toSet()) {
        error('Composition policy has missing or unknown keys')
    }
    constants.each { key, value ->
        if (policy[key] != value || (value instanceof Boolean && !(policy[key] instanceof Boolean)) ||
            (value instanceof Number && !(policy[key] instanceof Integer || policy[key] instanceof Long)) ||
            (value instanceof String && !(policy[key] instanceof String))) {
            error("Invalid composition policy ${key}")
        }
    }
    ['min_mapping_quality', 'min_base_quality'].each { key ->
        if (!(policy[key] instanceof Integer || policy[key] instanceof Long)) { error("Invalid composition policy ${key}") }
    }
    if (policy.min_mapping_quality < 0 || policy.min_mapping_quality > 255 || policy.min_base_quality < 1 || policy.min_base_quality > 93) {
        error('Invalid composition quality threshold')
    }
    return policy
}

workflow COUNT_COMPOSITION {
    take:
    ch_inputs  // [tmeta, canonical full BAM, BAI, prepared FASTA, FAI]
    composition_policy

    main:
    def policy = validateCompositionPolicy(composition_policy)
    SAMTOOLS_COMPOSITION_PILEUP(ch_inputs, policy)
    ch_sources = ch_inputs.map { meta, _bam, _bai, fasta, fai -> [meta.id, meta, fasta, fai] }
    COMPOSITION_SUMMARY(
        SAMTOOLS_COMPOSITION_PILEUP.out.pileup.map { meta, pileup -> [meta.id, pileup] }
            .join(ch_sources, failOnMismatch: true, failOnDuplicate: true)
            .map { _id, pileup, meta, fasta, fai -> [meta, pileup, fasta, fai] }, policy)
    HTSLIB_COMPOSITION_COUNTS(COMPOSITION_SUMMARY.out.summary.map { meta, table, _graphs, _summary, _status -> [meta, table] })
    UCSC_COMPOSITION_BIGWIG(
        COMPOSITION_SUMMARY.out.summary.map { meta, _table, graphs, _summary, status -> [meta.id, graphs, status.text.trim()] }
            .join(ch_sources, failOnMismatch: true, failOnDuplicate: true)
            .map { _id, graphs, status, meta, _fasta, fai -> [meta, graphs, fai, status] })
    ch_provenance = SAMTOOLS_COMPOSITION_PILEUP.out.provenance
        .mix(COMPOSITION_SUMMARY.out.provenance, HTSLIB_COMPOSITION_COUNTS.out.provenance, UCSC_COMPOSITION_BIGWIG.out.provenance)
        .map { meta, record -> [groupKey(meta.id, 4), record] }.groupTuple()
        .map { key, records -> [key.toString(), records] }
    COMPOSITION_PRODUCTS(
        HTSLIB_COMPOSITION_COUNTS.out.counts.map { meta, counts, tbi -> [meta.id, meta, counts, tbi] }
            .join(UCSC_COMPOSITION_BIGWIG.out.bigwigs.map { meta, bigwigs -> [meta.id, bigwigs] }, failOnMismatch: true, failOnDuplicate: true)
            .join(COMPOSITION_SUMMARY.out.summary.map { meta, _table, _graphs, summary, _status -> [meta.id, summary] }, failOnMismatch: true, failOnDuplicate: true)
            .join(ch_provenance, failOnMismatch: true, failOnDuplicate: true)
            .map { _id, meta, counts, tbi, bigwigs, summary, records -> [meta, counts, tbi, bigwigs, summary, records] }, policy)
    ch_version_tuples = SAMTOOLS_COMPOSITION_PILEUP.out.versions
        .mix(COMPOSITION_SUMMARY.out.versions, HTSLIB_COMPOSITION_COUNTS.out.versions, UCSC_COMPOSITION_BIGWIG.out.versions, COMPOSITION_PRODUCTS.out.versions)
    ch_owned_versions = ch_version_tuples.map { meta, version -> [groupKey(meta.id, 5), version] }.groupTuple()
        .map { key, versions -> [key.toString(), versions] }
    ch_out = ch_inputs.map { meta, _bam, _bai, _fasta, _fai -> [meta.id, meta] }
        .join(COMPOSITION_PRODUCTS.out.products.map { meta, product -> [meta.id, product] }, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_owned_versions, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, product, versions -> [meta, product, versions] }

    emit:
    products = ch_out
    versions = ch_version_tuples.map { _meta, version -> version }
}
