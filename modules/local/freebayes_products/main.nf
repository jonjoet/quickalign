process FREEBAYES_PRODUCTS {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), path(native_vcf, stageAs: 'input/native.vcf'), path(stderr, stageAs: 'input/native.stderr.log'), path(tsv, stageAs: 'input/alleles.tsv.gz'), path(counts, stageAs: 'input/summary.json'), path(vcf, stageAs: 'input/accepted.vcf.gz'), path(tbi, stageAs: 'input/accepted.vcf.gz.tbi'), path(filter_provenance, stageAs: 'provenance/filter.json'), path(call_provenance, stageAs: 'provenance/call.json'), path(summary_provenance, stageAs: 'provenance/summary.json'), path(compress_provenance, stageAs: 'provenance/compress.json'), path(versions, stageAs: 'upstream_versions/versions??.yml'), val(policy)

    output:
    tuple val(meta), path("${meta.track_id}.caller"), path('upstream_versions/*', includeInputs: true), emit: products
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    def metaJson = groovy.json.JsonOutput.toJson(meta)
    def policyJson = groovy.json.JsonOutput.toJson(policy)
    """
    set -euo pipefail
    cat <<'END_META' > meta.json
    ${metaJson}
    END_META
    cat <<'END_POLICY' > policy.json
    ${policyJson}
    END_POLICY
    qa_freebayes.py products --meta meta.json --policy policy.json --inputs input \\
        --provenance provenance/filter.json provenance/call.json provenance/summary.json provenance/compress.json \\
        --out ${meta.track_id}.caller
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
