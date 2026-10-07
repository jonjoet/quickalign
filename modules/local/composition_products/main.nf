process COMPOSITION_PRODUCTS {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), path(counts, stageAs: 'products/counts.tsv.gz'), path(tbi, stageAs: 'products/counts.tsv.gz.tbi'), path(bigwigs, stageAs: 'products/*'), path(summary, stageAs: 'input/summary.json'), path(provenance, stageAs: 'provenance/*')
    val(policy)

    output:
    tuple val(meta), path("${meta.track_id}.composition"), emit: products
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    def args = task.ext.args ?: ''
    if (args.toString().trim() != '') { error('COMPOSITION_PRODUCTS: unexpected task.ext.args') }
    def policy64 = groovy.json.JsonOutput.toJson(policy).bytes.encodeBase64().toString()
    def identity64 = groovy.json.JsonOutput.toJson([reference_id: meta.reference, track_id: meta.track_id, technology: meta.technology, layout: meta.layout]).bytes.encodeBase64().toString()
    def argv = ['qa_composition.py', 'products', '--staged', 'products', '--summary', 'input/summary.json', '--policy-b64', policy64, '--identity-b64', identity64, '--provenance', 'provenance/pileup.provenance.json', 'provenance/summary.provenance.json', 'provenance/counts.provenance.json', 'provenance/bigwig.provenance.json', 'provenance/products.provenance.json', '--out', "${meta.track_id}.composition"]
    def commandJson = groovy.json.JsonOutput.toJson([argv])
    """
    set -euo pipefail
    python_version=\$(python3 --version | sed 's/Python //')
    cat > provenance/products.provenance.json <<END_PROVENANCE
    {"stage":"COMPOSITION_PRODUCTS","commands":${commandJson},"tools":[{"name":"python","version":"\$python_version","image":"${task.container}"}]}
    END_PROVENANCE
    qa_composition.py products --staged products --summary input/summary.json --policy-b64 '${policy64}' --identity-b64 '${identity64}' --provenance provenance/pileup.provenance.json provenance/summary.provenance.json provenance/counts.provenance.json provenance/bigwig.provenance.json provenance/products.provenance.json --out '${meta.track_id}.composition'
    cat > versions.yml <<END_VERSIONS
    "${task.process}":
        python: \$python_version
    END_VERSIONS
    """
}
