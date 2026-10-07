process COMPOSITION_SUMMARY {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), path(pileup, stageAs: 'input/full.pileup.gz'), path(fasta, stageAs: 'input/assembly.fasta'), path(fai, stageAs: 'input/assembly.fasta.fai')
    val(policy)

    output:
    tuple val(meta), path('summary/counts.tsv'), path('summary/*.bedgraph'), path('summary/summary.json'), path('summary/fraction_status.txt'), emit: summary
    tuple val(meta), path('summary.provenance.json'), emit: provenance
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    def policy64 = groovy.json.JsonOutput.toJson(policy).bytes.encodeBase64().toString()
    def args = task.ext.args ?: ''
    if (args.toString().trim() != '') { error('COMPOSITION_SUMMARY: unexpected task.ext.args') }
    """
    set -euo pipefail
    qa_composition.py summary --pileup input/full.pileup.gz --fasta input/assembly.fasta --fai input/assembly.fasta.fai --policy-b64 '${policy64}' --out summary
    python_version=\$(python3 --version | sed 's/Python //')
    cat > summary.provenance.json <<END_PROVENANCE
    {"stage":"COMPOSITION_SUMMARY","commands":[["qa_composition.py","summary","--pileup","input/full.pileup.gz","--fasta","input/assembly.fasta","--fai","input/assembly.fasta.fai","--policy-b64","${policy64}","--out","summary"]],"tools":[{"name":"python","version":"\$python_version","image":"${task.container}"}]}
    END_PROVENANCE
    cat > versions.yml <<END_VERSIONS
    "${task.process}":
        python: \$python_version
    END_VERSIONS
    """
}
