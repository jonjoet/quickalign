process FREEBAYES_SUMMARY {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), path(native_vcf, stageAs: 'input/native.vcf'), path(stderr, stageAs: 'input/native.stderr.log'), path(fasta, stageAs: 'input/assembly.fasta'), val(policy)

    output:
    tuple val(meta), path('derived/accepted.vcf'), path('derived/alleles.tsv.gz'), path('derived/summary.json'), path('summary.provenance.json'), emit: summary
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    if (!(meta.track_id instanceof String) || !(meta.track_id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/))
        error('FREEBAYES_SUMMARY requires safe track_id')
    def policyJson = groovy.json.JsonOutput.toJson(policy)
    def argv = ['qa_freebayes.py', 'summary', '--native', 'input/native.vcf', '--stderr', 'input/native.stderr.log',
        '--fasta', 'input/assembly.fasta', '--sample', meta.track_id.toString(), '--policy', 'policy.json', '--out', 'derived']
    def provenance = groovy.json.JsonOutput.toJson([commands: [[stage: 'FREEBAYES_SUMMARY', argv: argv]], tools: [[name: 'python', version: '__VERSION__', image: task.container.toString()]]])
    """
    set -euo pipefail
    cat <<'END_POLICY' > policy.json
    ${policyJson}
    END_POLICY
    qa_freebayes.py summary --native input/native.vcf --stderr input/native.stderr.log --fasta input/assembly.fasta \\
        --sample '${meta.track_id}' --policy policy.json --out derived
    version=\$(python3 --version | sed 's/Python //')
    cat <<'END_PROVENANCE' | sed "s/__VERSION__/\$version/g" > summary.provenance.json
    ${provenance}
    END_PROVENANCE
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$version
    END_VERSIONS
    """
}
