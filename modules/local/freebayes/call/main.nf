process FREEBAYES_CALL {
    tag "${meta.id}"
    label 'process_mixed'
    container 'quay.io/biocontainers/freebayes:1.3.10--h3752d28_1@sha256:212b2e7182fec427e0d6956ac8e9636e87de9a19c92cb7a20326a9ce8f99a9c6'

    input:
    tuple val(meta), path(bam, stageAs: 'input/filtered.bam'), path(bai, stageAs: 'input/filtered.bam.bai'), path(fasta, stageAs: 'input/assembly.fasta'), path(fai, stageAs: 'input/assembly.fasta.fai'), val(policy)

    output:
    tuple val(meta), path('native.vcf'), path('native.stderr.log'), path('call.json'), emit: calls
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    def canonical = "--pooled-continuous --use-best-n-alleles ${policy.use_best_n_alleles} --haplotype-length ${policy.haplotype_length} --min-mapping-quality ${policy.min_mapping_quality} --min-base-quality ${policy.min_base_quality} --min-coverage ${policy.min_depth} --min-alternate-count ${policy.min_alt_count} --min-alternate-fraction ${policy.min_alt_fraction}"
    if ((task.ext.args ?: '').toString().trim().tokenize() != canonical.tokenize())
        error('FREEBAYES_CALL ext.args conflicts with required uncapped pooled-continuous policy')
    def argv = ['freebayes', '--fasta-reference', 'input/assembly.fasta'] + canonical.tokenize() + ['input/filtered.bam']
    def provenance = groovy.json.JsonOutput.toJson([commands: [[stage: 'FREEBAYES_CALL', argv: argv]], tools: [[name: 'freebayes', version: '1.3.10', image: task.container.toString()]]])
    """
    set -euo pipefail
    freebayes --version > freebayes.version.txt 2>&1
    grep -Eq '(^|[^0-9])v?1\\.3\\.10([^0-9]|\$)' freebayes.version.txt \\
        || { echo 'quickalign: unexpected FreeBayes version' >&2; exit 1; }
    freebayes --fasta-reference input/assembly.fasta ${canonical} input/filtered.bam > native.vcf 2> native.stderr.log || { code=\$?; cat native.stderr.log >&2; exit "\$code"; }
    if grep -qi 'could not find sample matching read group' native.stderr.log; then
        echo 'quickalign: FreeBayes could not find sample matching read group despite exit zero' >&2
        exit 1
    fi
    cat <<'END_PROVENANCE' > call.json
    ${provenance}
    END_PROVENANCE
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        freebayes: 1.3.10
    END_VERSIONS
    """
}
