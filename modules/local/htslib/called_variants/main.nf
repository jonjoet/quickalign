process HTSLIB_CALLED_VARIANTS {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'

    input:
    tuple val(meta), path(vcf, stageAs: 'input/accepted.vcf')

    output:
    tuple val(meta), path('accepted.vcf.gz'), path('accepted.vcf.gz.tbi'), path('compress.json'), emit: vcf
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    if ((task.ext.args ?: '').toString().trim().tokenize() != ['-p', 'vcf'])
        error('HTSLIB_CALLED_VARIANTS ext.args must be -p vcf')
    def commands = [['bgzip', '-c', 'input/accepted.vcf'], ['tabix', '-p', 'vcf', 'accepted.vcf.gz']].collect { argv -> [stage: 'HTSLIB_CALLED_VARIANTS', argv: argv] }
    def provenance = groovy.json.JsonOutput.toJson([commands: commands, tools: ['bgzip', 'tabix'].collect { name -> [name: name, version: '1.22.1', image: task.container.toString()] }])
    """
    set -euo pipefail
    bgzip --version > bgzip.version.txt
    tabix --version > tabix.version.txt
    grep -q '^bgzip (htslib) 1.22.1\$' bgzip.version.txt
    grep -q '^tabix (htslib) 1.22.1\$' tabix.version.txt
    bgzip -c input/accepted.vcf > accepted.vcf.gz
    tabix -p vcf accepted.vcf.gz
    cat <<'END_PROVENANCE' > compress.json
    ${provenance}
    END_PROVENANCE
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bgzip: 1.22.1
        tabix: 1.22.1
    END_VERSIONS
    """
}
