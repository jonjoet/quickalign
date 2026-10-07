process HTSLIB_COMPOSITION_COUNTS {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'

    input:
    tuple val(meta), path(counts, stageAs: 'input/counts.tsv')

    output:
    tuple val(meta), path('counts.tsv.gz'), path('counts.tsv.gz.tbi'), emit: counts
    tuple val(meta), path('counts.provenance.json'), emit: provenance
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    def args = task.ext.args ?: ''
    if (args.toString().trim() != '') { error('HTSLIB_COMPOSITION_COUNTS: unexpected task.ext.args') }
    """
    set -euo pipefail
    bgzip -c input/counts.tsv > counts.tsv.gz
    tabix -s 1 -b 2 -e 2 counts.tsv.gz
    bgzip_version=\$(bgzip --version | sed -n '1s/.* //p')
    tabix_version=\$(tabix --version | sed -n '1s/.* //p')
    test "\$bgzip_version" = '1.22.1'
    test "\$tabix_version" = '1.22.1'
    cat > counts.provenance.json <<END_PROVENANCE
    {"stage":"HTSLIB_COMPOSITION_COUNTS","commands":[["bgzip","-c","input/counts.tsv"],["tabix","-s","1","-b","2","-e","2","counts.tsv.gz"]],"tools":[{"name":"bgzip","version":"\$bgzip_version","image":"${task.container}"},{"name":"tabix","version":"\$tabix_version","image":"${task.container}"}]}
    END_PROVENANCE
    cat > versions.yml <<END_VERSIONS
    "${task.process}":
        bgzip: \$bgzip_version
        tabix: \$tabix_version
    END_VERSIONS
    """
}
