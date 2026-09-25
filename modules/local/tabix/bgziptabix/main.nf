process TABIX_BGZIPTABIX {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'

    input:
    tuple val(meta), path(gff)

    output:
    tuple val(meta), path('features.gff3.gz'), path('features.gff3.gz.tbi'), emit: gz_tbi
    tuple val(meta), path('versions.yml'),                                   emit: versions

    script:
    """
    bgzip -c ${gff} > features.gff3.gz
    tabix -f -p gff features.gff3.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bgzip: \$(bgzip --version | head -n1 | sed 's/^bgzip (htslib) //')
        tabix: \$(tabix --version | head -n1 | sed 's/^tabix (htslib) //')
    END_VERSIONS
    """
}
