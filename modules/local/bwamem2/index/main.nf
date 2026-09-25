process BWAMEM2_INDEX {
    tag "${meta.id}"
    label 'process_high'
    // Single-tool BioContainer; BWAMEM2_MEM's mulled image carries the same bioconda build (bwa-mem2-2.3-he70b90d_0).
    container 'quay.io/biocontainers/bwa-mem2:2.3--he70b90d_0@sha256:374f4b910b4b04d32772fccd4cab1cdcd0758356856a960cfa8b1edebfd38c9f'

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path('bwamem2'),     emit: index
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    mkdir bwamem2
    bwa-mem2 index ${args} -p bwamem2/reference ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: \$(bwa-mem2 version 2>/dev/null | tail -n1)
    END_VERSIONS
    """
}
