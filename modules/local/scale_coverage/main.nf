process SCALE_COVERAGE {
    tag "${meta.id}:${product}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), val(product), path(bedgraph, stageAs: 'input/*'), path(flagstat, stageAs: 'input/*'), val(factor)
    path(scripts, stageAs: 'scripts/*')

    output:
    tuple val(meta), val(product), path("${meta.track_id}.bedgraph.gz"), emit: bedgraph
    tuple val(meta), val(product), path('versions.yml'),                  emit: versions

    script:
    def scaling = factor == '' ? "--flagstat '${flagstat}'" : "--factor '${factor}'"
    """
    python3 scripts/qa_scale_coverage.py --track '${meta.id}' --bedgraph '${bedgraph}' \\
        ${scaling} --output '${meta.track_id}.bedgraph.gz'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
