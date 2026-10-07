process DISPLAY_SKIPPED {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), path(counts, stageAs: 'input/windows.tsv')
    val targets

    output:
    tuple val(meta), path('*.level.tsv', arity: '1..*'), emit: levels
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    """
    qa_display_skipped.py --counts input/windows.tsv --track '${meta.track_id}' \
        --targets '${targets.join(',')}' --seed '${task.ext.seed}' --ceiling '${task.ext.ceiling}' --out .
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
