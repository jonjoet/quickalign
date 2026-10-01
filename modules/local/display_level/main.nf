process DISPLAY_LEVEL {
    tag "${meta.id}:${meta.tag}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    // meta = lmeta (tmeta + [target, tag]); `display` is SAMTOOLS_DISPLAY's BAM and index, or nothing.
    tuple val(meta), path(sampled, stageAs: 'input/sampled.tsv'), path(display, stageAs: 'input/display/*', arity: '0..*'), path(windows, stageAs: 'input/windows.bed')

    output:
    tuple val(meta), path("${meta.track_id}.${meta.tag}.level.tsv"), emit: level
    tuple val(meta), path('versions.yml'),                            emit: versions

    script:
    """
    # A built level: count the display BAM over the windows, enforce --display_ceiling and add the display
    # facts. A not_needed level is copied unchanged.
    qa_window_counts.py level --sampled input/sampled.tsv --display-dir input/display --windows input/windows.bed \\
        --tag '${meta.tag}' --reference '${meta.reference}' --out '${meta.track_id}.${meta.tag}.level.tsv'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
