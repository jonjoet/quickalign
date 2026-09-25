process DISPLAY_WINDOWS {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), path(contigs, stageAs: 'input/contigs.json')

    output:
    tuple val(meta), path("${meta.id}.windows.bed"), emit: windows
    tuple val(meta), path('versions.yml'),          emit: versions

    script:
    """
    qa_windows.py --contigs input/contigs.json --out '${meta.id}.windows.bed'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
