process WINDOW_COUNTS {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), path(bam), path(bai), path(windows, stageAs: 'input/windows.bed')

    output:
    tuple val(meta), path("${meta.track_id}.windows.tsv"), emit: windows
    tuple val(meta), path('versions.yml'),                 emit: versions

    script:
    """
    # One pass over the BAM: every record overlapping each window, whatever its flags (samtools view -c).
    # Columns: contig, start, end, count, in BED order.
    qa_window_counts.py counts --bam ${bam} --windows input/windows.bed --out ${meta.track_id}.windows.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
