process MOSDEPTH {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mosdepth:0.3.14--h87be163_2@sha256:63f50e21185f5ce50fb0b6c6d3b3d4b7e50ab19356096f1045ca2538b739793c'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.track_id}.per-base.bed.gz"), emit: bedgraph
    tuple val(meta), path("${meta.track_id}.mosdepth.summary.txt"), emit: summary
    tuple val(meta), path('versions.yml'),                          emit: versions

    script:
    // --flag 1796 (unmapped, secondary, QC-fail, duplicate) is the coverage contract that
    // qa_bundle.COVERAGE_FLAG_FILTER and COVERAGE_SEMANTICS state in every manifest: keep them in step.
    """
    mosdepth --flag 1796 --threads ${Math.max(0, (task.cpus as int) - 1)} ${meta.track_id} ${bam}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: \$(mosdepth --version 2>&1 | sed 's/mosdepth //')
    END_VERSIONS
    """
}
