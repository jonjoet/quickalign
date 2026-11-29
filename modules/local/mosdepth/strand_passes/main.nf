process MOSDEPTH_STRAND_PASSES {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mosdepth:0.3.14--h87be163_2@sha256:63f50e21185f5ce50fb0b6c6d3b3d4b7e50ab19356096f1045ca2538b739793c'

    input:
    tuple val(meta), path(bam), path(bai), val(passes)

    output:
    tuple val(meta), path('*.per-base.bed.gz'), emit: bedgraphs
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    def threads = Math.max(0, (task.cpus as int) - 1)
    def commands = passes.collect { pass ->
        def includeMask = pass.include == null ? '' : "-i ${pass.include} "
        "mosdepth ${includeMask}-F ${pass.exclude} --threads ${threads} ${pass.name} ${bam}"
    }.join('\n    ')
    """
    ${commands}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: \$(mosdepth --version 2>&1 | sed 's/mosdepth //')
    END_VERSIONS
    """
}
