process SAMTOOLS_FLAGSTAT {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.track_id}.flagstat.txt"), emit: flagstat
    tuple val(meta), path('versions.yml'),                  emit: versions

    script:
    """
    samtools flagstat -@ ${Math.max(0, (task.cpus as int) - 1)} ${bam} > ${meta.track_id}.flagstat.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
