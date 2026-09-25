process SAMTOOLS_DENSITY {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'

    input:
    tuple val(meta), path(bam), path(bai), path(windows, stageAs: 'input/windows.bed')

    output:
    tuple val(meta), path("${meta.track_id}.windows.tsv"), emit: windows
    tuple val(meta), path('versions.yml'),                 emit: versions

    script:
    """
    set -euo pipefail
    # Every record overlapping each window, whatever its flags: -g 0x704 clears bedcov's default
    # UNMAP/SECONDARY/QCFAIL/DUP filter, so the count equals samtools view -c, the records JBrowse
    # decodes. A BED (no region strings) keeps any contig name safe. Columns: contig, start, end, count.
    samtools bedcov -c -g 0x704 input/windows.bed ${bam} | cut -f1-3,5 > ${meta.track_id}.windows.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
