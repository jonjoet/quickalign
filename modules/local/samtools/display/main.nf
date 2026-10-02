process SAMTOOLS_DISPLAY {
    tag "${meta.id}:${meta.tag}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'

    input:
    // meta = tmeta + [target: Long, tag: levelTag(target)]; the seed and ceiling come from task.ext.
    tuple val(meta), path(bam), path(bai), path(counts, stageAs: 'input/windows.tsv')

    output:
    // A partial level record; DISPLAY_LEVEL counts the display BAM, checks the ceiling and completes it.
    tuple val(meta), path("${meta.track_id}.${meta.tag}.sampled.tsv"), path('display/*', arity: '0..*'), emit: sampled
    tuple val(meta), path('versions.yml'),                                                                emit: versions

    script:
    def threads = Math.max(0, (task.cpus as int) - 1)
    def prefix = "${meta.track_id}.${meta.tag}"
    """
    set -euo pipefail
    mkdir display
    # The first row with the largest count, so ties break in BED order and the result is deterministic.
    densest() { awk -F'\\t' 'NR == 1 || \$4 > max { max = \$4; row = \$0 } END { print row }' "\$1"; }
    IFS=\$'\\t' read -r src_contig src_start src_end src_count <<< "\$(densest input/windows.tsv)"
    {
        printf 'track_id\\t%s\\ntarget\\t%s\\nceiling\\t%s\\nseed\\t%s\\n' '${meta.track_id}' '${meta.target}' '${task.ext.ceiling}' '${task.ext.seed}'
        printf 'source_contig\\t%s\\nsource_start\\t%s\\nsource_end\\t%s\\nsource_count\\t%s\\n' \\
            "\$src_contig" "\$src_start" "\$src_end" "\$src_count"
    } > level.tmp
    if [ "\$src_count" -le ${meta.target} ]; then
        printf 'status\\tnot_needed\\n' >> level.tmp
    else
        p=\$(awk -v t=${meta.target} -v d="\$src_count" 'BEGIN { printf "%.10f", t / d }')
        out=display/${prefix}.bam
        # Selection hashes the read name: a template's records are kept or dropped together, and
        # levels sampled with one seed are nested (tests/sampling.sh).
        samtools view -@ ${threads} --subsample-seed ${task.ext.seed} --subsample "\$p" -b -o "\$out" ${bam}
        samtools index "\$out" "\$out.bai"
        printf 'status\\tbuilt\\nprobability\\t%s\\n' "\$p" >> level.tmp
    fi
    mv level.tmp ${prefix}.sampled.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
