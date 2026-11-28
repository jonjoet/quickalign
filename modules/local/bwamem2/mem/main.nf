// Single-quote a value for bash (embedded ' becomes '\''). A module-level function,
// because strict syntax cannot call a closure variable like a function.
def shellQuote(Object value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

process BWAMEM2_MEM {
    tag "${meta.id}"
    label 'process_high'
    // Mulled BioContainer (bwa-mem2 2.3 + samtools 1.22.1): the aligner's SAM stream is piped into samtools sort.
    container 'quay.io/biocontainers/mulled-v2-e5d375990341c5aef3c9aff74f96f66f65375ef6:8f3ad900103a4eb7fde71bb8b4841b1f18683f3f-0@sha256:745d77cb2b44de57e403357b1eb96e9c845a43c3ec9e83ed2a8c62a21bd2a8c5'

    input:
    tuple val(meta), path(reads, stageAs: 'input?/*'), path(index, stageAs: 'bwamem2')

    output:
    tuple val(meta), path("${meta.track_id}.bam"), path("${meta.track_id}.bam.bai"), emit: bam
    tuple val(meta), path('versions.yml'),                                           emit: versions

    script:
    def args  = task.ext.args  ?: ''
    def args2 = task.ext.args2 ?: ''
    // Same split as quickalign 0.1.0 allocate_threads(): sort main thread + workers + aligner.
    def total = task.cpus as int
    def sortThreads = total <= 2 ? 0 : Math.max(1, total.intdiv(3))
    def alignThreads = total <= 2 ? 1 : Math.max(1, total - 1 - sortThreads)
    def sample = meta.label.collect { ch -> def code = ch.charAt(0) as int; (ch == '\\' || code < 32 || code == 127) ? ' ' : ch }.join('')
    def rg = "@RG\\tID:${meta.track_id}\\tSM:${sample}\\tPL:ILLUMINA"
    def interleaved = meta.layout == 'interleaved' ? '-p' : ''
    def readArgs = (reads instanceof List ? reads : [reads]).collect { read -> shellQuote(read) }.join(' ')
    def bam = "${meta.track_id}.bam"
    def pairCheck = meta.layout in ['paired', 'interleaved']
        ? "unpaired=\$(samtools view -c -e '!flag.paired || (!flag.read1 == !flag.read2)' ${bam})\n" +
          "    [ \"\$unpaired\" -eq 0 ] || { echo \"quickalign: BWA-MEM2 did not pair \$unpaired records of ${bam}: " +
          "mate names must match and must not repeat on consecutive pairs\" >&2; exit 1; }"
        : ''
    """
    set -euo pipefail
    bwa-mem2 mem -t ${alignThreads} -R ${shellQuote(rg)} ${interleaved} ${args} bwamem2/reference ${readArgs} \\
        | samtools sort -@ ${sortThreads} ${args2} -T sort_tmp -o ${bam} -
    samtools index -b ${bam} ${bam}.bai
    samtools quickcheck -v ${bam}
    samtools view -H ${bam} > header.sam
    awk -F'\\t' '\$1 == "@HD" { for (i = 2; i <= NF; i++) if (\$i == "SO:coordinate") ok = 1 } END { exit !ok }' header.sam \\
        || { echo "quickalign: ${bam} is not coordinate sorted" >&2; exit 1; }
    awk -F'\\t' '\$1 == "@RG" && \$2 == "ID:${meta.track_id}" { ok = 1 } END { exit !ok }' header.sam \\
        || { echo "quickalign: ${bam} lacks its @RG ID:${meta.track_id} header" >&2; exit 1; }

    ${pairCheck}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: \$(bwa-mem2 version 2>/dev/null | tail -n1)
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
