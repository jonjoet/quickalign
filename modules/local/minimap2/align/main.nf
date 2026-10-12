// Single-quote a value for bash (embedded ' becomes '\''). A module-level function,
// because strict syntax cannot call a closure variable like a function.
def shellQuote(Object value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

process MINIMAP2_ALIGN {
    tag "${meta.id}"
    label 'process_high'
    // Mulled BioContainer (minimap2 2.31 + samtools 1.23.1), the cc_gcev MINIMAP2_ALIGN_READS pattern:
    // the aligner's SAM stream is piped into samtools sort. No 2.31 + 1.22.1 mulled build exists (2026-09-24).
    container 'quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:b411340b52d82a9c276d87c7a3dcffc880be762f-0@sha256:966a1318a02cc3cda1785ccf62a4db2390e88dd48f303befa6c4a0a89a241a49'

    input:
    tuple val(meta), path(reads, stageAs: 'input?/*'), path(fasta, stageAs: 'reference/*')

    output:
    tuple val(meta), path("${meta.track_id}.bam"), path("${meta.track_id}.bam.bai"), emit: bam
    tuple val(meta), path('versions.yml'),                                           emit: versions

    script:
    def args  = task.ext.args  ?: ''
    def args2 = task.ext.args2 ?: ''
    def total = task.cpus as int
    def sortThreads = total <= 2 ? 0 : Math.max(1, total.intdiv(3))
    def alignThreads = total <= 2 ? 1 : Math.max(1, total - 1 - sortThreads)
    def sample = meta.label.collect { ch -> def code = ch.charAt(0) as int; (ch == '\\' || code < 32 || code == 127) ? ' ' : ch }.join('')
    // Nanopore: map-ont. Illumina: sr -B4. A declared single-end group adds --frag=no (after the preset, which
    // turns fragment mode on), so adjacent reads that share a name are not taken for a pair.
    def illumina = meta.technology == 'illumina'
    def preset = !illumina ? 'map-ont' : meta.layout == 'single' ? 'sr -B4 --frag=no' : 'sr -B4'
    def rg = "@RG\\tID:${meta.track_id}\\tSM:${sample}\\tPL:${illumina ? 'ILLUMINA' : 'ONT'}"
    def readArgs = (reads instanceof List ? reads : [reads]).collect { read -> shellQuote(read) }.join(' ')
    def bam = "${meta.track_id}.bam"
    // minimap2 pairs reads by name, for two files as well: a name repeated on consecutive pairs makes one
    // multi-segment fragment. Every record of a paired group must be exactly read 1 or read 2 of a pair.
    // flag.read1 and flag.read2 are the masked bits (64, 128), hence the negations (tests/mapper.sh checks this).
    def pairCheck = illumina && meta.layout != 'single'
        ? "unpaired=\$(samtools view -c -e '!flag.paired || (!flag.read1 == !flag.read2)' ${bam})\n" +
          "    [ \"\$unpaired\" -eq 0 ] || { echo \"quickalign: minimap2 did not pair \$unpaired records of ${bam}: " +
          "mate names must match and must not repeat on consecutive pairs\" >&2; exit 1; }"
        : ''
    """
    set -euo pipefail
    minimap2 -ax ${preset} -t ${alignThreads} -R ${shellQuote(rg)} ${args} ${shellQuote(fasta)} ${readArgs} \\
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
        minimap2: \$(minimap2 --version 2>&1)
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}
