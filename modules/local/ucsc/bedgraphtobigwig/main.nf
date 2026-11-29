process UCSC_BEDGRAPHTOBIGWIG {
    tag "${product == '' ? meta.id : meta.id + ':' + product}"
    label 'process_single'
    container 'quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0@sha256:40ace9b457123ecd48fc58497b3bf1a1e7c39938f36752bcc8d4bf7a488ec31a'

    input:
    tuple val(meta), val(product), path(bedgraph), path(fai, stageAs: 'input/assembly.fasta.fai')

    output:
    tuple val(meta), val(product), path("${meta.track_id}.bw"), emit: bigwig
    tuple val(meta), val(product), path('versions.yml'),        emit: versions

    script:
    """
    set -euo pipefail
    cut -f1,2 input/assembly.fasta.fai > chrom.sizes
    # mosdepth writes no rows for a contig without records (none at all when nothing mapped), and
    # bedGraphToBigWig rejects an empty file: give each such contig one zero-depth interval.
    zcat ${bedgraph} > coverage.bedgraph
    awk -F'\\t' -v OFS='\\t' 'FILENAME == ARGV[1] { seen[\$1] = 1; next } !(\$1 in seen) { print \$1, 0, \$2, 0 }' \\
        coverage.bedgraph chrom.sizes > missing.bedgraph
    LC_ALL=C sort -k1,1 -k2,2n coverage.bedgraph missing.bedgraph > sorted.bedgraph
    bedGraphToBigWig sorted.bedgraph chrom.sizes ${meta.track_id}.bw

    # bedGraphToBigWig has no --version option; 482 is the pinned package version (the container tag).
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ucsc-bedgraphtobigwig: 482
    END_VERSIONS
    """
}
