process UCSC_COMPOSITION_BIGWIG {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0@sha256:40ace9b457123ecd48fc58497b3bf1a1e7c39938f36752bcc8d4bf7a488ec31a'

    input:
    tuple val(meta), path(graphs, stageAs: 'input/*'), path(fai, stageAs: 'input/assembly.fasta.fai'), val(fraction_status)

    output:
    tuple val(meta), path('*.bw', arity: '1..5'), emit: bigwigs
    tuple val(meta), path('bigwig.provenance.json'), emit: provenance
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    if (!(fraction_status in ['available', 'no_usable_bases'])) { error('Invalid composition fraction status') }
    def args = task.ext.args ?: ''
    if (args.toString().trim() != '') { error('UCSC_COMPOSITION_BIGWIG: unexpected task.ext.args') }
    def names = fraction_status == 'available' ? ['depth', 'A', 'C', 'G', 'T'] : ['depth']
    def conversions = names.collect { base ->
        "env LC_ALL=C sort -k1,1 -k2,2n input/${base}.bedgraph > ${base}.sorted.bedgraph\nbedGraphToBigWig ${base}.sorted.bedgraph chrom.sizes ${base}.bw"
    }.join('\n').replace('\n', '\n    ')
    def commands = [['cut', '-f1,2', 'input/assembly.fasta.fai']] + names.collectMany { base ->
        [['env', 'LC_ALL=C', 'sort', '-k1,1', '-k2,2n', "input/${base}.bedgraph"], ['bedGraphToBigWig', "${base}.sorted.bedgraph", 'chrom.sizes', "${base}.bw"]]
    }
    def provenance = groovy.json.JsonOutput.toJson([stage: 'UCSC_COMPOSITION_BIGWIG', commands: commands, tools: [[name: 'ucsc-bedgraphtobigwig', version: '482', image: task.container.toString()]]])
    """
    set -euo pipefail
    cut -f1,2 input/assembly.fasta.fai > chrom.sizes
    ${conversions}
    cat > bigwig.provenance.json <<'END_PROVENANCE'
    ${provenance}
    END_PROVENANCE
    cat > versions.yml <<END_VERSIONS
    "${task.process}":
        ucsc-bedgraphtobigwig: 482
    END_VERSIONS
    """
}
