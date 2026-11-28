include { MINIMAP2_ALIGN } from '../../modules/local/minimap2/align/main'

workflow {
    main:
    def panel = file(params.panel)
    MINIMAP2_ALIGN(
        channel.fromList(panel.resolve('align.tsv').readLines()).map { id ->
            def root = panel.resolve(id)
            def meta = [id: id, track_id: id, label: id, layout: 'paired', technology: 'illumina', reference: 'plasmid']
            [meta, [root.resolve('reads_R1.fastq.gz'), root.resolve('reads_R2.fastq.gz')], root.resolve('plasmid.fasta')]
        }
    )
    MINIMAP2_ALIGN.out.bam
        .map { meta, bam, bai -> "${meta.id}\t${bam}\t${bai}" }
        .collectFile(name: 'bams.tsv', storeDir: params.outdir, newLine: true)
}
