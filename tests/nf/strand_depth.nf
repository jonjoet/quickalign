include { MOSDEPTH } from '../../modules/local/mosdepth/main'
include { STRAND_DEPTH } from '../../subworkflows/local/strand_depth'

workflow {
    main:
    def root = file(params.panel)
    def layouts = root.resolve('layouts.tsv').readLines().collect { row -> row.split('\t') }
    ch_inputs = channel.fromList(layouts).map { row ->
        def id = row[0]
        def meta = [id: id, track_id: id, layout: row[1]]
        [meta, root.resolve("${id}.bam"), root.resolve("${id}.bam.bai"), root.resolve("${id}.fai")]
    }
    MOSDEPTH(ch_inputs.map { meta, bam, bai, _fai -> [meta, bam, bai] })
    STRAND_DEPTH(
        ch_inputs.join(MOSDEPTH.out.bedgraph, failOnMismatch: true, failOnDuplicate: true)
            .map { meta, bam, bai, fai, total -> [meta, bam, bai, total, fai] },
        params.library,
        params.descriptor
    )
}
