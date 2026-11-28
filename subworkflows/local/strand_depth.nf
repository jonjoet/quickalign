include { MOSDEPTH_STRAND_PASSES } from '../../modules/local/mosdepth/strand_passes/main'
include { MERGE_STRAND_DEPTH } from '../../modules/local/merge_strand_depth/main'

// Readable recipes can outlive a writer. Only these explicit IDs feed the current engine.
def activeStrandWriters(descriptor) {
    def methods = new groovy.json.JsonSlurper().parseText(file(descriptor).text)
    def active = [single: 'mosdepth-orientation-v1',
                  paired: 'mosdepth-subtraction-v1', interleaved: 'mosdepth-subtraction-v1']
    return active.collectEntries { layout, id ->
        def recipe = methods[id]
        if (recipe == null || !(layout in recipe.layouts)) {
            error("Active strand writer '${id}' needs a recipe for layout '${layout}'")
        }
        [(layout): [id: id, passes: recipe.passes.collect { pass ->
            [name: pass.name, include: pass.include, exclude: pass.exclude]
        }]]
    }
}

workflow STRAND_DEPTH {
    take:
    ch_tracks // [tmeta, BAM, BAI, U, FAI]
    library
    descriptor

    main:
    def writers = activeStrandWriters(descriptor)
    def binDir = file(descriptor).parent
    def scripts = [file(descriptor), binDir.resolve('qa_strand_depth.py'), binDir.resolve('qa_common.py')]
    ch_selected = ch_tracks.map { meta, bam, bai, total, fai ->
        [meta, bam, bai, total, fai, writers[meta.layout]]
    }
    MOSDEPTH_STRAND_PASSES(ch_selected.map { meta, bam, bai, _total, _fai, writer ->
        [meta, bam, bai, writer.passes]
    })
    MERGE_STRAND_DEPTH(
        ch_selected.map { meta, _bam, _bai, total, fai, writer -> [meta, total, fai, writer.id] }
            .join(MOSDEPTH_STRAND_PASSES.out.bedgraphs, failOnMismatch: true, failOnDuplicate: true)
            .map { meta, total, fai, id, passes -> [meta, total, passes, fai, id] },
        library,
        scripts
    )
    ch_versions = MOSDEPTH_STRAND_PASSES.out.versions
        .join(MERGE_STRAND_DEPTH.out.versions, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, scan, merge -> [meta, [scan, merge]] }

    emit:
    depth = MERGE_STRAND_DEPTH.out.depth
    method = MERGE_STRAND_DEPTH.out.method
    versions = ch_versions
}
