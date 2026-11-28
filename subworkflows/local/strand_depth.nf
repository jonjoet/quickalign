include { MOSDEPTH_STRAND_PASSES } from '../../modules/local/mosdepth/strand_passes/main'
include { MERGE_STRAND_DEPTH } from '../../modules/local/merge_strand_depth/main'

def readStrandMethods(descriptor) {
    def methods = new groovy.json.JsonSlurper().parseText(file(descriptor).text)
    return methods.collectEntries { id, recipe ->
        [(id): [layouts: recipe.layouts, passes: recipe.passes.collect { pass ->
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
    def methods = readStrandMethods(descriptor)
    def binDir = file(descriptor).parent
    def scripts = [file(descriptor), binDir.resolve('qa_strand_depth.py'), binDir.resolve('qa_common.py')]
    MOSDEPTH_STRAND_PASSES(ch_tracks.map { meta, bam, bai, _total, _fai ->
        def recipe = methods.find { _id, value -> meta.layout in value.layouts }
        [meta, bam, bai, recipe.value.passes]
    })
    MERGE_STRAND_DEPTH(
        ch_tracks.map { meta, _bam, _bai, total, fai -> [meta, total, fai] }
            .join(MOSDEPTH_STRAND_PASSES.out.bedgraphs, failOnMismatch: true, failOnDuplicate: true)
            .map { meta, total, fai, passes ->
                def recipe = methods.find { _id, value -> meta.layout in value.layouts }
                [meta, total, passes, fai, recipe.key]
            },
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
