include { planRun; trackIds; orderedTracks; checkOutdir; displayPolicy; strandedCoveragePolicy; levelTag } from '../../subworkflows/local/utils_quickalign'

workflow {
    main:
    def report = [:]
    if (params.input) {
        def plan = planRun()
        report.references = plan.references.collect { ref ->
            ref[0] + [fasta: ref[1].toString(), gff: ref[2] ? ref[2].toString() : null]
        }
        report.groups = plan.groups.collect { group -> group[0] + [reads: group[1].collect { path -> path.toString() }] }
        report.assignments = plan.assignments
        report.bundles = plan.bundles
        report.track_order = plan.track_order
        report.grouped_overlays = plan.grouped_overlays
        report.scale_factors = plan.scale_factors
        def metas = plan.groups.collect { group -> group[0] + [order: plan.track_order[group[0].track_id]] }
        report.ordered = orderedTracks(params.shuffle ? metas.reverse() : metas, null).collect { track -> track.track_id }
        checkOutdir(plan.bundles.collect { bmeta -> bmeta.prefix })
    }
    if (params.labels_file) {
        report.track_ids = trackIds(file(params.labels_file.toString()).readLines())
    }
    if (params.tag_targets) {
        report.level_tags = params.tag_targets.toString().split(',').collect { target -> levelTag(target.trim() as Long) }
    }
    report.display = displayPolicy()
    report.coverage = strandedCoveragePolicy()
    file(params.out.toString()).setText(groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(report)))
}
