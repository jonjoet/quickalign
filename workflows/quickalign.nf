/*
 * QUICKALIGN — plan the run eagerly from the samplesheets, then prepare
 * references, align each read group to its assigned references, and build one
 * bundle per reference.
 */
include { planRun; checkOutdir; displayPolicy; mixedPolicy } from '../subworkflows/local/utils_quickalign'
include { PREPARE_REFERENCES     } from '../subworkflows/local/prepare_references'
include { ALIGN_READS            } from '../subworkflows/local/align_reads'
include { DISPLAY_TRACKS         } from '../subworkflows/local/display_tracks'
include { MIXED_POPULATION       } from '../subworkflows/local/mixed_population'
include { BUILD_BUNDLES          } from '../subworkflows/local/build_bundles'
include { MAPPING_SUMMARY        } from '../modules/local/mapping_summary/main'
include { DUMP_SOFTWARE_VERSIONS } from '../modules/local/dump_software_versions/main'

workflow QUICKALIGN {
    main:
    def plan = planRun()
    checkOutdir(plan.bundles.collect { bmeta -> bmeta.prefix })

    PREPARE_REFERENCES(
        channel.fromList(plan.references),
        plan.bundles.findAll { bmeta -> bmeta.needs_bwa }.collect { bmeta -> bmeta.id }
    )
    ALIGN_READS(
        channel.fromList(plan.groups),
        channel.fromList(plan.assignments),
        PREPARE_REFERENCES.out.fasta,
        PREPARE_REFERENCES.out.bwa_index
    )

    def display = displayPolicy()
    DISPLAY_TRACKS(ALIGN_READS.out.tracks, PREPARE_REFERENCES.out.windows, PREPARE_REFERENCES.out.fai, display)
    MIXED_POPULATION(ALIGN_READS.out.tracks, PREPARE_REFERENCES.out.assets, mixedPolicy())

    BUILD_BUNDLES(
        PREPARE_REFERENCES.out.assets,
        DISPLAY_TRACKS.out.tracks,
        MIXED_POPULATION.out.products,
        file("${projectDir}/assets/jbrowse", glob: false),
        plan.bundles,
        plan.track_order,
        display
    )

    MAPPING_SUMMARY(BUILD_BUNDLES.out.counts.map { _bmeta, counts -> counts }.collect())

    DUMP_SOFTWARE_VERSIONS(
        PREPARE_REFERENCES.out.versions
            .mix(ALIGN_READS.out.versions, DISPLAY_TRACKS.out.versions, MIXED_POPULATION.out.versions, BUILD_BUNDLES.out.versions, MAPPING_SUMMARY.out.versions)
            .collectFile(name: 'collated_versions.yml', newLine: true, sort: true)
    )
}
