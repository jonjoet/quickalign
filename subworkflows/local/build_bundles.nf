/*
 * Regroup each reference's tracks and build one bundle per reference, one tool
 * per step: JBROWSE_CONFIG (python) -> JBROWSE_TEXT_INDEX (jbrowse2; annotated
 * references only) -> JBROWSE_BUNDLE (python). References receive different
 * numbers of read groups, so each group's size comes from
 * groupKey(reference, bmeta.n_tracks). Tracks are re-sorted into samplesheet
 * order (track_order) because groupTuple collects in completion order. From
 * here on the meta is bmeta, which carries the assignment-dependent fields:
 * these tasks must re-run when the assignment changes.
 */
include { orderedTracks      } from './utils_quickalign'
include { JBROWSE_CONFIG     } from '../../modules/local/jbrowse_config/main'
include { JBROWSE_TEXT_INDEX } from '../../modules/local/jbrowse/text_index/main'
include { JBROWSE_BUNDLE     } from '../../modules/local/jbrowse_bundle/main'
include { ZIP_BUNDLE         } from '../../modules/local/zip_bundle/main'

workflow BUILD_BUNDLES {
    take:
    ch_assets       // [rmeta, fasta, fai, gff.gz|[], tbi|[], contigs.json]
    ch_tracks       // [tmeta, bam, bai, flagstat]
    ch_versions_in  // versions.yml files from PREPARE_REFERENCES and ALIGN_READS
    jbrowse_assets  // Path: assets/jbrowse
    bundles         // List<Map>: planRun().bundles, bmeta per reference
    track_order     // Map: track_id -> samplesheet order

    main:
    def bundleMeta = bundles.collectEntries { bmeta -> [bmeta.id, bmeta] }
    def run = [engine: 'nextflow', pipeline_version: workflow.manifest.version,
               nextflow_version: workflow.nextflow.version.toString(),
               sort_memory_per_worker: params.sort_memory.toString()]

    ch_grouped = ch_tracks
        .map { tmeta, bam, bai, flagstat ->
            [groupKey(tmeta.reference, bundleMeta[tmeta.reference].n_tracks),
             tmeta + [order: track_order[tmeta.track_id]], bam, bai, flagstat]
        }
        .groupTuple()
        .map { _key, tmetas, bams, bais, flagstats -> [tmetas[0].reference, tmetas, bams, bais, flagstats] }

    // [bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats]; `inputs` is the bundle inputs JSON.
    ch_bundle = ch_assets
        .map { rmeta, fasta, fai, gff, tbi, contigs -> [rmeta.id, bundleMeta[rmeta.id], fasta, fai, gff, tbi, contigs] }
        .join(ch_grouped, by: 0)
        .map { _refId, bmeta, fasta, fai, gff, tbi, contigs, tmetas, bams, bais, flagstats ->
            def inputs = [
                prefix    : bmeta.prefix,
                reference : [id: bmeta.id, display_name: bmeta.fasta_name, order: bmeta.order],
                annotation: bmeta.has_gff ? [display_name: bmeta.gff_name] : null,
                tracks    : orderedTracks(tmetas),
                run       : run,
            ]
            [bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats]
        }

    JBROWSE_CONFIG(ch_bundle.map { bmeta, inputs, _fasta, _fai, _gff, _tbi, contigs, _bams, _bais, _flagstats ->
        [bmeta, inputs, contigs]
    })

    ch_config = JBROWSE_CONFIG.out.config
        .join(ch_bundle.map { bmeta, _inputs, _fasta, _fai, gff, tbi, _contigs, _bams, _bais, _flagstats -> [bmeta, gff, tbi] })
        .branch { bmeta, _config, _gff, _tbi ->
            annotated: bmeta.has_gff
            unannotated: true
        }
    JBROWSE_TEXT_INDEX(ch_config.annotated)
    ch_indexed = JBROWSE_TEXT_INDEX.out.index
        .mix(ch_config.unannotated.map { bmeta, config, _gff, _tbi -> [bmeta, config, []] })

    // Bundles record upstream tool versions, including the JBrowse CLI that built the index.
    ch_bundle_versions = ch_versions_in
        .mix(JBROWSE_TEXT_INDEX.out.versions)
        .collectFile(name: 'upstream_versions.yml', newLine: true, sort: true)
        .first()

    JBROWSE_BUNDLE(
        ch_bundle.join(ch_indexed).map { bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, config, trix ->
            [bmeta, inputs, fasta, fai, gff, tbi, contigs, config, trix, bams, bais, flagstats]
        },
        ch_bundle_versions,
        jbrowse_assets
    )

    ch_zip = channel.empty()
    ch_versions = JBROWSE_CONFIG.out.versions.mix(JBROWSE_TEXT_INDEX.out.versions, JBROWSE_BUNDLE.out.versions)
    if (params.zip.toString() == 'true') {
        ZIP_BUNDLE(JBROWSE_BUNDLE.out.bundle)
        ch_zip = ZIP_BUNDLE.out.zip
        ch_versions = ch_versions.mix(ZIP_BUNDLE.out.versions)
    }

    emit:
    bundle   = JBROWSE_BUNDLE.out.bundle
    counts   = JBROWSE_BUNDLE.out.counts
    zip      = ch_zip
    versions = ch_versions
}
