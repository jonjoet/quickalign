/*
 * Regroup each reference's tracks and build one bundle per reference, one tool per step:
 * JBROWSE_CONFIG (python) -> JBROWSE_TEXT_INDEX (jbrowse2; annotated references only) ->
 * JBROWSE_BUNDLE (python). References receive different numbers of read groups, so each group's size
 * comes from groupKey(reference, bmeta.n_tracks); tracks are re-sorted into samplesheet order
 * (track_order) because groupTuple collects in completion order. From here on the meta is bmeta, which
 * carries the assignment-dependent fields: these tasks re-run when the assignment changes. Each bundle
 * stages the versions of the tasks that produced its own reference and tracks (#1 M1) and waits only
 * for them (#1 M2).
 */
include { orderedTracks } from './utils_quickalign'
include { JBROWSE_CONFIG     } from '../../modules/local/jbrowse_config/main'
include { JBROWSE_TEXT_INDEX } from '../../modules/local/jbrowse/text_index/main'
include { JBROWSE_BUNDLE     } from '../../modules/local/jbrowse_bundle/main'
include { ZIP_BUNDLE         } from '../../modules/local/zip_bundle/main'

workflow BUILD_BUNDLES {
    take:
    ch_assets       // [rmeta, fasta, fai, gff.gz|[], tbi|[], contigs.json, [versions.yml]]
    ch_tracks       // [tmeta, bam, bai, flagstat, [level.tsv], [display bam/bai], bigwigs by product, method, [versions.yml]]
    jbrowse_assets  // Path: assets/jbrowse
    bundles         // List<Map>: planRun().bundles, bmeta per reference
    track_order     // Map: track_id -> samplesheet order
    grouped_overlays // Map: reference id -> projected overlays in groups sheet order
    scaleFactors     // Map: reference id -> factors by track ID, or null
    display         // Map: displayPolicy() [targets: List<Long>, ceiling: Long, seed: Long, skip_display_tracks: Boolean]
    illumina_aligner // String: 'minimap2' or 'bwa-mem2' (illuminaAligner())

    coverage        // Validated coverage policy for run provenance

    main:
    def bundleMeta = bundles.collectEntries { bmeta -> [bmeta.id, bmeta] }
    def run = [engine: 'nextflow', pipeline_version: workflow.manifest.version,
               nextflow_version: workflow.nextflow.version.toString(),
               sort_memory_per_worker: params.sort_memory.toString(), illumina_aligner: illumina_aligner,
               display_targets: display.targets, display_ceiling: display.ceiling, display_seed: display.seed,
               skip_display_tracks: display.skip_display_tracks] + coverage

    ch_grouped = ch_tracks
        .map { tmeta, bam, bai, flagstat, levels, displays, bigwigs, method, versions ->
            [groupKey(tmeta.reference, bundleMeta[tmeta.reference].n_tracks),
             tmeta + [order: track_order[tmeta.track_id], strand_method: method], bam, bai, flagstat, levels, displays, bigwigs, versions]
        }
        .groupTuple()
        .map { key, tmetas, bams, bais, flagstats, levels, displays, bigwigs, versions ->
            [key.toString(), tmetas, bams, bais, flagstats, levels.flatten(), displays.flatten(), bigwigs, versions.flatten()]
        }

    // [bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, levels, displays, bigwigs, versions]
    ch_bundle = ch_assets
        .map { rmeta, fasta, fai, gff, tbi, contigs, versions ->
            [rmeta.id, bundleMeta[rmeta.id], fasta, fai, gff, tbi, contigs, versions]
        }
        .join(ch_grouped, by: 0, failOnMismatch: true, failOnDuplicate: true)
        .map { _refId, bmeta, fasta, fai, gff, tbi, contigs, refVersions, tmetas, bams, bais, flagstats, levels, displays, bigwigs, trackVersions ->
            def inputs = [
                prefix    : bmeta.prefix,
                reference : [id: bmeta.id, display_name: bmeta.fasta_name, order: bmeta.order],
                annotation: bmeta.has_gff ? [display_name: bmeta.gff_name] : null,
                tracks    : orderedTracks(tmetas, scaleFactors == null ? null : scaleFactors[bmeta.id]),
                grouped_overlays: grouped_overlays[bmeta.id],
                run       : run,
            ]
            [bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, levels, displays, bigwigs, refVersions + trackVersions]
        }

    JBROWSE_CONFIG(ch_bundle.map { bmeta, inputs, _fasta, _fai, _gff, _tbi, contigs, _bams, _bais, _flagstats, levels, _displays, _bigwigs, _versions ->
        [bmeta, inputs, contigs, levels]
    })

    ch_config = JBROWSE_CONFIG.out.config
        .join(ch_bundle.map { bmeta, _inputs, _fasta, _fai, gff, tbi, _contigs, _bams, _bais, _flagstats, _levels, _displays, _bigwigs, _versions ->
            [bmeta, gff, tbi]
        }, failOnMismatch: true, failOnDuplicate: true)
        .branch { bmeta, _config, _gff, _tbi ->
            annotated: bmeta.has_gff
            unannotated: true
        }
    JBROWSE_TEXT_INDEX(ch_config.annotated)
    ch_indexed = JBROWSE_TEXT_INDEX.out.index
        .mix(ch_config.unannotated.map { bmeta, config, _gff, _tbi -> [bmeta, config, []] })
    // The JBrowse CLI's version belongs only to annotated bundles, whose text index it built.
    ch_index_versions = JBROWSE_TEXT_INDEX.out.versions
        .map { bmeta, versions -> [bmeta, [versions]] }
        .mix(ch_config.unannotated.map { bmeta, _config, _gff, _tbi -> [bmeta, []] })

    JBROWSE_BUNDLE(
        ch_bundle
            .join(ch_indexed, failOnMismatch: true, failOnDuplicate: true)
            .join(ch_index_versions, failOnMismatch: true, failOnDuplicate: true)
            .map { bmeta, inputs, fasta, fai, gff, tbi, contigs, bams, bais, flagstats, levels, displays, bigwigs, versions, config, trix, indexVersions ->
                def coverageFiles = ['', 'plus', 'minus', 'scaled', 'scaled/plus', 'scaled/minus'].collect { product ->
                    bigwigs.collectMany { files -> files.containsKey(product) ? [files[product]] : [] }
                }
                [bmeta, inputs, fasta, fai, gff, tbi, contigs, config, trix, bams, bais, flagstats, levels, displays] +
                    coverageFiles + [versions + indexVersions]
            },
        jbrowse_assets
    )

    ch_zip = channel.empty()
    ch_versions = JBROWSE_CONFIG.out.versions
        .mix(JBROWSE_TEXT_INDEX.out.versions.map { _meta, versions -> versions }, JBROWSE_BUNDLE.out.versions)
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
