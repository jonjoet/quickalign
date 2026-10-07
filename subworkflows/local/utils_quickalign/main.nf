/*
 * Pure helpers for quickalign. Samplesheets are parsed eagerly (before any
 * channel exists). Every failure calls error() from these eager functions
 * (collection closures are fine), never from inside a channel-operator closure, so the message
 * reaches the console (see reannot's input_references.nf note).
 */

def validateParams() {
    if (!(params.input instanceof CharSequence) || !params.input.toString().trim()) {
        error("ERROR: --input is required (read-group samplesheet, .csv or .tsv)")
    }
    def hasSheet = params.references as boolean
    def hasSingle = (params.fasta as boolean) || (params.gff as boolean)
    if (hasSheet && hasSingle) {
        error("ERROR: --references and --fasta/--gff are mutually exclusive")
    }
    if (!hasSheet && !params.fasta) {
        error("ERROR: provide --references <csv>, or --fasta (with optional --gff)")
    }
    if (params.sample_name != null && !(params.sample_name.toString() ==~ /^[A-Za-z0-9][A-Za-z0-9_.-]*$/)) {
        error("ERROR: --sample_name must start with a letter or digit and contain only letters, digits, '.', '_' or '-'")
    }
    if (!(params.sort_memory.toString() ==~ /^[1-9][0-9]*[KMG]?$/)) {
        error("ERROR: --sort_memory must be a samtools size such as 256M, 2G or 1048576")
    }
    if (!(params.max_cpus.toString() ==~ /^[0-9]+$/) || (params.max_cpus as int) < 2) {
        error("ERROR: --max_cpus must be an integer >= 2 (each aligner runs concurrently with samtools sort)")
    }
    // 'move' removes outputs that downstream tasks still consume (a bundle feeds ZIP_BUNDLE), and
    // symlink/rellink/link publish links into work/, which defeats relocatable bundles.
    if (params.publish_dir_mode.toString() != 'copy') {
        error("ERROR: --publish_dir_mode must be copy (move breaks downstream tasks; link modes point into work/)")
    }
    // Command-line values arrive as strings (`--zip`, `--zip true`, `--zip false`); config and
    // -params-file give booleans. Every use compares `.toString() == 'true'`, never Groovy truth,
    // because the string 'false' is truthy.
    if (!(params.zip.toString() in ['true', 'false'])) {
        error("ERROR: --zip must be true or false")
    }
    if (!(params.save_intermediates.toString() in ['true', 'false'])) {
        error("ERROR: --save_intermediates must be true or false")
    }
    if (!(params.display_ceiling.toString() ==~ /^[1-9][0-9]{0,11}$/)) {
        error("ERROR: --display_ceiling must be a positive integer (records per window)")
    }
    if (!(params.display_seed.toString() ==~ /^[0-9]{1,9}$/)) {
        error("ERROR: --display_seed must be a non-negative integer")
    }
    mixedPolicy()
    if (!(params.skip_display_tracks.toString() in ['true', 'false'])) {
        error('ERROR: --skip_display_tracks must be true or false')
    }
    def targets = displayTargets()
    if (!targets || targets.any { target -> !(target ==~ /^[1-9][0-9]{0,11}$/) }) {
        error("ERROR: --display_targets must be one or more positive integers, comma-separated (e.g. 1000000 or 500000,1000000)")
    }
    if (targets.toSet().size() != targets.size()) {
        error("ERROR: --display_targets must not repeat a value")
    }
    def ceiling = params.display_ceiling.toString() as Long
    def tooHigh = targets.findAll { target -> (target as Long) >= ceiling }
    if (tooHigh) {
        error("ERROR: every --display_targets value must be below --display_ceiling (${ceiling}): ${tooHigh.join(', ')}")
    }
}

// --display_targets: a comma-separated string (command line or config) or a list (-params-file YAML).
def displayTargets() {
    def raw = params.display_targets
    def items = raw instanceof List ? raw : raw.toString().split(',').toList()
    return items.collect { item -> item.toString().trim() }
}

// The validated display policy. The targets keep the user's order: the first is the default-view level.
def displayPolicy() {
    return [
        targets: displayTargets().collect { target -> target as Long },
        ceiling: params.display_ceiling.toString() as Long,
        seed   : params.display_seed.toString() as Long,
        skip_display_tracks: params.skip_display_tracks.toString() == 'true',
    ]
}

// Display level tag for file names and track IDs (1000000 -> 1M, 2500000 -> 2500k, 500000 -> 500k, 40 -> 40).
// A tag never contains a dot, so "<track_id>.<tag>" names stay unique when track IDs contain dots.
// qa_common.level_tag must agree (tests/functions.sh).
def levelTag(Long target) {
    if (target % 1000000 == 0) {
        return "${target.intdiv(1000000)}M".toString()
    }
    if (target % 1000 == 0) {
        return "${target.intdiv(1000)}k".toString()
    }
    return target.toString()
}

// Strict syntax has no for/while loops: iterate with each/eachWithIndex/collect/find.

def safeId(String value, String fallback) {
    def cleaned = value.trim().replaceAll(/[^A-Za-z0-9_.-]+/, '-').replaceAll(/^[-._]+|[-._]+$/, '').toLowerCase()
    return cleaned ?: fallback
}

def trackIds(List labels) {
    // 'annotation' is the bundle's built-in annotation track (qa_common.RESERVED_TRACK_IDS).
    def used = ['annotation'] as Set
    return labels.collect { label ->
        def base = safeId(label.toString(), 'track')
        // At most used.size() earlier IDs can collide, so a free suffix exists in this range.
        def candidate = !(base in used) ? base
            : (2..(used.size() + 2)).collect { n -> "${base}-${n}".toString() }.find { name -> !(name in used) }
        used << candidate
        candidate
    }
}

def readSheet(String location, List allowedHeaders) {
    def sheet = file(location, glob: false)
    if (!sheet.exists() || sheet.isDirectory()) {
        error("ERROR: samplesheet not found or not a file: ${location}")
    }
    def sep = sheet.name.toLowerCase().endsWith('.tsv') ? '\t' : ','
    def rows = sheet.splitCsv(header: false, sep: sep, quote: '"')
        .collect { row -> row.collect { cell -> cell == null ? '' : cell.toString().replaceAll(/\r$/, '') } }
        .findAll { cells -> cells.any { cell -> cell.trim() } }
    if (!rows) {
        error("ERROR: ${sheet.name} is empty")
    }
    def header = rows[0].collect { cell -> cell.replaceFirst(/^﻿/, '').trim() }
    if (!(header in allowedHeaders)) {
        def expected = allowedHeaders.collect { h -> h.join(',') }.join(' or ')
        error("ERROR: ${sheet.name} header must be exactly: ${expected} (found: ${header.join(',')})")
    }
    def body = rows.drop(1)
    if (!body) {
        error("ERROR: ${sheet.name} has a header but no rows")
    }
    def records = []
    body.eachWithIndex { cells, index ->
        if (cells.size() > header.size()) {
            error("ERROR: ${sheet.name} row ${index + 1} has ${cells.size()} fields; expected ${header.size()}")
        }
        def padded = cells + [''] * (header.size() - cells.size())
        records << [header, padded].transpose().collectEntries()
    }
    return [sheet, records, header]
}

def resolveInput(String value, sheet, String what) {
    def text = value.trim()
    def absolute = text.startsWith('/') || text.contains('://')
    def target = (absolute || sheet == null) ? file(text, glob: false) : sheet.parent.resolve(text)
    if (!target.exists() || target.isDirectory()) {
        def hint = (sheet != null && !absolute) ? " (relative paths resolve against ${sheet.parent})" : ''
        error("ERROR: ${what} not found or not a regular file: ${text}${hint}")
    }
    return target
}

def parseReferences() {
    def rows = []
    if (params.references) {
        def parsed = readSheet(params.references.toString(), [['id', 'fasta', 'gff']])
        def sheet = parsed[0]
        def seen = [] as Set
        parsed[1].eachWithIndex { row, index ->
            def where = "${sheet.name} row ${index + 1}"
            def id = row.id.trim()
            if (!(id ==~ /^[A-Za-z0-9][A-Za-z0-9_.-]*$/)) {
                error("ERROR: ${where}: reference id '${row.id}' must start with a letter or digit and contain only letters, digits, '.', '_' or '-'")
            }
            if (id in seen) {
                error("ERROR: ${where}: duplicate reference id '${id}'")
            }
            seen << id
            if (!row.fasta.trim()) {
                error("ERROR: ${where}: fasta is required")
            }
            def gff = row.gff.trim() ? resolveInput(row.gff, sheet, "gff for reference '${id}'") : null
            rows << [id, resolveInput(row.fasta, sheet, "fasta for reference '${id}'"), gff]
        }
    } else {
        def fasta = resolveInput(params.fasta.toString(), null, '--fasta')
        def gff = params.gff ? resolveInput(params.gff.toString(), null, '--gff') : null
        def stem = fasta.name.contains('.') ? fasta.name.substring(0, fasta.name.lastIndexOf('.')) : fasta.name
        rows << [safeId(stem, 'sample'), fasta, gff]
    }
    def references = []
    rows.each { row ->
        def id = row[0]
        def fasta = row[1]
        def gff = row[2]
        if (fasta.name.toLowerCase().endsWith('.gz')) {
            error("ERROR: reference '${id}': compressed FASTA is not supported (${fasta.name})")
        }
        if (gff != null && !(gff.name.toLowerCase() ==~ /.+\.(gff|gff3)(\.gz)?$/)) {
            error("ERROR: reference '${id}': annotation must end in .gff, .gff3, .gff.gz or .gff3.gz (${gff.name})")
        }
        // Only facts about this reference row: planRun() adds the assignment-dependent ones to `bundles`.
        def meta = [id: id, fasta_name: fasta.name, gff_name: gff?.name, has_gff: gff != null]
        // [] is the nf-core idiom for "no file" on an optional path input.
        references << [meta, fasta, gff ?: []]
    }
    return references
}

def parseReadGroups(String location, List referenceIds) {
    def modern = ['label', 'technology', 'layout', 'read1', 'read2', 'reference']
    def legacy = ['label', 'technology', 'layout', 'read1', 'read2']
    def parsed = readSheet(location, [modern, legacy])
    def sheet = parsed[0]
    def known = referenceIds.join(', ')
    if (parsed[2] == legacy && referenceIds.size() != 1) {
        error("ERROR: ${sheet.name} has no 'reference' column; add one when more than one reference is defined (${known})")
    }
    def valid = [['illumina', 'single'], ['illumina', 'paired'], ['illumina', 'interleaved'], ['nanopore', 'single']]
    def groupsByLabel = [:]   // insertion-ordered: first appearance defines track order
    def assigned = [] as Set
    parsed[1].eachWithIndex { row, index ->
        def where = "${sheet.name} row ${index + 1}"
        if (!row.label.trim()) {
            error("ERROR: ${where}: label must not be empty")
        }
        if (!([row.technology, row.layout] in valid)) {
            error("ERROR: ${where}: unsupported technology/layout '${row.technology}/${row.layout}' (use illumina single|paired|interleaved or nanopore single)")
        }
        if (!row.read1.trim()) {
            error("ERROR: ${where}: read1 is empty")
        }
        if ((row.layout == 'paired') != (row.read2.trim() as boolean)) {
            error("ERROR: ${where}: read2 is required for layout 'paired' and must be empty otherwise")
        }
        def refId = (row.reference ?: '').trim() ?: (referenceIds.size() == 1 ? referenceIds[0] : '')
        if (!refId) {
            error("ERROR: ${where}: reference is required when more than one reference is defined (${known})")
        }
        if (!(refId in referenceIds)) {
            error("ERROR: ${where}: unknown reference '${refId}' (known: ${known})")
        }
        def pairKey = "${row.label}\u0000${refId}".toString()
        if (pairKey in assigned) {
            error("ERROR: ${where}: read group '${row.label}' is assigned to reference '${refId}' more than once")
        }
        assigned << pairKey
        def reads = [resolveInput(row.read1, sheet, "read1 for '${row.label}'")]
        if (row.read2.trim()) {
            reads << resolveInput(row.read2, sheet, "read2 for '${row.label}'")
        }
        def badSuffix = reads.find { read -> !(read.name.toLowerCase() ==~ /.+\.(fastq|fq)(\.gz)?$/) }
        if (badSuffix) {
            error("ERROR: unsupported FASTQ suffix for '${row.label}': ${badSuffix.name} (use .fastq, .fq, .fastq.gz or .fq.gz)")
        }
        if (reads.size() == 2 && reads[0].toRealPath() == reads[1].toRealPath()) {
            error("ERROR: read group '${row.label}' uses the same file for both mates")
        }
        def readKey = reads.collect { read -> read.toRealPath().toString() }
        def existing = groupsByLabel[row.label]
        if (existing == null) {
            groupsByLabel[row.label] = [technology: row.technology, layout: row.layout, reads: reads,
                                        readKey: readKey, references: [refId]]
        } else if (existing.technology != row.technology || existing.layout != row.layout || existing.readKey != readKey) {
            error("ERROR: ${where}: label '${row.label}' is used for different reads or technology/layout than its first row")
        } else {
            existing.references << refId
        }
    }
    def unused = referenceIds.findAll { id -> !groupsByLabel.values().any { group -> id in group.references } }
    if (unused) {
        error("ERROR: ${sheet.name}: no read groups are assigned to reference(s) ${unused.join(', ')}")
    }
    def labels = groupsByLabel.keySet() as List
    def ids = trackIds(labels)
    return labels.withIndex().collect { label, index ->
        def group = groupsByLabel[label]
        def meta = [
            id: ids[index], track_id: ids[index], label: label,
            technology: group.technology, layout: group.layout, order: index,
            read_names: group.reads.collect { read -> read.name }, references: group.references
        ]
        [meta, group.reads]
    }
}

/*
 * Nextflow hashes every val() input, so a meta map handed to a process must hold only what
 * determines that task's result. Anything that depends on the assignment as a whole (track
 * counts, samplesheet order, bundle names, the BWA decision) lives in `assignments`, `bundles`
 * and `track_order`, which only routing and the bundle stage read. Changing an assignment or
 * --sample_name then leaves reference preparation, indexing, read checks and every unchanged
 * alignment CACHED under -resume.
 *
 *   references  [[rmeta{id, fasta_name, gff_name, has_gff}, fasta, gff | []]]          process inputs
 *   groups      [[gmeta{id, track_id, label, technology, layout, read_names}, reads]]   process inputs
 *   assignments [[track_id, reference id]]                                              routing
 *   bundles     [bmeta{rmeta + prefix, order, n_tracks, needs_bwa}]                      bundle stage
 *   track_order [track_id: samplesheet order]                                           bundle stage
 */
def planRun() {
    def references = parseReferences()
    def parsed = parseReadGroups(params.input.toString(), references.collect { ref -> ref[0].id })
    def groups = parsed.collect { group ->
        [group[0].subMap(['id', 'track_id', 'label', 'technology', 'layout', 'read_names']), group[1]]
    }
    def assignments = parsed.collectMany { group -> group[0].references.collect { refId -> [group[0].track_id, refId] } }
    def bundles = references.withIndex().collect { ref, index ->
        def id = ref[0].id
        def mine = parsed.findAll { group -> id in group[0].references }
        ref[0] + [prefix: params.sample_name ? "${params.sample_name}_${id}".toString() : id, order: index,
                  n_tracks: mine.size(), needs_bwa: mine.any { group -> group[0].technology == 'illumina' }]
    }
    def trackOrder = parsed.collectEntries { group -> [group[0].track_id, group[0].order] }
    return [references: references, groups: groups, assignments: assignments, bundles: bundles, track_order: trackOrder]
}

def orderedTracks(List metas) {
    return metas.sort(false) { meta -> meta.order }.collect { meta ->
        [track_id: meta.track_id, label: meta.label, technology: meta.technology,
         layout: meta.layout, read_names: meta.read_names, order: meta.order]
    }
}

def checkOutdir(List prefixes) {
    def dir = file("${params.outdir}/jbrowse", glob: false)
    if (!dir.exists()) {
        return
    }
    def allowed = prefixes.collect { prefix -> "${prefix}.jbrowse".toString() }
    if (params.zip.toString() == 'true') {
        allowed += prefixes.collect { prefix -> "${prefix}.jbrowse.zip".toString() }
    }
    def unexpected = dir.listFiles().collect { entry -> entry.name }.findAll { name -> !(name in allowed) }.sort()
    if (unexpected) {
        error("ERROR: ${dir} already holds outputs this run would not produce: ${unexpected.join(', ')}. Use a new --outdir or remove them.")
    }
}

// Normalize user values once, before channels. Producer boundaries accept only these typed policies.
def mixedInteger(String name, Long minimum, Long maximum) {
    def raw = params[name]
    if (raw instanceof Boolean || !(raw.toString() ==~ /[0-9]{1,10}/)) {
        error("ERROR: --${name} must be an integer in ${minimum}..${maximum}")
    }
    def value = raw.toString() as Long
    if (value < minimum || value > maximum) error("ERROR: --${name} must be an integer in ${minimum}..${maximum}")
    return value
}

def mixedFraction(raw) {
    def message = 'ERROR: --mixed_min_alt_fraction must be >0 and <=1 with at most 12 decimal places (exponent -1000..1000)'
    if (!(raw instanceof CharSequence || raw instanceof Number) || raw instanceof Boolean) error(message)
    def text = raw.toString().trim()
    if (text.size() > 64 || !(text ==~ /[+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?/)) error(message)
    def parts = text.toLowerCase().split('e')
    if (parts.size() == 2) {
        def exponent = new BigInteger(parts[1])
        if (exponent < -1000 || exponent > 1000) error(message)
    }
    def value = new BigDecimal(text).stripTrailingZeros()
    if (value <= 0 || value > 1 || value.scale() > 12) error(message)
    return value.toPlainString()
}

def mixedPolicy() {
    if (!(params.mixed_population.toString() in ['true', 'false'])) error('ERROR: --mixed_population must be true or false')
    def mq = mixedInteger('mixed_min_mapping_quality', 0L, 255L)
    def bq = mixedInteger('mixed_min_base_quality', 1L, 93L)
    def caller = [min_mapping_quality: mq, min_base_quality: bq, exclude_flags: 1796,
        use_best_n_alleles: 0, haplotype_length: 3,
        min_depth: mixedInteger('mixed_min_depth', 1L, 2147483647L),
        min_alt_count: mixedInteger('mixed_min_alt_count', 1L, 2147483647L),
        min_alt_strand: mixedInteger('mixed_min_alt_strand', 0L, 2147483647L),
        mode: 'pooled-continuous', min_alt_fraction: mixedFraction(params.mixed_min_alt_fraction),
        coverage_limit: null, overlap_policy: 'freebayes_native', read_group_policy: 'track_id']
    def composition = [min_mapping_quality: mq, min_base_quality: bq, exclude_flags: 1796,
        max_depth_argument: 0, baq: false, count_orphans: true, reverse_del: true,
        overlap_policy: 'htslib_1.22.1_proper_pair_adjustment', positions: 'all_reference_positions',
        fraction_denominator: 'acgt_depth']
    return [enabled: params.mixed_population.toString() == 'true', caller: caller, composition: composition]
}
