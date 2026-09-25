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
    // Command-line values arrive as strings (`--zip`, `--zip true`, `--zip false`); config and
    // -params-file give booleans. Every use compares `.toString() == 'true'`, never Groovy truth,
    // because the string 'false' is truthy.
    if (!(params.zip.toString() in ['true', 'false'])) {
        error("ERROR: --zip must be true or false")
    }
    if (!(params.save_intermediates.toString() in ['true', 'false'])) {
        error("ERROR: --save_intermediates must be true or false")
    }
}
