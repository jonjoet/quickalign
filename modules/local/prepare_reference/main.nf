// Single-quote a value for bash (embedded ' becomes '\''). A module-level function,
// because strict syntax cannot call a closure variable like a function.
def shellQuote(Object value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

process PREPARE_REFERENCE {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    // Staged under input/ so a FASTA named assembly.fasta cannot collide with the output.
    // gff is [] (nothing staged) for a reference without annotation.
    tuple val(meta), path(fasta, stageAs: 'input/*'), path(gff, stageAs: 'input/*')

    output:
    tuple val(meta), path('assembly.fasta'),       emit: fasta
    tuple val(meta), path('features.sorted.gff3'), emit: gff, optional: true
    tuple val(meta), path('contigs.json'),         emit: contigs
    path 'versions.yml',                           emit: versions

    script:
    def gffArg = gff ? "--gff ${shellQuote(gff)}" : ''
    """
    qa_prepare_reference.py --fasta ${shellQuote(fasta)} ${gffArg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
