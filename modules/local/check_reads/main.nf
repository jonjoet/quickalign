// Single-quote a value for bash (embedded ' becomes '\''). A module-level function,
// because strict syntax cannot call a closure variable like a function.
def shellQuote(Object value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

process CHECK_READS {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    // input1/, input2/ keep same-basename mates apart.
    tuple val(meta), path(reads, stageAs: 'input?/*')

    output:
    tuple val(meta), path("${meta.track_id}.reads.json"), emit: report
    path 'versions.yml',                                  emit: versions

    script:
    def files = reads instanceof List ? reads : [reads]
    def read2 = files.size() > 1 ? "--read2 ${shellQuote(files[1])}" : ''
    """
    qa_check_reads.py --layout ${meta.layout} --name ${meta.track_id} \\
        --read1 ${shellQuote(files[0])} ${read2} --out ${meta.track_id}.reads.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
