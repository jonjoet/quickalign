process MERGE_STRAND_DEPTH {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), path(total, stageAs: 'total/*'), path(passes, stageAs: 'passes/*'),
        path(fai, stageAs: 'input/assembly.fasta.fai'), val(method_id)
    val library
    path(scripts, stageAs: 'scripts/*')

    output:
    tuple val(meta), path('plus.bedgraph.gz'), path('minus.bedgraph.gz'), emit: depth
    tuple val(meta), val(method_id), emit: method
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    """
    python3 scripts/qa_strand_depth.py --track '${meta.id}' --method '${method_id}' --library '${library}' \\
        --fai input/assembly.fasta.fai --total '${total}' --pass-dir passes

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
