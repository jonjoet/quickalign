process MAPPING_SUMMARY {
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    path(counts, stageAs: 'counts/*')

    output:
    path 'mapping_summary.tsv', emit: tsv
    path 'versions.yml',        emit: versions

    script:
    """
    qa_mapping_summary.py mapping_summary.tsv counts/*.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
