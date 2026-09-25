process ZIP_BUNDLE {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), path(bundle)

    output:
    tuple val(meta), path("${meta.prefix}.jbrowse.zip"), emit: zip
    path 'versions.yml',                                 emit: versions

    script:
    """
    qa_zip_bundle.py '${bundle}' '${meta.prefix}.jbrowse.zip'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
