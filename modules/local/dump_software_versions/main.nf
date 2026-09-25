process DUMP_SOFTWARE_VERSIONS {
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    path(versions, stageAs: 'collated_versions.yml')

    output:
    path 'software_versions.yml', emit: yml

    script:
    """
    qa_versions.py --out software_versions.yml \\
        --workflow-version '${workflow.manifest.version}' \\
        --nextflow-version '${workflow.nextflow.version}' collated_versions.yml
    """
}
