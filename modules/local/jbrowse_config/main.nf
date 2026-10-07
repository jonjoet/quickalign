process JBROWSE_CONFIG {
    tag "${meta.id}"
    label 'process_single'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), val(inputs), path(contigs, stageAs: 'input/contigs.json'), path(levels, stageAs: 'input/levels/*'),
          path(caller_dirs, stageAs: 'inputs/mixed/caller/*'),
          path(composition_dirs, stageAs: 'inputs/mixed/composition/*')

    output:
    tuple val(meta), path('config.json'), emit: config
    path 'versions.yml',                  emit: versions

    script:
    def payload64 = groovy.json.JsonOutput.toJson(inputs).getBytes('UTF-8').encodeBase64().toString()
    """
    set -euo pipefail
    printf '%s' '${payload64}' | base64 -d > bundle-inputs.json
    qa_bundle_config.py --inputs bundle-inputs.json --contigs input/contigs.json --levels input/levels --caller-products inputs/mixed/caller --composition-products inputs/mixed/composition --out config.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
