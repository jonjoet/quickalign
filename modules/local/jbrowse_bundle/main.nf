process JBROWSE_BUNDLE {
    tag "${meta.id}"
    label 'process_low'
    container 'localhost/quickalign-utils:0.1.0'

    input:
    tuple val(meta), val(inputs),
          path(fasta,     stageAs: 'inputs/reference/*'),
          path(fai,       stageAs: 'inputs/reference/*'),
          path(gff,       stageAs: 'inputs/annotation/*'),     // [] when unannotated
          path(tbi,       stageAs: 'inputs/annotation/*'),     // [] when unannotated
          path(contigs,   stageAs: 'inputs/contigs.json'),
          path(config,    stageAs: 'inputs/config.json'),      // indexed when annotated
          path(trix,      stageAs: 'inputs/trix'),             // [] when unannotated
          path(bams,      stageAs: 'inputs/alignments/*'),
          path(bais,      stageAs: 'inputs/alignments/*'),
          path(flagstats, stageAs: 'inputs/alignments/*'),
          path(levels,    stageAs: 'inputs/levels/*'),
          path(displays,  stageAs: 'inputs/display/*'),        // [] when no level was built
          path(raw,       stageAs: 'inputs/coverage/*'),
          path(plus,      stageAs: 'inputs/coverage/plus/*'),
          path(minus,     stageAs: 'inputs/coverage/minus/*'),
          path(scaled,   stageAs: 'inputs/coverage/scaled/*'),
          path(scaledPlus, stageAs: 'inputs/coverage/scaled/plus/*'),
          path(scaledMinus, stageAs: 'inputs/coverage/scaled/minus/*'),
          path(versions,  stageAs: 'inputs/versions/v*.yml')
    path(assets, stageAs: 'inputs/jbrowse_assets')

    output:
    tuple val(meta), path("${meta.prefix}.jbrowse"),     emit: bundle
    tuple val(meta), path("${meta.prefix}.counts.json"), emit: counts
    path 'versions.yml',                                 emit: versions

    script:
    def payload64 = groovy.json.JsonOutput.toJson(inputs).getBytes('UTF-8').encodeBase64().toString()
    """
    set -euo pipefail
    printf '%s' '${payload64}' | base64 -d > bundle-inputs.json
    qa_build_bundle.py --inputs bundle-inputs.json --staged inputs \\
        --outdir '${meta.prefix}.jbrowse' --counts '${meta.prefix}.counts.json'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
