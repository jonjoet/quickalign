process JBROWSE_TEXT_INDEX {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/jbrowse2:4.3.0--hdfd78af_0@sha256:80f091a08e1735ae1f50f79ec9061b1299ab685abafb8002524517fa46bfd5ae'

    input:
    tuple val(meta), path(config, stageAs: 'input/config.json'),
          path(gff, stageAs: 'input/annotation/*'), path(tbi, stageAs: 'input/annotation/*')

    output:
    tuple val(meta), path('indexed/config.json'), path('indexed/trix'), emit: index
    tuple val(meta), path('versions.yml'),                              emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    set -euo pipefail
    # text-index edits its target in place: copy the config rather than write through the
    # staged symlink, and expose the annotation at the relative path the config names.
    mkdir indexed
    cp input/config.json indexed/config.json
    ln -s ../input/annotation indexed/annotation
    jbrowse text-index --target indexed/config.json --tracks annotation \\
        --attributes Name,ID,gene,gene_name,locus_tag,Alias --force --quiet ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        jbrowse: \$(jbrowse --version 2>&1 | awk 'END { print \$NF }')
    END_VERSIONS
    """
}
