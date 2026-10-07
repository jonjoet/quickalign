process SAMTOOLS_CALLING_INPUT {
    tag "${meta.id}"
    label 'process_single'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'

    input:
    tuple val(meta), path(bam, stageAs: 'input/reads.bam'), path(bai, stageAs: 'input/reads.bam.bai'), val(policy)

    output:
    tuple val(meta), path('filtered.bam'), path('filtered.bam.bai'), path('filter.json'), emit: bam
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    def canonical = "--no-PG -b -F ${policy.exclude_flags} -q ${policy.min_mapping_quality}"
    if ((task.ext.args ?: '').toString().trim().tokenize() != canonical.tokenize())
        error('SAMTOOLS_CALLING_INPUT ext.args conflicts with required caller filter')
    if (!(meta.track_id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || !(meta.technology in ['illumina', 'nanopore']))
        error('SAMTOOLS_CALLING_INPUT requires safe track_id and known technology')
    def platform = meta.technology == 'illumina' ? 'ILLUMINA' : 'ONT'
    def checkHeader = 'BEGIN { n=0; good=0 } $1 == "@RG" { n++; id=""; pl=""; ni=0; np=0; for (i=2;i<=NF;i++) { if ($i ~ /^ID:/) { id=substr($i,4); ni++ } if ($i ~ /^PL:/) { pl=substr($i,4); np++ } } if (id==expected && pl==platform && ni==1 && np==1) good++ } END { exit !(n==1 && good==1) }'
    def rewriteHeader = '$1 != "@RG" { print } END { printf "@RG\\tID:%s\\tSM:%s\\tPL:%s\\n", expected, expected, platform }'
    def commands = [
        ['samtools', 'view', '--no-PG', '-H', 'input/reads.bam'],
        ['awk', '-F', '\\t', '-v', "expected=${meta.track_id}", '-v', "platform=${platform}", checkHeader, 'canonical.header.sam'],
        ['samtools', 'view'] + canonical.tokenize() + ['-o', 'filtered.tmp.bam', 'input/reads.bam'],
        ['samtools', 'view', '-c', 'filtered.tmp.bam'],
        ['samtools', 'view', '-c', '-d', "RG:${meta.track_id}", 'filtered.tmp.bam'],
        ['samtools', 'view', '--no-PG', '-H', 'filtered.tmp.bam'],
        ['awk', '-F', '\\t', '-v', "expected=${meta.track_id}", '-v', "platform=${platform}", rewriteHeader, 'filtered.header.sam'],
        ['samtools', 'reheader', '--no-PG', 'safe.header.sam', 'filtered.tmp.bam'],
        ['rm', '--', 'filtered.tmp.bam'],
        ['samtools', 'index', 'filtered.bam', 'filtered.bam.bai'], ['samtools', 'quickcheck', '-v', 'filtered.bam']
    ].collect { argv -> [stage: 'SAMTOOLS_CALLING_INPUT', argv: argv] }
    def provenance = groovy.json.JsonOutput.toJson([commands: commands, tools: [[name: 'samtools', version: '__VERSION__', image: task.container.toString()]]])
    """
    set -euo pipefail
    samtools view --no-PG -H input/reads.bam > canonical.header.sam
    awk -F'\\t' -v expected='${meta.track_id}' -v platform='${platform}' '${checkHeader}' canonical.header.sam \\
        || { echo 'quickalign: canonical BAM must have exactly one expected RG ID/PL' >&2; exit 1; }
    samtools view ${canonical} -o filtered.tmp.bam input/reads.bam
    total=\$(samtools view -c filtered.tmp.bam)
    expected=\$(samtools view -c -d RG:${meta.track_id} filtered.tmp.bam)
    [ "\$total" = "\$expected" ] || { echo 'quickalign: retained records have foreign or missing RG tags' >&2; exit 1; }
    samtools view --no-PG -H filtered.tmp.bam > filtered.header.sam
    awk -F'\\t' -v expected='${meta.track_id}' -v platform='${platform}' '${rewriteHeader}' filtered.header.sam > safe.header.sam
    samtools reheader --no-PG safe.header.sam filtered.tmp.bam > filtered.bam
    rm -- filtered.tmp.bam
    samtools index filtered.bam filtered.bam.bai
    samtools quickcheck -v filtered.bam
    version=\$(samtools --version | head -n1 | sed 's/samtools //')
    [ "\$version" = '1.22.1' ] || { echo 'quickalign: unexpected samtools version' >&2; exit 1; }
    cat <<'END_PROVENANCE' | sed "s/__VERSION__/\$version/g" > filter.json
    ${provenance}
    END_PROVENANCE
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$version
    END_VERSIONS
    """
}
