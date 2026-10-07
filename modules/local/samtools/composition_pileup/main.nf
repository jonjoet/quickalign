process SAMTOOLS_COMPOSITION_PILEUP {
    tag "${meta.id}"
    label 'process_mixed'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'

    input:
    tuple val(meta), path(bam, stageAs: 'input/reads.bam'), path(bai, stageAs: 'input/reads.bam.bai'), path(fasta, stageAs: 'input/assembly.fasta'), path(fai, stageAs: 'input/assembly.fasta.fai')
    val(policy)

    output:
    tuple val(meta), path('full.pileup.gz'), emit: pileup
    tuple val(meta), path('pileup.provenance.json'), emit: provenance
    tuple val(meta), path('versions.yml'), emit: versions

    script:
    def canonical = "-aa -A -B -d 0 -q ${policy.min_mapping_quality} -Q ${policy.min_base_quality} --ff 1796 --reverse-del"
    def args = task.ext.args ?: ''
    if (args.toString().trim() != canonical) {
        error('SAMTOOLS_COMPOSITION_PILEUP: task.ext.args conflicts with composition policy')
    }
    """
    set -euo pipefail
    samtools mpileup ${canonical} -f input/assembly.fasta input/reads.bam 2> pileup.stderr.log | gzip -1n > full.pileup.gz
    samtools_version=\$(samtools --version | sed -n '1s/.* //p')
    gzip_version=\$(gzip --help 2>&1 | sed -n '1s/BusyBox v\\([^ ]*\\).*/BusyBox \\1/p')
    test -n "\$gzip_version"
    test "\$samtools_version" = '1.22.1'
    cat > pileup.provenance.json <<END_PROVENANCE
    {"stage":"SAMTOOLS_COMPOSITION_PILEUP","commands":[["samtools","mpileup","-aa","-A","-B","-d","0","-q","${policy.min_mapping_quality}","-Q","${policy.min_base_quality}","--ff","1796","--reverse-del","-f","input/assembly.fasta","input/reads.bam"],["gzip","-1n"]],"tools":[{"name":"samtools","version":"\$samtools_version","image":"${task.container}"},{"name":"gzip","version":"\$gzip_version","image":"${task.container}"}]}
    END_PROVENANCE
    cat > versions.yml <<END_VERSIONS
    "${task.process}":
        samtools: \$samtools_version
        gzip: \$gzip_version
    END_VERSIONS
    """
}
