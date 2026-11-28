#!/usr/bin/env bash
# Source after common.sh. The split oracle applies only the pre-amendment-independent template predicate.
QA_MOSDEPTH_IMAGE=$(sed -n "s/^ *container '\([^']*\)'.*/\1/p" "$REPO/modules/local/mosdepth/main.nf")
QA_PAIRED_ORACLE='(flag.read1 && flag.reverse) || (flag.read2 && ((flag.proper_pair && flag.mreverse) || (!flag.proper_pair && !flag.reverse)))'

qa_strand_oracle() {
    local bam=$1 layout=$2 out=$3 expr=$QA_PAIRED_ORACLE
    [[ "$layout" != single ]] || expr=flag.reverse
    mkdir -p "$out"
    qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euc '
        cd "$1"
        samtools view -b -e "$2" -o R.bam -U F.bam "$3"
        samtools index -M R.bam F.bam
    ' _ "$out" "$expr" "$bam"
    qa_in_image "$QA_MOSDEPTH_IMAGE" "$REPO" "$RUN" bash -euc '
        cd "$1"
        mosdepth -F 1796 R R.bam
        mosdepth -F 1796 F F.bam
    ' _ "$out"
}
