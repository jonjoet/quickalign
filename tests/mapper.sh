#!/usr/bin/env bash
# Mapper truth regression: exact reads at known positions of the 12,447 bp test plasmid, as single (with adjacent
# duplicate names), paired and interleaved Illumina groups plus one Nanopore group, through the real pipeline.
# Run 1 uses the default Illumina aligner (minimap2 -x sr -B4): every record must sit at its true position.
# Run 2 resumes it with --illumina_aligner bwa-mem2: only the Illumina route may re-run, and the panel must
# still show the pinned BWA-MEM2 build's misplaced reads at the contig start (README "Illumina aligner").
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
RUN="$(qa_start_run 'acceptance: raw-alignment truth panel, minimap2 sr -B4 default and --illumina_aligner bwa-mem2' mapper)"
echo "Artifacts: $RUN"
qa_snapshot_source "$RUN"
cd "$RUN"
qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_mapper_panel.py" "$RUN/input" | tee make_panel.log

# MINIMAP2_ALIGN's paired-BAM guard, with the filter and image read from the module: of records flagged 0, 1
# (paired, neither mate), 65, 129, 193 (both mates), 99, 147, 77 and 141, it must select exactly 0, 1 and 193.
MODULE="$REPO/modules/local/minimap2/align/main.nf"
GUARD=$(sed -n "s/.*samtools view -c -e '\([^']*\)'.*/\1/p" "$MODULE")
IMAGE=$(sed -n "s/^ *container '\([^']*\)'.*/\1/p" "$MODULE")
[[ -n "$GUARD" && -n "$IMAGE" ]] || { echo "FAIL guard: no filter or image found in $MODULE" >&2; exit 1; }
mkdir -p "$RUN/guard"
{ printf '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c\tLN:100\n'
  for flag in 0 1 65 129 193 99 147 77 141; do printf 'f%s\t%s\tc\t1\t60\t4M\t*\t0\t0\tACGT\tFFFF\n' "$flag" "$flag"; done
} > "$RUN/guard/flags.sam"
printf '%s\n' "$GUARD" > "$RUN/guard/filter.txt"
qa_in_image "$IMAGE" "$REPO" "$RUN" sh -c "samtools view -e '$GUARD' '$RUN/guard/flags.sam' | cut -f1 | tr '\n' ' '" > "$RUN/guard/selected.txt"
[[ "$(cat "$RUN/guard/selected.txt")" == "f0 f1 f193 " ]] \
    || { echo "FAIL guard: '$GUARD' selected '$(cat "$RUN/guard/selected.txt")'" >&2; exit 1; }
echo "ok   guard: $GUARD"

run_case() {  # run_case NAME [nextflow args] -> pipeline run, SAM text of every full BAM, then the checks
    local name=$1 bam track
    shift
    "$NF" run "$REPO/main.nf" -profile docker --max_cpus 4 --max_memory 6.GB --max_time 1.h \
        --input "$RUN/input/reads.csv" --fasta "$RUN/input/plasmid.fasta" --outdir "$RUN/$name" \
        --save_intermediates true --trace_report_suffix "$name" "$@" 2>&1 | tee "$RUN/$name.log"
    mkdir -p "$RUN/sam/$name"
    for bam in "$RUN/$name"/intermediates/alignments/plasmid/*.bam; do
        track=$(basename "$bam" .bam)
        # The region query needs the .bai, so it also proves the BAM is indexed and queryable.
        qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" sh -c "
            samtools quickcheck -v '$bam' &&
            samtools view -h --no-PG '$bam' > '$RUN/sam/$name/$track.sam' &&
            samtools view -c '$bam' plasmid:1-200 > '$RUN/sam/$name/$track.region_count'"
    done
    qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_mapper.py" "$RUN" "$name" | tee "$RUN/check_$name.log"
    qa_in_browser "$RUN/$name/jbrowse/plasmid.jbrowse" "$RUN/browser/$name" | tee -a "$RUN/browser.log"
}

run_case minimap2
# A bare -resume resumes the most recent session launched from this directory: the run above.
run_case bwa-mem2 --illumina_aligner bwa-mem2 -resume

qa_check_source "$RUN"
printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
