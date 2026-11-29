#!/usr/bin/env bash
# Every invalid input must fail with its specific console message; edge positives must pass.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
FIX="$REPO/tests/fixtures"
RUN="$(qa_start_run 'negatives: invalid parameters, samplesheets and inputs; edge positives' negatives)"
cd "$RUN"
# Single-reference cases use the legacy 5-column sheet; reads.csv assigns rows to refA/refB/refC.
REF=(--fasta "$FIX/refA.fasta" --gff "$FIX/refA.gff3")
LIMITS=(--max_cpus 4 --max_memory 6.GB --max_time 1.h)

run_nf() { local name=$1; shift; "$NF" run "$REPO/main.nf" -profile docker "${LIMITS[@]}" --outdir "$RUN/$name-out" "$@" > "$RUN/$name.log" 2>&1; }
expect_fail() {  # expect_fail NAME MESSAGE ARGS...
    local name=$1 message=$2; shift 2
    if run_nf "$name" "$@"; then echo "FAIL $name: pipeline succeeded" >&2; exit 1; fi
    grep -qF -- "$message" "$RUN/$name.log" || { echo "FAIL $name: missing '$message' (see $RUN/$name.log)" >&2; exit 1; }
    echo "ok   $name"
}
sheet() {  # sheet DIR CSV-BODY  -> DIR/reads.csv with the standard header
    mkdir -p "$RUN/in/$1"
    printf 'label,technology,layout,read1,read2\n%b' "$2" > "$RUN/in/$1/reads.csv"
}

# ---- parameter gates (main.nf) ----
expect_fail no_input      "ERROR: --input is required" --references "$FIX/references.csv"
expect_fail both_modes    "mutually exclusive" --input "$FIX/reads.csv" --references "$FIX/references.csv" "${REF[@]}"
expect_fail gff_only      "provide --references <csv>, or --fasta (with optional --gff)" --input "$FIX/read-groups.tsv" --gff "$FIX/refA.gff3"
expect_fail sample_name   "--sample_name must start" --input "$FIX/read-groups.tsv" "${REF[@]}" --sample_name 'a b'
expect_fail sort_memory   "--sort_memory must be" --input "$FIX/read-groups.tsv" "${REF[@]}" --sort_memory lots
expect_fail max_cpus      "--max_cpus must be an integer >= 2" --input "$FIX/read-groups.tsv" "${REF[@]}" --max_cpus 1
expect_fail zip_value     "--zip must be true or false" --input "$FIX/read-groups.tsv" "${REF[@]}" --zip yes
expect_fail publish_mode  "ERROR: --publish_dir_mode must be copy (move breaks downstream tasks; link modes point into work/)" --input "$FIX/read-groups.tsv" "${REF[@]}" --publish_dir_mode symlink
expect_fail targets_value   "ERROR: --display_targets must be one or more positive integers" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_targets 1M
expect_fail targets_repeat  "ERROR: --display_targets must not repeat a value" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_targets 1000,1000
expect_fail targets_ceiling "ERROR: every --display_targets value must be below --display_ceiling (2500000): 2500000" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_targets 1000000,2500000
expect_fail targets_bare    "ERROR: --display_targets must be one or more positive integers" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_targets
expect_fail ceiling_value   "ERROR: --display_ceiling must be a positive integer" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_ceiling 0
expect_fail seed_value      "ERROR: --display_seed must be a non-negative integer" --input "$FIX/read-groups.tsv" "${REF[@]}" --display_seed x
expect_fail aligner_value   "ERROR: --illumina_aligner must be minimap2 or bwa-mem2" --input "$FIX/read-groups.tsv" "${REF[@]}" --illumina_aligner bwa
expect_fail skip_value      "ERROR: --skip_display_tracks must be true or false" --input "$FIX/read-groups.tsv" "${REF[@]}" --skip_display_tracks yes
printf 'skip_display_tracks: maybe\n' > "$RUN/bad-skip.yaml"
expect_fail skip_yaml       "ERROR: --skip_display_tracks must be true or false" --input "$FIX/read-groups.tsv" "${REF[@]}" -params-file "$RUN/bad-skip.yaml"
COVERAGE_INPUT=(--input "$FIX/read-groups.tsv" "${REF[@]}")
expect_fail coverage_direction "requires --strandedness forward or reverse" "${COVERAGE_INPUT[@]}" --stranded_coverage add
expect_fail coverage_bare "--stranded_coverage must be off, add, replace" "${COVERAGE_INPUT[@]}" --stranded_coverage
expect_fail scale_bare "--scaled_coverage must be off, add, replace" "${COVERAGE_INPUT[@]}" --scaled_coverage
expect_fail scale_invalid "--scaled_coverage must be off, add, replace" "${COVERAGE_INPUT[@]}" --scaled_coverage yes
expect_fail direction_bare "--strandedness must be none, forward, reverse" "${COVERAGE_INPUT[@]}" --strandedness
expect_fail direction_invalid "--strandedness must be none, forward, reverse" "${COVERAGE_INPUT[@]}" --strandedness sense
expect_fail preset_invalid "--rnaseq must be true or false" "${COVERAGE_INPUT[@]}" --rnaseq yes
for item in 'null:null' "empty:''" 'number:1' 'list:[true]' 'map:{enabled: true}' 'text:maybe'; do
    kind=${item%%:*}
    printf 'rnaseq: %s\n' "${item#*:}" > "$RUN/bad-preset-$kind.yaml"
    expect_fail "preset_yaml_$kind" "--rnaseq must be true or false" "${COVERAGE_INPUT[@]}" \
        -params-file "$RUN/bad-preset-$kind.yaml"
done
sheet ontonly "Long reads,nanopore,single,$FIX/nanopore.fastq,\n"
expect_fail preset_missing "--rnaseq requires explicit --strandedness" --input "$RUN/in/ontonly/reads.csv" "${REF[@]}" --rnaseq
expect_fail preset_none_add "requires --strandedness forward or reverse" "${COVERAGE_INPUT[@]}" \
    --rnaseq true --strandedness none --stranded_coverage add
printf 'stranded_coverage: off\n' > "$RUN/bad-coverage.yaml"
expect_fail coverage_yaml_boolean "quote YAML enum values, for example 'off'" "${COVERAGE_INPUT[@]}" -params-file "$RUN/bad-coverage.yaml"
for item in 'numeric:1' 'list:["add"]' "empty:''"; do
    kind=${item%%:*}
    value=${item#*:}
    printf 'stranded_coverage: %s\n' "$value" > "$RUN/bad-coverage.yaml"
    expect_fail "coverage_yaml_$kind" "--stranded_coverage must be off, add, replace" "${COVERAGE_INPUT[@]}" -params-file "$RUN/bad-coverage.yaml"
done
for item in 'boolean:off' 'numeric:1' 'list:["add"]'; do
    kind=${item%%:*}
    value=${item#*:}
    printf 'scaled_coverage: %s\n' "$value" > "$RUN/bad-scale.yaml"
    expect_fail "scale_yaml_$kind" "--scaled_coverage must be off, add, replace" "${COVERAGE_INPUT[@]}" \
        -params-file "$RUN/bad-scale.yaml"
done
# Skipping does not relax the display policy: the targets are still recorded, so they are still required.
for skip in false true; do
    printf 'display_targets: []\nskip_display_tracks: %s\n' "$skip" > "$RUN/empty-targets-$skip.yaml"
    expect_fail "empty_targets_skip_$skip" "ERROR: --display_targets must be one or more positive integers" \
        --input "$FIX/read-groups.tsv" "${REF[@]}" -params-file "$RUN/empty-targets-$skip.yaml"
done

# Group validation goes through main.nf before any process can launch.
printf 'overlay,group,label\nA,group,absent\n' > "$RUN/bad-groups.csv"
expect_fail groups_main "bad-groups.csv row 1: unknown read-group label 'absent'" "${COVERAGE_INPUT[@]}" \
    --groups "$RUN/bad-groups.csv" --trace_report_suffix groups_main
printf 'overlay,group,label\nA,\xc2\xa0,Short reads\n' > "$RUN/groups-nbsp.csv"
expect_fail groups_main_nbsp "groups-nbsp.csv row 1: group must not be empty" "${COVERAGE_INPUT[@]}" \
    --groups "$RUN/groups-nbsp.csv" --trace_report_suffix groups_main_nbsp
printf 'label,scale_factor\nShort reads,NaN\n' > "$RUN/bad-factors.csv"
expect_fail factors_main_off "ERROR: --scale_factors requires --scaled_coverage add or replace" "${COVERAGE_INPUT[@]}" \
    --scale_factors "$RUN/bad-factors.csv" --trace_report_suffix factors_main_off
expect_fail factors_main_bad "ERROR: bad-factors.csv row 1: scale_factor 'NaN' must be a number from 1e-12 to 1e12" \
    "${COVERAGE_INPUT[@]}" --scaled_coverage add --scale_factors "$RUN/bad-factors.csv" --trace_report_suffix factors_main_bad
for name in groups_main groups_main_nbsp factors_main_off factors_main_bad; do
    trace="$RUN/$name-out/pipeline_info/execution_trace_$name.txt"
    if [[ ! -f "$trace" || $(wc -l < "$trace") != 1 ]] || grep -Eq 'Submitted process|Cached process|executor >' "$RUN/$name.log"; then
        echo "FAIL $name: tasks started before samplesheet validation" >&2
        exit 1
    fi
done

# ---- content validation inside tasks ----
mkdir -p "$RUN/in/seqid" && printf 'chrX\tt\tgene\t1\t10\t.\t+\t.\tID=x\n' > "$RUN/in/seqid/bad.gff3"
expect_fail unknown_seqid "unknown reference sequence 'chrX'" --input "$FIX/read-groups.tsv" --fasta "$FIX/refA.fasta" --gff "$RUN/in/seqid/bad.gff3"
mkdir -p "$RUN/in/dupctg" && printf '>chr1\nACGT\n>chr1\nACGT\n' > "$RUN/in/dupctg/dup.fasta"
printf 'chr1\tt\tgene\t1\t4\t.\t+\t.\tID=x\n' > "$RUN/in/dupctg/ok.gff3"
expect_fail dup_contig "duplicate sequence identifier: chr1" --input "$FIX/read-groups.tsv" --fasta "$RUN/in/dupctg/dup.fasta" --gff "$RUN/in/dupctg/ok.gff3"

sheet unequal "pairs,illumina,paired,r1.fastq,r2.fastq\n"
cp "$FIX/mates1/pair.fastq" "$RUN/in/unequal/r1.fastq"; head -n 4 "$FIX/mates2/pair.fastq" > "$RUN/in/unequal/r2.fastq"
expect_fail unequal_pairs "unequal record counts" --input "$RUN/in/unequal/reads.csv" "${REF[@]}"

sheet mates "pairs,illumina,paired,r1.fastq,r2.fastq\n"
cp "$FIX/mates1/pair.fastq" "$RUN/in/mates/r1.fastq"; sed 's/^@pair\/2/@other\/2/' "$FIX/mates2/pair.fastq" > "$RUN/in/mates/r2.fastq"
expect_fail bad_mates "incompatible mate identifiers" --input "$RUN/in/mates/reads.csv" "${REF[@]}"

# minimap2 groups a fragment by read name, so consecutive pairs that share one are refused before alignment.
sheet repeat_paired "pairs,illumina,paired,r1.fastq,r2.fastq\n"
for mate in 1 2; do  # the first pair twice in a row
    { head -n 4 "$FIX/mates$mate/pair.fastq"; cat "$FIX/mates$mate/pair.fastq"; } > "$RUN/in/repeat_paired/r$mate.fastq"
done
expect_fail repeat_paired "have the same read name" --input "$RUN/in/repeat_paired/reads.csv" "${REF[@]}"
sheet repeat_interleaved "pairs,illumina,interleaved,il.fastq.gz,\n"
cat "$FIX/interleaved.fastq.gz" "$FIX/interleaved.fastq.gz" > "$RUN/in/repeat_interleaved/il.fastq.gz"
expect_fail repeat_interleaved "have the same read name" --input "$RUN/in/repeat_interleaved/reads.csv" "${REF[@]}"

sheet conflict "single,illumina,single,conflict.fastq,\n"
printf '@r/1 2:N:0:1\nACGT\n+\nIIII\n' > "$RUN/in/conflict/conflict.fastq"
expect_fail conflict_mates "conflicting mate designators" --input "$RUN/in/conflict/reads.csv" "${REF[@]}"

sheet trunc "cut,illumina,single,cut.fastq.gz,\n"
head -c 60 "$FIX/interleaved.fastq.gz" > "$RUN/in/trunc/cut.fastq.gz"
expect_fail truncated_gz "Could not read FASTQ cut.fastq.gz" --input "$RUN/in/trunc/reads.csv" "${REF[@]}"

# ---- output directory guard (run_nf writes to $RUN/<name>-out) ----
mkdir -p "$RUN/foreign_outdir-out/jbrowse/other.jbrowse"
expect_fail foreign_outdir "already holds outputs this run would not produce: other.jbrowse" --input "$FIX/read-groups.tsv" "${REF[@]}"

# ---- edge positive: a Nanopore-only run must not build a BWA index, even with --illumina_aligner bwa-mem2 ----
run_nf ontonly --input "$RUN/in/ontonly/reads.csv" "${REF[@]}" --illumina_aligner bwa-mem2 \
    || { echo "FAIL ontonly (see $RUN/ontonly.log)" >&2; exit 1; }
if grep -q 'BWAMEM2' "$RUN"/ontonly-out/pipeline_info/execution_trace_*.txt; then
    echo "FAIL ontonly: BWA-MEM2 ran for a Nanopore-only run" >&2; exit 1
fi
[[ -d "$RUN/ontonly-out/jbrowse/refa.jbrowse" ]] || { echo "FAIL ontonly: no bundle" >&2; exit 1; }
echo "ok   ontonly"

# ---- edge positive: the default Illumina aligner is minimap2, so an Illumina run builds no BWA index either ----
run_nf default_aligner --input "$FIX/read-groups.tsv" "${REF[@]}" || { echo "FAIL default_aligner (see $RUN/default_aligner.log)" >&2; exit 1; }
if grep -q 'BWAMEM2' "$RUN"/default_aligner-out/pipeline_info/execution_trace_*.txt; then
    echo "FAIL default_aligner: BWA-MEM2 ran without --illumina_aligner bwa-mem2" >&2; exit 1
fi
grep -q 'MINIMAP2_ALIGN' "$RUN"/default_aligner-out/pipeline_info/execution_trace_*.txt \
    || { echo "FAIL default_aligner: MINIMAP2_ALIGN did not run" >&2; exit 1; }
echo "ok   default_aligner"

# ---- edge positive: contig names with ':' and braces never reach a region string (window counts over a BED) ----
mkdir -p "$RUN/in/colon"
sed 's/^>chr1$/>chr1:alt{1}/' "$FIX/refA.fasta" > "$RUN/in/colon/colon.fasta"
grep -q '^>chr1:alt{1}$' "$RUN/in/colon/colon.fasta" || { echo "FAIL colon_contig: fixture rename" >&2; exit 1; }
run_nf colon_contig --input "$RUN/in/ontonly/reads.csv" --fasta "$RUN/in/colon/colon.fasta" --display_targets 1 \
    --save_intermediates true || { echo "FAIL colon_contig (see $RUN/colon_contig.log)" >&2; exit 1; }
awk -F'\t' '$1 == "chr1:alt{1}" && $4 > 0 { ok = 1 } END { exit !ok }' \
    "$RUN/colon_contig-out/intermediates/display/colon/long-reads.windows.tsv" \
    || { echo "FAIL colon_contig: no records counted on chr1:alt{1}" >&2; exit 1; }
echo "ok   colon_contig"

# ---- edge positive: dotted labels never share a display file name ("rep" at 1200000 and "rep.1" at 2000000) ----
sheet tagcoll "rep,nanopore,single,$FIX/nanopore.fastq,\nrep.1,nanopore,single,$FIX/nanopore.fastq,\n"
run_nf tag_collision --input "$RUN/in/tagcoll/reads.csv" "${REF[@]}" --display_targets 1200000,2000000 \
    --save_intermediates true || { echo "FAIL tag_collision (see $RUN/tag_collision.log)" >&2; exit 1; }
levels="$(cd "$RUN/tag_collision-out/intermediates/display/refa" && ls -1 -- *.level.tsv | LC_ALL=C sort | tr '\n' ' ')"
[[ "$levels" == "rep.1.1200k.level.tsv rep.1.2M.level.tsv rep.1200k.level.tsv rep.2M.level.tsv " ]] \
    || { echo "FAIL tag_collision: level records are '$levels'" >&2; exit 1; }
[[ -d "$RUN/tag_collision-out/jbrowse/refa.jbrowse" ]] || { echo "FAIL tag_collision: no bundle" >&2; exit 1; }
echo "ok   tag_collision"

# ---- edge positive: command-line booleans arrive as strings; 'false' must mean false ----
run_nf cli_flags --input "$RUN/in/ontonly/reads.csv" "${REF[@]}" --zip --save_intermediates false \
    || { echo "FAIL cli_flags (see $RUN/cli_flags.log)" >&2; exit 1; }
[[ -f "$RUN/cli_flags-out/jbrowse/refa.jbrowse.zip" && ! -e "$RUN/cli_flags-out/intermediates" ]] \
    || { echo "FAIL cli_flags: --zip must zip and --save_intermediates false must not publish" >&2; exit 1; }
echo "ok   cli_flags"

# ---- edge positive: labels that normalize to the reserved annotation and overlay IDs ----
sheet reserved "Annotation,nanopore,single,$FIX/nanopore.fastq,\nAnnotation-2,nanopore,single,$FIX/nanopore.fastq,\nOverlay!,illumina,single,$FIX/nanopore.fastq,\nOverlay-2,illumina,single,$FIX/nanopore.fastq,\n"
run_nf reserved --input "$RUN/in/reserved/reads.csv" "${REF[@]}" --strandedness forward --stranded_coverage add || { echo "FAIL reserved (see $RUN/reserved.log)" >&2; exit 1; }
qa_in_utils "$REPO" "$RUN" python3 -c '
import json, sys
tracks = json.load(open(sys.argv[1]))["tracks"]
ids = [t["trackId"] for t in tracks if t["type"] == "FeatureTrack" or (t["type"] == "AlignmentsTrack" and ":" not in t["trackId"])]
assert ids == ["annotation", "annotation-2", "annotation-2-2", "overlay-2", "overlay-2-2"], ids
all_ids = [t["trackId"] for t in tracks]
assert len(all_ids) == len(set(all_ids)), all_ids
assert {"overlay:coverage", "overlay:coverage-stranded", "overlay-2:coverage-stranded",
        "overlay-2-2:coverage-stranded"} <= set(all_ids), all_ids
' "$RUN/reserved-out/jbrowse/refa.jbrowse/config.json" || { echo "FAIL reserved: track IDs" >&2; exit 1; }
echo "ok   reserved"

printf 'PASS %s\n' "$(date -Iseconds)" > "$RUN/RESULTS.txt"
echo "Artifacts: $RUN"
