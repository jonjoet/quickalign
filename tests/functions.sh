#!/usr/bin/env bash
# Samplesheet planning: positive cases, Python parity, and fail-closed console messages.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$REPO/tests/lib/common.sh"
NF="${NEXTFLOW_BIN:-nextflow}"
FIX="$REPO/tests/fixtures"
RUN="$(qa_start_run 'unit: samplesheet planning functions' functions)"
cd "$RUN"
fn() { "$NF" run "$REPO/tests/nf/functions.nf" "$@"; }
SINGLE=(--fasta "$FIX/refA.fasta")

printf '%s\n' "Short reads" "Paired 'lane' \$1 (O'Brien)" "A b" "a-b" "A_b" "  ..--  " "Ünïcode" "x/y\\z" \
    "Annotation" "Annotation-2" "annotation" "Overlay!" "Overlay-2" > labels.txt
fn --labels_file labels.txt --out parity.json > parity.log 2>&1
fn --input "$FIX/reads.csv" --references "$FIX/references.csv" --sample_name fixture --shuffle true \
   --outdir "$RUN/fresh" --out multi.json > multi.log 2>&1
fn --input "$FIX/reads-reduced.csv" --references "$FIX/references.csv" --sample_name other \
   --outdir "$RUN/fresh" --out reduced.json > reduced.log 2>&1
fn --input "$FIX/reads.csv" --references "$FIX/references.csv" --sample_name fixture --illumina_aligner bwa-mem2 \
   --outdir "$RUN/fresh" --out bwa.json > bwa.log 2>&1
for mode in off add replace; do
    for direction in forward reverse; do
        printf "strandedness: '%s'\nstranded_coverage: '%s'\nscaled_coverage: '%s'\n" "$direction" "$mode" "$mode" > coverage.yaml
        fn --input "$FIX/reads.csv" --references "$FIX/references.csv" --sample_name fixture --shuffle true \
           --outdir "$RUN/fresh" -params-file coverage.yaml --out "$direction-$mode.json" \
           > "$direction-$mode.log" 2>&1
    done
done
fn --input "$FIX/reads.csv" --references "$FIX/references.csv" --sample_name fixture --scaled_coverage replace \
   --outdir "$RUN/fresh" --out scaled-cli.json > scaled-cli.log 2>&1
for direction in none forward reverse; do
    fn --rnaseq true --strandedness "$direction" --out "preset-$direction.json" > "preset-$direction.log" 2>&1
done
fn --rnaseq false --out preset-false.json > preset-false.log 2>&1
printf "rnaseq: true\nstrandedness: 'reverse'\nstranded_coverage: 'off'\nscaled_coverage: 'off'\n" > preset.yaml
fn -params-file preset.yaml --out preset-file.json > preset-file.log 2>&1
fn -params-file preset.yaml --strandedness forward --stranded_coverage add --scaled_coverage replace \
   --skip_display_tracks true --out preset-cli.json > preset-cli.log 2>&1
fn --rnaseq true --strandedness forward --stranded_coverage add \
   --out preset-strand-only.json > preset-strand-only.log 2>&1
printf "scaled_coverage: 'off'\n" > preset-scale-only.yaml
fn --rnaseq true --strandedness forward -params-file preset-scale-only.yaml \
   --out preset-scale-only.json > preset-scale-only.log 2>&1
cat > preset.config <<'EOF'
profiles {
    library {
        params.rnaseq = true
        params.strandedness = 'reverse'
        params.scaled_coverage = 'add'
    }
}
params.stranded_coverage = 'off'
EOF
fn -c preset.config -profile library --out preset-profile.json > preset-profile.log 2>&1
fn --input "$FIX/read-groups.tsv" --fasta "$FIX/refA.fasta" --gff "$FIX/refA.gff3" --out single.json > single.log 2>&1
fn --input "$FIX/read-groups.tsv" --fasta "$FIX/refC.fasta" --out nogff.json > nogff.log 2>&1
TAGS=1,40,999,1000,1500,500000,1000000,1100000,2500000,12300000,1250000,999999999999
fn --tag_targets "$TAGS" --display_targets 500000,1000000 --out tags.json > tags.log 2>&1
printf 'display_targets:\n  - 2000000\n  - 1000000\ndisplay_ceiling: 3000000\ndisplay_seed: 7\n' > display.yaml
fn -params-file display.yaml --out display_yaml.json > display_yaml.log 2>&1
printf 'skip_display_tracks: true\n' > skip.yaml
fn -params-file skip.yaml --out skip_yaml.json > skip_yaml.log 2>&1
fn --skip_display_tracks --out skip_bare.json > skip_bare.log 2>&1
fn --skip_display_tracks false --out skip_false.json > skip_false.log 2>&1

# Excel-style sheet: BOM + CRLF + trailing blank line; path with glob characters.
mkdir -p crlf && cp "$FIX/nanopore.fastq" "crlf/r[1].fastq"
printf '\xef\xbb\xbflabel,technology,layout,read1,read2\r\nShort reads,illumina,single,r[1].fastq,\r\nLong reads,nanopore,single,r[1].fastq,\r\n\r\n' > crlf/reads.csv
fn --input crlf/reads.csv "${SINGLE[@]}" --out crlf.json > crlf.log 2>&1

cat > make_palette.py <<'PY'
import csv
import sys
from pathlib import Path

members = [(row, column, " \u00a0Member, 1 1\u202f " if (row, column) == (0, 0) else f"Member {row + 1} {column + 1}")
           for column in range(5) for row in range(9) if (row, column) != (0, 4)]
read = Path(sys.argv[1]) / "nanopore.fastq"
with open("palette-reads.csv", "w", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(("label", "technology", "layout", "read1", "read2", "reference"))
    for row, column, label in members:
        refs = ["refA"] + (["refB"] if column == 4 else []) + (["refC"] if column in (2, 4) else [])
        for ref in refs:
            writer.writerow((label, "nanopore", "single", read, "", ref))
with open("palette.tsv", "w", encoding="utf-8-sig", newline="") as stream:
    writer = csv.writer(stream, delimiter="\t", quoting=csv.QUOTE_ALL)
    writer.writerow(("overlay", "group", "label"))
    for row, column, label in members:
        writer.writerow((" \u00a0Zulu, all\u202f ", f"\u2003 Group  {row + 1} \u00a0", label))
        if (row, column) == (1, 0):
            writer.writerow(("", "", ""))
            writer.writerow(("Alpha", "Group  2", label))
    writer.writerow(("Narrow", "Group  2", "Member 1 3"))
PY
qa_in_utils "$REPO" "$RUN" python3 make_palette.py "$FIX"
fn --input palette-reads.csv --references "$FIX/references.csv" --groups palette.tsv \
   --out palette.json > palette.log 2>&1

cat > factors.csv <<'EOF'
label,scale_factor
Short reads, 1e-12
Paired 'lane' $1 (O'Brien),.0412
Interleaved reads,1e12
"Long reads, ONT",+1.25E-1
Absent label,2
EOF
FACTOR_INPUT=(--input "$FIX/reads.csv" --references "$FIX/references.csv")
fn "${FACTOR_INPUT[@]}" --rnaseq true --strandedness forward --scale_factors factors.csv \
   --out factors-label.json > factors-label.log 2>&1
printf '\xef\xbb\xbfreference\tlabel\tscale_factor\r\n' > factors.tsv
printf '%s\t%s\t%s\r\n' \
    ' refA ' 'Short reads' '1e-12' refA "Paired 'lane' \$1 (O'Brien)" 0.0412 refA 'Interleaved reads' 1e12 \
    refA '"Long reads, ONT"' 0.125 refB '"Long reads, ONT"' 0.25 refC 'Short reads' 0.5 \
    refC "Paired 'lane' \$1 (O'Brien)" 0.75 refC 'Interleaved reads' 1 \
    refX 'Short reads' 5 refA 'Absent label' 7 refB 'Short reads' 9 >> factors.tsv
fn "${FACTOR_INPUT[@]}" --scaled_coverage add --scale_factors factors.tsv \
   --out factors-reference.json > factors-reference.log 2>&1

qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/integration/check_functions.py" "$RUN"

# Run the scaler on an integer stream with a different mapped and primary-mapped count.
printf 'chr1\t0\t2\t-1\n' | gzip -c > scale-input.gz
printf '0 + 0 primary duplicates\n3 + 0 mapped (75.00%% : N/A)\n2 + 0 primary mapped (50.00%% : N/A)\n' > scale-flagstat.txt
qa_in_utils "$REPO" "$RUN" python3 "$REPO/bin/qa_scale_coverage.py" --track standalone \
    --flagstat scale-flagstat.txt --bedgraph scale-input.gz --output scaled.bedgraph.gz
printf 'chr1\t0\t2\t-500000.0\n' | diff - <(gzip -dc scaled.bedgraph.gz)

expect_fail() {  # expect_fail NAME MESSAGE -- ARGS...
    local name=$1 message=$2; shift 3
    if fn "$@" --out "$name.json" > "$name.log" 2>&1; then echo "FAIL $name: succeeded" >&2; exit 1; fi
    grep -qF -- "$message" "$name.log" || { echo "FAIL $name: missing '$message' (see $RUN/$name.log)" >&2; exit 1; }
    echo "ok   $name"
}
# sheet DIR BODY [HEADER]: DIR/reads.csv (legacy 5-column header by default) plus DIR/n.fastq and DIR/m.fastq
sheet() {
    mkdir -p "$1"
    printf '%s\n' "${3:-label,technology,layout,read1,read2}" > "$1/reads.csv"
    printf "$2" >> "$1/reads.csv"
    cp "$FIX/nanopore.fastq" "$1/n.fastq"; cp "$FIX/nanopore.fastq" "$1/m.fastq"
}
H6='label,technology,layout,read1,read2,reference'

# ---- read samplesheet ----
sheet hdr 'x,nanopore,single,n.fastq,\n' 'name,technology,layout,read1,read2'
expect_fail hdr "header must be exactly" -- --input hdr/reads.csv "${SINGLE[@]}"
sheet dup 'x,nanopore,single,n.fastq,\nx,nanopore,single,n.fastq,\n'
expect_fail dup "read group 'x' is assigned to reference 'refa' more than once" -- --input dup/reads.csv "${SINGLE[@]}"
sheet relabel "x,nanopore,single,n.fastq,,refA\nx,nanopore,single,m.fastq,,refB\n" "$H6"
expect_fail relabel "label 'x' is used for different reads" -- --input relabel/reads.csv --references "$FIX/references.csv"
sheet pr2 'x,illumina,paired,n.fastq,\n'
expect_fail pr2 "read2 is required for layout 'paired'" -- --input pr2/reads.csv "${SINGLE[@]}"
sheet tech 'x,pacbio,single,n.fastq,\n'
expect_fail tech "unsupported technology/layout 'pacbio/single'" -- --input tech/reads.csv "${SINGLE[@]}"
sheet miss 'x,nanopore,single,absent.fastq,\n'
expect_fail miss "relative paths resolve against" -- --input miss/reads.csv "${SINGLE[@]}"
sheet same 'x,illumina,paired,n.fastq,./n.fastq\n'
expect_fail same "uses the same file for both mates" -- --input same/reads.csv "${SINGLE[@]}"
sheet sfx 'x,nanopore,single,n.txt,\n'; cp sfx/n.fastq sfx/n.txt
expect_fail sfx "unsupported FASTQ suffix" -- --input sfx/reads.csv "${SINGLE[@]}"

# ---- assignment rules ----
sheet noref 'x,nanopore,single,n.fastq,\n'
expect_fail noref "has no 'reference' column" -- --input noref/reads.csv --references "$FIX/references.csv"
sheet blankref 'x,nanopore,single,n.fastq,,\n' "$H6"
expect_fail blankref "reference is required when more than one reference is defined" -- --input blankref/reads.csv --references "$FIX/references.csv"
sheet unknownref 'x,nanopore,single,n.fastq,,refX\n' "$H6"
expect_fail unknownref "unknown reference 'refX' (known: refA, refB, refC)" -- --input unknownref/reads.csv --references "$FIX/references.csv"
sheet unused 'x,nanopore,single,n.fastq,,refA\n' "$H6"
expect_fail unused "no read groups are assigned to reference(s) refB, refC" -- --input unused/reads.csv --references "$FIX/references.csv"

# ---- reference samplesheet ----
mkdir -p refs && gzip -c "$FIX/refA.fasta" > refs/refA.fasta.gz
printf 'id,fasta,gff\nrefA,refA.fasta.gz,%s\n' "$FIX/refA.gff3" > refs/gz.csv
expect_fail gzref "compressed FASTA is not supported" -- --input "$FIX/read-groups.tsv" --references refs/gz.csv
printf 'id,fasta,gff\nrefA,%s,\nrefA,%s,\n' "$FIX/refA.fasta" "$FIX/refA.fasta" > refs/dup.csv
expect_fail dupref "duplicate reference id 'refA'" -- --input "$FIX/read-groups.tsv" --references refs/dup.csv
printf 'id,fasta,gff\nref A,%s,\n' "$FIX/refA.fasta" > refs/badid.csv
expect_fail badid "reference id 'ref A' must start with" -- --input "$FIX/read-groups.tsv" --references refs/badid.csv
cp "$FIX/refA.gff3" refs/genes.txt
printf 'id,fasta,gff\nrefA,%s,genes.txt\n' "$FIX/refA.fasta" > refs/badgff.csv
expect_fail badgff "annotation must end in .gff" -- --input "$FIX/read-groups.tsv" --references refs/badgff.csv

# ---- groups samplesheet ----
GROUP_INPUT=(--input "$FIX/read-groups.tsv" "${SINGLE[@]}")
expect_fail groups_blank "--groups must be a nonblank samplesheet path" -- "${GROUP_INPUT[@]}" --groups ' '
expect_fail groups_missing "samplesheet not found or not a file: absent.csv" -- "${GROUP_INPUT[@]}" --groups absent.csv
printf 'overlay,group,sample\nA,B,Short reads\n' > bad-groups.csv
expect_fail groups_header "header must be exactly: overlay,group,label" -- "${GROUP_INPUT[@]}" --groups bad-groups.csv
printf 'overlay,group,label\nA,B,Short reads,extra\n' > bad-groups.csv
expect_fail groups_fields "bad-groups.csv row 1 has 4 fields; expected 3" -- "${GROUP_INPUT[@]}" --groups bad-groups.csv
printf 'overlay,group,label\n,,\n\n' > bad-groups.csv
expect_fail groups_no_rows "bad-groups.csv has a header but no rows" -- "${GROUP_INPUT[@]}" --groups bad-groups.csv
for test in 'overlay:,B,Short reads' 'group:A,,Short reads' 'label:A,B'; do
    field=${test%%:*}
    printf 'overlay,group,label\n,,\n%s\n' "${test#*:}" > bad-groups.csv
    expect_fail "groups_empty_$field" "bad-groups.csv row 1: $field must not be empty" -- \
        "${GROUP_INPUT[@]}" --groups bad-groups.csv
done
nbsp=$'\xc2\xa0'
for test in "overlay:$nbsp,B,Short reads" "group:A,$nbsp,Short reads" "label:A,B,$nbsp"; do
    field=${test%%:*}
    groups_file="groups-nbsp-$field.csv"
    printf 'overlay,group,label\n%s\n' "${test#*:}" > "$groups_file"
    expect_fail "groups_nbsp_$field" "$groups_file row 1: $field must not be empty" -- \
        "${GROUP_INPUT[@]}" --groups "$groups_file"
done
printf 'overlay,group,label\nA,B, Short reads\n' > bad-groups.csv
expect_fail groups_label "bad-groups.csv row 1: unknown read-group label ' Short reads'" -- \
    "${GROUP_INPUT[@]}" --groups bad-groups.csv
printf 'overlay,group,label\nA,B,Short reads\n A ,C,Short reads\n' > bad-groups.csv
expect_fail groups_duplicate "bad-groups.csv row 2: repeated label 'Short reads' in overlay 'A'" -- \
    "${GROUP_INPUT[@]}" --groups bad-groups.csv
sheet ambiguous 'x,nanopore,single,n.fastq,\nx · y,nanopore,single,n.fastq,\n'
printf 'overlay,group,label\nA,y · z,x\nA,z,x · y\n' > bad-groups.csv
expect_fail groups_legend "bad-groups.csv row 2: ambiguous legend 'x · y · z' in overlay 'A'" -- \
    --input ambiguous/reads.csv "${SINGLE[@]}" --groups bad-groups.csv

# ---- supplied scale factors ----
FACTOR_ARGS=("${FACTOR_INPUT[@]}" --scaled_coverage add)
expect_fail factors_blank "ERROR: --scale_factors must be a nonblank table path" -- "${FACTOR_ARGS[@]}" --scale_factors ' '
printf 'scale_factors: [factors.csv]\n' > factors-path.yaml
expect_fail factors_path "ERROR: --scale_factors must be a nonblank table path" -- "${FACTOR_ARGS[@]}" -params-file factors-path.yaml
printf "scaled_coverage: 'off'\n" > factors-off.yaml
expect_fail factors_off "ERROR: --scale_factors requires --scaled_coverage add or replace" -- \
    "${FACTOR_INPUT[@]}" --rnaseq true --strandedness forward -params-file factors-off.yaml --scale_factors factors.csv
expect_fail factors_missing "ERROR: samplesheet not found or not a file: absent.csv" -- "${FACTOR_ARGS[@]}" --scale_factors absent.csv
: > bad-factors.csv
expect_fail factors_empty "ERROR: bad-factors.csv is empty" -- "${FACTOR_ARGS[@]}" --scale_factors bad-factors.csv
printf 'label,multiplier\nx,1\n' > bad-factors.csv
expect_fail factors_header "ERROR: bad-factors.csv header must be exactly: label,scale_factor or reference,label,scale_factor" -- \
    "${FACTOR_ARGS[@]}" --scale_factors bad-factors.csv
printf 'label,scale_factor\nx,1,extra\n' > bad-factors.csv
expect_fail factors_cells "ERROR: bad-factors.csv row 1 has 3 fields; expected 2" -- "${FACTOR_ARGS[@]}" --scale_factors bad-factors.csv
printf 'label,scale_factor\n ,1\n' > bad-factors.csv
expect_fail factors_label "ERROR: bad-factors.csv row 1: label must not be empty" -- "${FACTOR_ARGS[@]}" --scale_factors bad-factors.csv
printf 'reference,label,scale_factor\n ,x,1\n' > bad-factors.csv
expect_fail factors_reference "ERROR: bad-factors.csv row 1: reference must not be empty" -- "${FACTOR_ARGS[@]}" --scale_factors bad-factors.csv
i=0
for bad in '' NA inf NaN 0 -1 0x10 1d 1e400 1e-400 9e-13 2e12; do
    printf 'label,scale_factor\nAbsent label,%s\n' "$bad" > bad-factors.csv
    expect_fail "factors_number_$((i+=1))" "ERROR: bad-factors.csv row 1: scale_factor '$bad' must be a number from 1e-12 to 1e12" -- \
        "${FACTOR_ARGS[@]}" --scale_factors bad-factors.csv
done
printf 'label,scale_factor\nAbsent label,1\nAbsent label,2\n' > bad-factors.csv
expect_fail factors_duplicate "ERROR: bad-factors.csv row 2: duplicate scale_factor for read group 'Absent label'" -- \
    "${FACTOR_ARGS[@]}" --scale_factors bad-factors.csv
printf 'reference,label,scale_factor\nrefX,Short reads,1\n refX ,Short reads,2\n' > bad-factors.csv
expect_fail factors_duplicate_pair "ERROR: bad-factors.csv row 2: duplicate scale_factor for read group 'Short reads' on reference 'refX'" -- \
    "${FACTOR_ARGS[@]}" --scale_factors bad-factors.csv
sed -e 's/^Short reads/ Short reads/' -e '/^Interleaved reads/d' factors.csv > bad-factors.csv
expect_fail factors_unassigned "ERROR: bad-factors.csv: no scale_factor for read group(s) 'Short reads', 'Interleaved reads'" -- \
    "${FACTOR_ARGS[@]}" --scale_factors bad-factors.csv
sed '/^refB.*Long reads/d' factors.tsv > bad-factors.tsv
expect_fail factors_unassigned_pair "ERROR: bad-factors.tsv: no scale_factor for read group(s) 'Long reads, ONT' on reference 'refB'" -- \
    "${FACTOR_ARGS[@]}" --scale_factors bad-factors.tsv

# ---- output directory guard ----
mkdir -p foreign/jbrowse/other.jbrowse
expect_fail foreign "already holds outputs this run would not produce: other.jbrowse" -- \
    --input "$FIX/reads.csv" --references "$FIX/references.csv" --outdir foreign
printf 'PASS %s\n' "$(date -Iseconds)" > RESULTS.txt
echo "Artifacts: $RUN"
