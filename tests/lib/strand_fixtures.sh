#!/usr/bin/env bash
# Source after common.sh. Align each FASTQ fixture once with production MINIMAP2_ALIGN.
qa_strand_align() {
    local panel=$1 id source index row
    local bams="$panel/align/bams.tsv"
    "$NF" run "$REPO/tests/nf/strand_align.nf" -c "$REPO/nextflow.config" -profile docker \
        --panel "$panel" --outdir "$panel/align" --max_cpus 8 --max_memory 6.GB --max_time 2.h \
        > "$panel/align.log" 2>&1 || { cat "$panel/align.log" >&2; return 1; }
    if [[ ! -s "$bams" ]]; then
        echo "strand fixtures: missing BAM list $bams (see $panel/align.log)" >&2
        return 1
    fi
    while IFS= read -r id; do
        row=$(awk -F '\t' -v id="$id" '$1 == id { print $2 "\t" $3 }' "$bams")
        IFS=$'\t' read -r source index <<< "$row"
        if [[ "$row" == *$'\n'* || ! -s "$source" || ! -s "$index" ]]; then
            echo "strand fixtures: expected one BAM and index for '$id' in $bams" >&2
            return 1
        fi
        ln -s "$source" "$panel/$id.bam"
        ln -s "$index" "$panel/$id.bam.bai"
        qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" samtools faidx "$panel/$id/plasmid.fasta"
        cp "$panel/$id/plasmid.fasta.fai" "$panel/$id.fai"
        printf '%s\tpaired\n' "$id" >> "$panel/layouts.tsv"
    done < "$panel/align.tsv"
}

qa_strand_depth_run() {
    local panel=$1 library=$2 descriptor=${3:-$REPO/bin/qa_strand_methods.json}
    "$NF" run "$REPO/tests/nf/strand_depth.nf" -c "$REPO/nextflow.config" -profile docker -with-trace "$RUN/$library.tsv" \
        --panel "$panel" --library "$library" --descriptor "$descriptor" \
        --outdir "$RUN/$library" --max_cpus 4 --max_memory 6.GB --max_time 2.h > "$RUN/$library.log" 2>&1 \
        || { cat "$RUN/$library.log" >&2; return 1; }
}
