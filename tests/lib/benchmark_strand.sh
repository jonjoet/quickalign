#!/usr/bin/env bash
# Sourced by strand_depth.sh with an evidence run already open.
benchmark_scans() {
    local name scenario n dest hash task retained
    mkdir panels
    printf 'default\nshort\n' > panels/align.tsv
    printf 'seed 20260925; pairs 4000000; 2x150; default N(350,50); short N(220,30), alternating R1 orientation\n' > scan-settings.txt
    qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_extreme.py" panels/default
    qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_extreme.py" panels/short \
        --insert-mean 220 --insert-sd 30 --both-orientations
    qa_strand_align "$RUN/panels"
    qa_strand_depth_run "$RUN/panels" forward
    docker image inspect "$QA_MOSDEPTH_IMAGE" --format '{{.Id}} {{json .RepoDigests}}' > scan-image.txt
    sha256sum panels/*.bam > scans.sha256
    local tab_header=$'round\tscenario\tpass\tseconds\tpeak_kib\tcompressed_bytes'
    retained=0
    for name in default short; do
        dest="$RUN/$name"
        mkdir "$dest"
        : > "$dest/commands.txt"
        for task in MOSDEPTH STRAND_DEPTH:MOSDEPTH_STRAND_PASSES; do
            hash=$(awk -F'\t' -v label="$task ($name)" '$4 == label {print $2}' forward.tsv)
            [[ -n "$hash" ]]
            sed -n '/^mosdepth /p' "$RUN"/work/"$hash"*/.command.sh >> "$dest/commands.txt"
        done
        [[ $(wc -l < "$dest/commands.txt") == 5 ]]
        cat "$dest/commands.txt"
        printf '%s\n' "$tab_header" > "$dest/timing.tsv"
        qa_in_image "$QA_MOSDEPTH_IMAGE" "$REPO" "$RUN" bash "$REPO/tests/lib/measure_strand_scans.sh" \
            "$dest/commands.txt" "$dest/timing.tsv" "$RUN/panels/$name.bam" "$name" "$dest"
        qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euc '
            set -o pipefail
            samtools view -f 1 -F 3852 "$1" | cut -f2-4,6-8 | gzip -1 > "$2"
        ' _ "$RUN/panels/$name.bam" "$dest/geometry.tsv.gz"
        qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/audit_strand_bam.py" "$dest/geometry.tsv.gz" \
            | tee "$dest/audit.txt"
        if ! grep -qx 'maximum retained candidates: 0' "$dest/audit.txt"; then retained=1; fi
    done
    # Only calibrate if the target data can actually leave candidates in the component mate table.
    if (( retained != 0 )); then
        printf '%s\n' "$tab_header" > calibration.tsv
        for n in 100000 500000; do
            for scenario in control stress; do
                dest="$RUN/calibration/$scenario-$n"
                mkdir -p "$dest"
                qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/make_strand_rss_panel.py" "$n" "$scenario" \
                    > "$dest/reads.sam"
                qa_in_image "$QA_SAMTOOLS_IMAGE" "$REPO" "$RUN" bash -euc '
                    cd "$1"
                    samtools view -b -o reads.bam reads.sam
                    samtools index reads.bam
                ' _ "$dest"
                qa_in_image "$QA_MOSDEPTH_IMAGE" "$REPO" "$RUN" bash "$REPO/tests/lib/measure_strand_scans.sh" \
                    "$RUN/default/commands.txt" "$RUN/calibration.tsv" "$dest/reads.bam" default "$dest" "$n" "$scenario"
            done
        done
    else
        echo "Two-size calibration skipped because both target BAMs had zero retention candidates."
    fi
    qa_in_utils "$REPO" "$RUN" python3 "$REPO/tests/lib/benchmark_strand_scans.py" "$RUN"
}

benchmark_merge() {
    mkdir "$RUN/merge"
    qa_in_utils "$REPO" "$RUN" bash -euc '
        cd merge
        PYTHONPATH="$1/bin" python3 "$1/tests/lib/benchmark_strand_merge.py" "$2"
    ' _ "$REPO" "$1"
}
