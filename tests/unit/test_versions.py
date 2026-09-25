import qa_versions

TEXT = '''"QUICKALIGN:ALIGN_READS:BWAMEM2_MEM":
    bwa-mem2: 2.2.1
    samtools: 1.22.1

"QUICKALIGN:PREPARE_REFERENCES:TABIX_BGZIPTABIX":
    bgzip: 1.22.1
    tabix: 1.22.1
"QUICKALIGN:ALIGN_READS:BWAMEM2_MEM":
    bwa-mem2: 2.2.1
    samtools: 1.22.1
'''


def test_parse_merges_repeated_process_blocks():
    merged = qa_versions.parse_versions(TEXT)
    assert merged == {
        "QUICKALIGN:ALIGN_READS:BWAMEM2_MEM": {"bwa-mem2": "2.2.1", "samtools": "1.22.1"},
        "QUICKALIGN:PREPARE_REFERENCES:TABIX_BGZIPTABIX": {"bgzip": "1.22.1", "tabix": "1.22.1"},
    }


def test_tool_versions_flatten_and_report_conflicts():
    merged = qa_versions.parse_versions(TEXT + '"X":\n    samtools: 1.20\n')
    tools = qa_versions.tool_versions(merged)
    assert tools["bwa-mem2"] == "2.2.1"
    assert tools["samtools"] == "1.20, 1.22.1"


def test_render_is_deterministic_and_reparseable():
    merged = qa_versions.parse_versions(TEXT)
    text = qa_versions.render(merged)
    assert qa_versions.parse_versions(text) == merged
    assert text.index("BWAMEM2_MEM") < text.index("TABIX_BGZIPTABIX")


def test_merge_versions_combines_processes_across_files():
    merged = qa_versions.merge_versions([
        '"A":\n    samtools: 1.22.1\n',
        '"B":\n    samtools: 1.23.1\n    minimap2: 2.31\n',
        '"A":\n    samtools: 1.22.1\n',
    ])
    assert qa_versions.tool_versions(merged) == {"minimap2": "2.31", "samtools": "1.22.1, 1.23.1"}
