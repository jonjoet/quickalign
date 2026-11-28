import shutil
import subprocess


def test_utility_image_is_python_only():
    version = subprocess.run(["python3", "--version"], check=True, capture_output=True, text=True).stdout.strip()
    assert version == "Python 3.12.12"
    for tool in ("ps", "bash"):
        assert shutil.which(tool), f"{tool} is required by Nextflow"
    # One container per tool: bioinformatics tools live in their own BioContainers, never here.
    for tool in ("samtools", "bgzip", "tabix", "minimap2", "bwa-mem2", "jbrowse", "node"):
        assert shutil.which(tool) is None, f"{tool} must not be in the utility image"


def test_mounted_bundle_validator_can_read_strand_descriptors():
    from qa_bundle import STRAND_METHODS

    assert {layout for recipe in STRAND_METHODS.values() for layout in recipe["layouts"]} == {
        "single", "paired", "interleaved"
    }
