# quickalign

quickalign aligns Illumina and Oxford Nanopore reads to the references you assign
and builds **one portable JBrowse 2 Desktop bundle per reference**. You can view
alignments alongside annotations, compare coverage across samples and group
replicates in overlays.

The pipeline uses minimap2 by default and treats every reference as linear.
Reads spanning the origin of a circular sequence can be clipped or split.
For unspliced RNA-seq, you can display strand-specific Illumina coverage and
scale coverage by mapped read count or by supplied factors.

## Requirements

Install Nextflow **26.04.0 or newer** and Docker. Build the utility image
once from the repository root.

```bash
docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils
```

Nextflow pulls the other [tool images](docs/usage.md#container-images) automatically.
Use JBrowse 2 Desktop to open the resulting bundles.

## Quick start

Start with two CSV files in a working directory outside the repository.
Copy the templates and replace the example rows with your own data.

- [references.csv](assets/samplesheets/references.csv) lists a unique ID, a FASTA
  path and an optional GFF path per reference. Leave the GFF cell empty if you
  have no annotation.
- [reads.csv](assets/samplesheets/reads.csv) lists a label, technology, layout,
  FASTQ paths and reference ID per read group. To align a group to several
  references, repeat its row with a different reference ID.

Relative file paths in a sheet resolve from that sheet’s directory. Run
quickalign from the directory containing the two sheets.

```bash
nextflow run /path/to/quickalign/main.nf -profile docker \
    --input reads.csv --references references.csv
```

For one reference, you can replace `--references references.csv` with
`--fasta genome.fasta` and optionally `--gff genome.gff3`. You can then omit
the `reference` column from the reads sheet.

To save your settings, copy [params.example.yaml](assets/params.example.yaml)
to `my_run.yaml`. In the YAML, set `input: reads.csv` and
`references: references.csv` for the files above. Paths in the YAML resolve
from the launch directory. Run the saved settings with
`/path/to/quickalign/run.sh my_run.yaml`.

**Resources.** Each alignment initially requests 8 CPUs and 32 GB by default,
or 12 CPUs and 64 GB with the example YAML. On a smaller machine, append
`--max_cpus 4 --max_memory 8.GB` to either command. These [limits](docs/usage.md#resources)
apply per task. Several tasks can run concurrently.

See the [usage reference](docs/usage.md) for input formats, the
[Illumina aligner](docs/usage.md#illumina-aligner), [display tracks and coverage](docs/usage.md#display-tracks-and-coverage)
and all [parameters](docs/usage.md#parameters).

## Outputs

The Nextflow command writes to `results/` by default. The example YAML sets
`outdir` to `results/experiment1` and adds `experiment1_` to each bundle name.

| Path under `outdir` | Contents |
| --- | --- |
| `jbrowse/<prefix>.jbrowse/` | Reference, optional annotations, sorted and indexed BAMs, coverage BigWigs, sampled display BAMs where needed and a manifest |
| `jbrowse/<prefix>.jbrowse.zip` | A copy of the bundle with `--zip` |
| `summary/mapping_summary.tsv` | Mapped and total reads per read group and reference |
| `pipeline_info/` | Software versions and Nextflow reports |

By default, `<prefix>` is the reference ID. See [output details](docs/usage.md#outputs)
for the full file list, manifest and optional intermediates.

## Open a bundle in JBrowse Desktop

Unzip the bundle if necessary and keep the folder together. For example, if
your reference ID is `strainA`, run the following from the launch directory
after the two-sheet command above.

```bash
cd results/jbrowse/strainA.jbrowse
bash resolve-local.sh
```

On Windows, run `resolve-local.cmd` in the bundle folder. Open the resulting
`strainA.local.jbrowse` file in JBrowse Desktop. Rerun the resolver after
moving the folder. See [Desktop setup](docs/usage.md#open-a-bundle-in-jbrowse-desktop)
for PowerShell instructions and details of the initial view.

Every bundle’s default session is named **quickalign default**.

For the built-in examples and test scripts, see the [test guide](tests/README.md#built-in-examples).

## License

[MIT License](LICENSE)
