# quickalign

Quickalign aligns Illumina and Oxford Nanopore reads to one or more references
and builds **a combined portable JBrowse 2 bundle for each reference**. Reads are assigned to references with a
samplesheet, so a read group can be aligned to several references and each bundle collects every read group
assigned to it, with coverage overlays for comparing them.

The pipeline uses minimap2 by default and treats every reference as linear.
For unspliced RNA-seq, it can show strand-specific Illumina coverage and scale
coverage by mapped read count or by supplied factors.

## Requirements

- Nextflow 26.04.0 or newer
- Docker
- The utility image, built once from the repository root:

  ```bash
  docker build -t localhost/quickalign-utils:0.1.0 containers/quickalign-utils
  ```

Nextflow pulls the other [tool images](docs/usage.md#container-images) automatically.
The resulting JBrowse 2 bundles can be opened in JBrowse Desktop or served over HTTP for JBrowse Web
(see [Viewing bundles](#viewing-bundles)).

## Quick start

1. Copy the samplesheet templates to a working directory outside the repository and replace the example rows.

   | Sheet | Template | One row per | Columns |
   | --- | --- | --- | --- |
   | References (`--references`) | [references.csv](assets/samplesheets/references.csv) | Reference | `id`, `fasta`, `gff` (optional; leave empty if none) |
   | Reads (`--input`) | [reads.csv](assets/samplesheets/reads.csv) | Read group and reference | `label`, `technology`, `layout`, `read1`, `read2`, `reference` |

   Relative paths in a sheet resolve from that sheet's directory.

2. Run from the directory containing the sheets:

   ```bash
   nextflow run /path/to/quickalign/main.nf -profile docker \
       --input reads.csv --references references.csv
   ```

3. Open the bundles in `results/jbrowse/` (see [Viewing bundles](#viewing-bundles)).

| To | Do this |
| --- | --- |
| Align a read group to several references | Repeat its row in `reads.csv` with each reference ID. |
| Use a single reference | Replace `--references` with `--fasta genome.fasta` and, optionally, `--gff genome.gff3`. The `reference` column can then be omitted. |
| Save run settings | Copy [params.example.yaml](assets/params.example.yaml), set `input` and `references`, and run `/path/to/quickalign/run.sh my_run.yaml`. YAML paths resolve from the launch directory. |
| Run on a smaller machine | Add `--max_cpus 4 --max_memory 8.GB`. |

**Resources.** Each alignment's first attempt requests 8 CPUs and 32 GB by default, or 12 CPUs and 64 GB with
the example YAML. These [limits](docs/usage.md#resources) apply per task, and several tasks can run at once.

The [usage reference](docs/usage.md) covers input formats, the
[Illumina aligner](docs/usage.md#illumina-aligner), [display tracks and coverage](docs/usage.md#display-tracks-and-coverage),
and all [parameters](docs/usage.md#parameters).

## Outputs

Results are written to `results/` by default (`--outdir`). The example YAML writes to `results/experiment1` and
prefixes each bundle name with `experiment1_`.

| Path under `outdir` | Contents |
| --- | --- |
| `jbrowse/<prefix>.jbrowse/` | Reference, optional annotations, sorted and indexed BAMs, coverage BigWigs, sampled display BAMs where needed, and a manifest |
| `jbrowse/<prefix>.jbrowse.zip` | A copy of the bundle with `--zip` |
| `summary/mapping_summary.tsv` | Mapped and total reads per read group and reference |
| `pipeline_info/` | Software versions and Nextflow reports |

`<prefix>` is the reference ID by default. [Output details](docs/usage.md#outputs) lists every file, the manifest,
and optional intermediates.

## Viewing bundles

**JBrowse Desktop.** Keep the bundle folder together (unzip it first if needed) and run its resolver:

```bash
cd results/jbrowse/<prefix>.jbrowse
bash resolve-local.sh          # Windows: resolve-local.cmd
```

Open the resulting `<prefix>.local.jbrowse` in JBrowse Desktop. Rerun the resolver after moving the folder.
[Desktop setup](docs/usage.md#open-a-bundle-in-jbrowse-desktop) covers PowerShell and the initial view. Every
bundle's default session is named **quickalign default**.

**JBrowse Web.** A bundle's `config.json` refers to its files by relative paths, so the folder can be served
from a web server and opened in JBrowse Web with `?config=<bundle URL>/config.json`. The server must support
range requests and must not add `Content-Encoding: gzip` to `.bam` or `.gz` files.

Built-in examples and test scripts are described in the [test guide](tests/README.md#built-in-examples).

## License

[MIT License](LICENSE)
