# Mixed-population caller research and decision — 6 October 2026

**Decision:** use **FreeBayes `--pooled-continuous`** for the first optional mixed-population
small-variant analysis, accompanied by an independent **full-depth base-composition** product.
Analyze each read-group/reference assignment separately and retain native caller outputs in the
portable JBrowse bundle. LoFreq is the leading future statistical comparator.

This is a research and decision record, not an implementation plan or a statement that the feature
already exists. The user approved this direction and tier 3 planning; implementation remains subject
to the formal plan's independent review, commit and user approval. The repository baseline examined
was `a2863b5d0aa40b66bff768b80437be6f173d09a6`.

## Requirements and why the recommendation changed

The intended inputs are microbial/plasmid resequencing data from **both Oxford Nanopore and
Illumina**. The current data are described by the user as vendor reads from recent chemistry
with Super Accurate (SUP) basecalling. Exact chemistry, basecaller/model versions, library protocol
and usable depth are unknown. A UMI-labelled library has not been established. Rare-allele sensitivity
is not the objective.

The original investigation centred on breseq because it combines microbial mutation interpretation,
frequency estimation and a standalone HTML report. That was a reasonable starting point, but four
findings changed the choice:

1. ONT input support does not establish calibrated minor-allele accuracy. An initial Illumina-only
   suggestion also failed the user's requirement to support both platforms.
2. Released breseq's ordinary polymorphism discovery fits **two leading alleles** at a position.
   Observing additional bases in a composition track does not make them accepted multiallelic calls.
3. FreeBayes's pooled-continuous mode was an important omission from the initial shortlist. It can
   retain multiple alternate small alleles using the existing full BAM and output standard VCF.
4. The user clarified that JBrowse already supplies visualization, so a caller's own HTML is not a
   deciding advantage. This makes FreeBayes's BAM/VCF fit and multiallelic output more valuable.

Breseq still has substantive advantages beyond HTML: empirical error calibration, microbial
annotation and junction/structural evidence. The decision does not establish that FreeBayes is more
accurate. No matched four-way study of these callers on the user's current SUP microbial/plasmid
mixtures was found in this bounded investigation.

The user-supplied report dated 2 October was a candidate/provenance input, not a blanket validated
authority. Its UMI recommendations, cross-sample filters and old option spellings were evaluated
against this task's actual input and output requirements. The inventory below covers the assessed
alternatives and relevant candidates encountered in the original searches and comparative studies;
it is not an exhaustive search of all sequencing software.

## The three measurements must remain distinct

| Measurement | Meaning | What it cannot establish alone |
|---|---|---|
| Full-depth composition | Integer base observations and fractions under an explicit BAM filtering and denominator policy, including positions without accepted calls. | Whether an alternate observation is biological or an error. |
| Caller-supported allele frequency | A caller-specific estimate or observed fraction for an accepted candidate. Breseq fits a mixture; FreeBayes/LoFreq/iVar counts have different definitions. | A common calibrated quantity merely because each output calls it AF. |
| Clone, strain or haplotype prevalence | Abundance of linked biological genomes/molecules, requiring additional assumptions and linkage/inference. | It cannot be read directly from an isolated site's AF. |

For plasmids, DNA sampling weights cells by plasmid copy number as well as extraction, amplification
and mapping effects. Equal fractions at two positions do not demonstrate that the alternatives occur
on the same molecule. Local read haplotypes used inside FreeBayes are a small-variant calling
mechanism, not an instruction to infer clones.

“Pooled” in FreeBayes means genomes mixed **within one analyzed sample**. It does not authorize pooling
quickalign read groups, platforms or reference assignments. Separate reference rows remain separate
mappings. Competing chromosome/plasmid sequences must be deliberately supplied as one reference unit
when that is intended; this feature does not automatically combine references or infer a community.

## Four-caller comparison

Versions below are the released snapshots inspected on 6 October 2026. Study versions in the next
section are often older.

| Caller | Model and useful capabilities | Principal tradeoff here |
|---|---|---|
| **FreeBayes 1.3.10 — selected** | Quality-aware local-haplotype genotyping machinery; pooled-continuous emits alternate candidates passing input filters regardless of genotype result. Joint multiallelic VCF for SNVs, MNPs, indels and complex local events. | Count-based frequency needs explicit labelling and acceptance policy. Native genotype AF and site QUAL are not per-alternate calibrated mixture estimates. |
| **breseq 0.40.3 `-p` — alternative** | Empirically calibrated base/gap errors, two-component likelihood fit, microbial mutation/evidence annotation and junction analysis. Native GenomeDiff and HTML. | Two-leading-allele discovery cannot provide a general third/fourth accepted-base model. Its usual raw-read alignment pipeline differs from quickalign's existing BAM. |
| **LoFreq 2.1.5 — future comparator** | Per-observation quality-aware error test, multiple-testing correction and separate alternate-allele tests; no diploid genotype assumption. Native VCF. | ONT quality calibration and indel error qualities require justified choices. Stronger statistical machinery does not protect against a misspecified error model. |
| **iVar 1.4.4 — count-based alternative** | Pileup thresholds, count fractions and a Fisher test; multiple alternates as separate TSV rows. Established amplicon-oriented tools. | Less context/error modelling, distinct SNV/indel denominators and extra filtering/conversion work. Indel quality and strand semantics are concerns. |

### FreeBayes: what is being selected

The released mode definition says that `--pooled-continuous` reports alleles passing input filters
independently of genotype outcome. The caller still computes discrete genotypes and associated
statistics. Default ploidy two does not turn the emitted observation fractions into diploid
dosages, and setting ploidy to an imagined clone count or using pooled-discrete is not necessary for
this purpose. [Mode definition, Parameters.cpp:186–188][fb-parameters];
[emission, freebayes.cpp:573–582][fb-emission].

For each ALT index `i`, the proposed reported quantity is explicitly:

```text
filtered full-observation alternate fraction = FORMAT/AO[i] / FORMAT/DP
```

Zero depth means no defined fraction. Preserve ALT order and the native AO, RO and DP. These are
observations retained by the caller, not all raw reads or independent molecules. In this release:

- `INFO/AF` is computed from the selected genotype's allele counts. It must not be relabelled as
  continuous within-sample frequency.
- AO/RO count full observations of local alternate/reference alleles. Separate PAO/PRO fields account
  for fractional partial observations; DPB is another, base-depth-related quantity.
- DP can include observations of alleles omitted from the final ALT list. Do not silently normalize
  only over emitted alternates. `AO/(AO+RO)` is not an unconditional fraction at a multiallelic site.
- Site QUAL derives from the genotype model's probability of no variation. A strong site QUAL does
  not independently certify every alternate emitted by pooled-continuous.

Sources: [ResultData.cpp:159–199,316–318,521–530][fb-result];
[observationCount, Sample.cpp:52–58][fb-sample];
[field definitions, AlleleParser.cpp:430–443][fb-parser].

A native complex event's fraction belongs to that event. Splitting its representation cannot
recover independent per-base denominators. Full-depth composition therefore remains a separate
measurement. Nearby-event grouping can help resolve local alleles, but increasing windows to the
length of ONT reads can fragment support across sequencing-error haplotypes. The released option
documents `--haplotype-length -1` for disabling clumping; older zero-window recipes should not be
assumed equivalent. [README discussion][fb-readme]; [Parameters.cpp:204–207][fb-parameters].

FreeBayes has no demonstrated built-in modern-ONT context recalibration in the inspected path.
Defaults are permissive: minimum mapping/base quality 1/0, alternate fraction 0.05, alternate count 2,
minimum coverage 0; `--standard-filters` changes mapping/base minima to 30/20. Neither profile is a
validated sensitivity claim for these samples. Candidate counts, quality, strand/read-placement
evidence and depth need an explicit policy in the formal plan. [Defaults and options][fb-parameters].

Native FreeBayes `FILTER=.` means no named filter status, not that every ALT passed a calibrated
statistical acceptance gate. The native candidate fraction check uses single-precision count/depth
arithmetic; an exact-decimal downstream threshold cannot recover a candidate lost at that earlier
boundary. Equality checks on a derived fraction therefore test the derivative's policy, not guaranteed
native emission.
[ResultData.cpp:63][fb-result]; [AlleleParser.cpp:3925–3929][fb-candidate].

**Factual erratum — 2026-10-07 (documentation-only correction; independently reviewed).** The former statement that
FreeBayes skips non-ACGTN reference positions was incorrect. This corrects the factual explanation;
the original approval of the operational contract remains in force, with no change to interfaces,
policies, ownership or public success/failure behavior.

FreeBayes 1.3.10 internally uppercases the reference and converts non-ACGTN characters to `N` before
calling; it does not change the FASTA. The main-loop guard follows this conversion and does not
establish that input ambiguity codes are skipped. See the pinned
[FBFasta.cpp:249–279](https://github.com/freebayes/freebayes/blob/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/src/FBFasta.cpp#L249-L279)
and
[AlleleParser.cpp:673–690](https://github.com/freebayes/freebayes/blob/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/src/AlleleParser.cpp#L673-L690).
In the pinned native probe, a covered `R` alone emitted `N>A` at AO/DP 100/100 **without a nearby
variant**. Nearby variants also produced haplotype records whose REF contained `N` where the FASTA
contained `R`.

Quickalign preserves the prepared FASTA and native output and requires each emitted REF to match the
prepared FASTA exactly after case normalization. A mismatch fails the assignment and prevents its
reference bundle from completing, **including its composition tracks**, after FreeBayes has
finished. There is no N wildcard, reference/VCF rewrite, dropped record or successful skip. Presence
of DNA IUPAC ambiguity codes alone is not a blanket upfront rejection: emission depends on the
evidence, and this mismatch is not triggered when no emitted REF spans a converted character. A
covered ambiguity can trigger failure with or without a nearby variant. No call at an ambiguous
position is not evidence of no variation.

Separately from this correction: at the date of this erratum the caller's summary step refuses a
prepared reference that contains any character outside the DNA IUPAC alphabet, such as `U`, `X` or
`-`. Unlike the ambiguity-code case this is a blanket refusal. It applies wherever the character
occurs, in mixed mode only, and is raised after FreeBayes has finished. General reference
preparation is not tightened. The plan as approved did not state this restriction; it is recorded
here as an implementation property found in task review.

Literal FASTA `N` remains `N` and passes exact matching. Matching N-containing records remain
eligible under the existing observation filters; accepted N-based observations do not by themselves
establish mutation, clone abundance or a biological mixture. Reads agreeing with the surrounding
reference can appear as an alternate local allele next to a real nearby variant. These are
observations against an unknown reference base. This literal-N interpretation is
source/parser-established; at the date of this erratum, a native literal-N regression was still
pending. Native `R` behavior was observed; normalization of other codes is source-established only,
and emission, counts and impact across all codes or contexts have not been tested.

Durable regression paths are [tests/lib/make_mixed_caller.py](../../tests/lib/make_mixed_caller.py)
and [tests/mixed_caller.sh](../../tests/mixed_caller.sh), invoked as `bash tests/mixed_caller.sh
--iupac-probe`. A owns the final regression. At the date of this erratum it is not yet integrated,
so these two links do not resolve until it is. The retained probe is evidence of native R behavior,
not a passed complete chain gate or a native literal-N result. No runtime gates were run for this
document erratum.

### Calling-input identity and alignment evidence

The research recommendation is to give the **derivative calling BAM** one safe read-group header:
`ID:<track_id>` and `SM:<track_id>`, preserving the platform. The native VCF sample ID would therefore
be the track ID, not the human-readable display label. The canonical full BAM remains unchanged.
This is necessary because FreeBayes 1.3.10 splits `@RG` fields on both tabs **and spaces**. A label such
as `Short reads` becomes sample `Short`; a label containing ` ID:7` can overwrite the parsed RG ID,
after which alignments fail sample lookup and are skipped. An empty parsed SM is fatal. These are
source-established failure paths, not runtime test results. Safe IDs prevent label text from becoming
caller header syntax and preserve the separate-group contract.
[AlleleParser.cpp:295–325,2009–2013][fb-readgroups].

**Selected in the implementation plan (subject to user summary approval):** exclude flags **1796**
(`UNMAP|SECONDARY|QCFAIL|DUP`) in calling input and composition, retaining supplementary alignments.
This is samtools 1.22.1 mpileup's default exclusion mask; FreeBayes's examined read parser also keeps
supplementary records but does not explicitly exclude QCFAIL there. The derivative makes QCFAIL
exclusion explicit. Mask 3844 additionally removes supplementary records. When an ONT read spanning a
linearized circular reference's origin is represented by primary and supplementary segments, that
extra exclusion discards the supplementary segment and can reduce depth near the reference ends.
Retaining those segments is the preferred tradeoff for these plasmid inputs. It also preserves the
supplementary-inclusion aspect of existing coverage, without promising identical depth values.
[FreeBayes read handling, AlleleParser.cpp:2016–2035][fb-readgroups];
[samtools mask, bam_plcmd.c:1032][samtools-pileup].

This is an **alignment-observation** policy, not molecule deduplication. Non-overlapping split
segments preserve evidence at different coordinates; overlapping primary/supplementary segments,
repeated plasmid traversals and chimeric or ambiguous mappings can inflate or bias observations.
Excluding secondary/duplicate-marked records does not identify every repeated molecule. Retaining
supplementary records does not repair origin-spanning event representation or infer circular
haplotypes. Caller local-allele accounting and pileup mate handling remain distinct; do not assume
that FreeBayes AO/DP applies htslib's proper-pair overlap adjustment or equals composition depth.
The formal plan owns the final mask and its recorded provenance; a change must retain this rationale.

### Breseq: retained advantages and exact limitations

The upstream executable is **breseq**; a separate released “breseq2” was not established. GenomeDiff
is a tab-delimited mutation/evidence format with linked IDs, annotations and optional frequencies.
It is neither an all-position count matrix nor a viewer. Breseq supplies its own local HTML report,
including mutation, marginal-call, summary and linked evidence pages. Preserving that report would
require the complete relevant output tree, not only `index.html`.
[GenomeDiff specification][gd]; [native output documentation][breseq-output].

Ordinary RA polymorphism discovery selects the two greatest filtered base counts, breaking ties using
probability. The reference need not be one of those bases. It fits a two-component mixture, evaluating
other observations as possible errors rather than independently estimating their allele frequencies.
The ordinary mutation path does not emit all non-reference bases when both leading bases differ from
the reference. Overlapping GenomeDiff records, insertion columns or manually supplied RA evidence do
not create a joint three/four-allele model.
[identify_mutations.cpp:992–1125,1775–1819][breseq-identify];
[mutation_predictor.cpp:1685–1745][breseq-predictor].

Calibration is a real advantage: the normal pipeline learns error probabilities using read-set,
reference base, observed base and reported quality. Those covariates are coarser than a full ONT
sequence-context model. Genuine divergence and systematic context errors can still affect inference.
Junction and mobile-element evidence use separate frequency paths; their estimates should not be
labelled identically to RA mixture frequencies.
[Active calibration covariates, breseq_cmdline.cpp:2094–2106][breseq-cmdline];
[methods][breseq-methods]; [junction interpretation][breseq-predictor].

The [live manual][breseq-usage] and supplied report's `--nanopore` spelling differ from the inspected release:

- Exact released option: **`-x / --nanopore-fast-basecalling`**. Long-option matching is exact.
- It can be combined with `-p`; it changes alignment settings, sets homopolymer thresholds to four,
  and enables **`--polymorphism-no-indels`**, suppressing small polymorphic indels up to 50 bp from
  read-alignment or new-junction evidence.
- It therefore does more than reject indels in homopolymers of length four or more.
- Released help says it is unnecessary for high-accuracy basecalls. If breseq is added later, the
  explicit legacy preset should stay **off by default** for the stated SUP input.

Ordinary `-p` still rejects homopolymer-associated indel polymorphisms at length three and certain
substitutions creating a surrounding homopolymer of length five. It defaults to minor fraction 0.05,
two supporting reads per strand for each allele and score cutoff 2; its separate strand/quality-bias
test defaults off. These filters can remove genuine calls too.
[settings.cpp:228,311–320,550–577,618–625][breseq-settings];
[exact option parser][breseq-parser].

The usual FASTQ workflow performs its own mapping; a file whose longest read is at least 1,000 bases
is marked as long-read input and split into at-most-200-base pieces by default. Advanced name-grouped aligned-SAM input has alignment-score
assumptions and disables junction prediction. It is not equivalent to feeding the existing sorted
BAM into a small-variant caller. GenomeDiff-to-VCF conversion also loses some native evidence and
event semantics. These are integration costs, not proof of inferior ONT accuracy.
[Input/preprocessing settings][breseq-settings]; [GD2VCF implementation][gd2vcf].

### LoFreq and iVar: statistical acceptance is separate from frequency

LoFreq's Poisson-binomial error model combines base/mapping/alignment-quality evidence and applies
multiple-testing correction. Its SNV AF is nevertheless count-derived:
`alt_raw_count/coverage_plp`. In the inspected code, numerator counting and later alternate-specific
quality tests do not use exactly the same filters. Indel AF uses event count divided by pileup
coverage minus read tails. Multiple alternate SNVs and indel sequences can appear as separate
biallelic records; this is not a jointly fitted multiallelic mixture.
[Error model and count handling][lofreq-model]; [SNV/indel output][lofreq-call].
The indel path additionally suppresses a specific competing single-base insertion/deletion pair:
when the inserted and deleted base is the same A or T and **both** event fractions are below 0.05,
it skips those events. This hard-coded heuristic is labelled Illumina-motivated in the source;
it is not a general ONT homopolymer model or a universal 5% calling threshold.
[lofreq_call.c:641–718][lofreq-indel-filter].

Indels require `--call-indels` and BI/BD qualities. `indelqual --dindel` is explicitly
Illumina-specific; `--uniform` for other technologies requires a defensible error-rate assumption.
Adding a constant quality does not learn ONT homopolymer errors. BAQ/IDAQ address alignment
uncertainty, not arbitrary basecaller miscalibration; upstream discourages its Viterbi realigner for
non-Illumina data. Published ONT work disabling BAQ is not a universal setting prescription.
[Official commands][lofreq-commands]; [indel-quality source][lofreq-indelqual].

iVar reports each alternate passing frequency/depth thresholds, including rows whose PASS field is
false. SNV fractions use quality-filtered ungapped depth (with a gap-inclusive option), whereas
indels use upstream unfiltered pileup depth. Indels receive the configured minimum quality as a
placeholder. The release's Fisher-test PASS threshold is **0.01**, not 0.05. Source inspection also
found that its indel path uppercases sequence before checking lowercase to recognize reverse
support; indel ALT_RV should not be treated as validated strand evidence without a focused runtime
check. No such test was run in this research.
[iVar denominators/test][ivar-call]; [indel parsing][ivar-alleles].

### Operational differences that affect the output

| Tool | Input and processing | Filtering/depth details worth preserving |
|---|---|---|
| FreeBayes | Sorted BAM and reference; indexed inputs for region parallelism. Native VCF. Local allele combinations can increase work in dense/error-rich regions. | Coverage downsampling and skip-coverage are off by default. Skip-coverage can also remove nearby evidence. Duplicate-marked and secondary records are excluded in the examined parser. The derivative mask selected in the implementation plan (subject to user summary approval) retains supplementary and excludes QCFAIL; mate accounting must not be equated with pileup adjustment. Strand counts/bias annotations are available, not proof of a mandatory per-ALT strand gate. |
| breseq | FASTQ/reference plus its own mapping, calibration and junction stages; threads available. Native GenomeDiff/HTML; extra conversion for a VCF track. | Optional fold-coverage limiting is off. Long-read splitting and alignment filters affect evidence. HTML read-display limits are not calling-depth limits. |
| LoFreq | Sorted BAM/reference, indexes for regional/parallel operation; extra indel-quality pass when required. Quality-tail testing adds depth-dependent work. | Released cap 1,000,000; call minimum coverage 1 but default postfilter minimum 10. Default strand filter includes an FDR/imbalance condition; applying it to indels is separate. Unmapped/secondary/QCFAIL/duplicates and anomalous pairs are normally excluded; supplementary is not in that flag mask. |
| iVar | samtools mpileup stream to TSV; optional GFF coding-effect columns. Primer trimming is a separate operation when the library requires it. | Upstream mpileup controls caps and read handling. samtools 1.22.1 defaults to 8,000; `-d 0` removes that cap. The documented iVar recipe disables BAQ and passes quality-zero bases onward, then iVar applies its own threshold. Mate-overlap quality adjustment can affect SNP and indel denominators differently. |

Sources: [FreeBayes options/parser][fb-parameters], [read handling][fb-parser];
[breseq settings][breseq-settings]; [LoFreq defaults][lofreq-defaults],
[filters][lofreq-filter], [pileup][lofreq-pileup]; [iVar manual][ivar-manual];
[samtools 1.22.1 pileup source][samtools-pileup].
These are software facts, not measured runtime comparisons or recommended universal thresholds.
Primer trimming should depend on actual amplicon design, not on the sequencing provider's name.
No caller converts ordinary reads into independent molecule observations.

## What the comparative studies do and do not show

| Primary study | Relevant assay and observation | Transfer limit |
|---|---|---|
| [Zair et al., PLOS ONE, published 5 October 2026][zair] | Plasmid and E. coli mixtures; R10.4.1/v14, Dorado 0.5.3 SUP4.2.0; LoFreq 2.1.3.1. Reported complete plasmid recall at 10/15/19%; bacterial 10% SNV recall 88.7% at 300×; the genomic depth series approached an approximately 25% FDR plateau. Quality adjustment traded recall against false discoveries. | Closest direct SUP microbial/plasmid mixture study found; not the user's exact assay or a four-way benchmark. Genomic truth used ONT assemblies and pairwise alignment; subsamples are not biological replicates. Longshot/Clair3 comparisons used older versions and a task they were not designed for. |
| [Lüth et al., 2022][luth] | Non-UMI, long-PCR human mtDNA mixtures; R9.4.1/Guppy 5.0.11 SUP; FreeBayes 1.3.4, Mutserve2 and Nanopanel2. FreeBayes recovered minor SNVs but produced more false positives than Mutserve2 in that experiment. | Different chemistry/library/reference. Nanopanel2 used older HAC calls. The exact FreeBayes command supplement was inaccessible, so this is not verified evidence for the selected pooled-continuous profile. Indel performance was not established. |
| [Garcia-Pedemonte et al., 2023][garcia] | Synthetic SARS-CoV-2 spike-amplicon mixtures and wastewater; MiSeq and R10.4.1 260-bps SUP; LoFreq 2.1.5 versus iVar 1.3.1/Freyja 1.3.6. More recovered signatures could accompany more artifacts. | Lineage abundance combines calling with deconvolution. Detecting a lineage at 5% does not mean every signature SNV was detected; single-base insertions were excluded and biased lineage results were handled separately. Not stand-alone bacterial AF calibration. |
| [2026 persistent-bacteremia preprint][pseq] | Two S. aureus clones, five SNPs, 1–50% DNA mixtures, mean 1,073×; breseq 0.39.0; reported mean absolute AF error 0.016 with adjusted control thresholds. | The frequency experiment used **Illumina NextSeq 2000**. ONT helped construct the reference. This is not an ONT minor-allele validation, and the work was a preprint when inspected. |
| [Hall et al., 2024][hall]; [2023 wastewater caller comparison][wastewater] | The former compares modern bacterial ONT fixed-variant calling; the latter compares six callers on Illumina mixed viral samples. | Neither supplies a current-SUP microbial mixture ranking. Strong fixed haploid performance is not evidence for minority-allele sensitivity. |

The final Zair publication supersedes the earlier supplied preprint. Its abstract mentions 0.1%,
but the described plasmid mixtures are 1/5/10/15/19% and the bacterial mixture is 10%.
**Do not turn the abstract into a demonstrated 0.1% detection claim.** Its principal recall/FDR
endpoints are also not a comprehensive frequency-error calibration. The methods used LoFreq `-B`
(disabling BAQ) and uniform indel quality 50; neither setting is established as portable ONT
calibration by this assay. The 25% value describes the genomic depth series, not a matched
recall/FDR measurement for every mixture and parameter setting.

The Garcia-Pedemonte comparison used LoFreq `--no-default-filter`, while retaining its statistical
calling tests. LoFreq lineage abundance averaged only detected SNV signatures meeting its coverage
criterion; expected-but-undetected signatures were omitted. Freyja used barcode deconvolution.
Thus those abundance errors compare different estimators as well as callers; neither gives an
unbiased all-site AF-error measure for this feature. See Methods 4.6 and 4.8 of the [paper][garcia].

Separate [bacterial SUP assembly/cgMLST work][sup-errors] documents methylation-associated
substitutions and homopolymer indels in that endpoint, using Dorado 0.7.0/SUP5.0.0. This supports retaining context uncertainty, not predicting
an error rate for an unspecified newer basecaller. Increasing depth can reinforce systematic
errors as well as improve sampling. A homopolymer-only filter cannot eliminate every false call.

## Inventory of assessed alternatives

### Other callers and caller-related candidates

The four principal callers above are the detailed comparison. The following received scoped triage,
not equivalent release audits or runtime benchmarks.

| Candidate and primary tool/source link | Assessment for this decision |
|---|---|
| [Mutserve / Mutserve2](https://github.com/seppinho/mutserve) | Genuine heteroplasmy calling with ONT mixture evidence, not consensus-only or inherently UMI-dependent. The mtDNA-oriented workflow, top-two description and lack of documented indel VCF output make it a poorer general microbial first fit. The mtDNA study is relevant positive evidence within that assay. |
| [Variabel](https://gitlab.com/treangenlab/variabel), [published paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8921239/) | ONT-oriented cross-sample error filtering. The maximum AF <65% **and** maximum variation <5 percentage points condition identifies shared low-variation candidates for filtering; it is not a 65% reporting ceiling. Cross-sample filtering conflicts with independent-group scope; at least two samples are required for that part. |
| [Muver](https://github.com/niehs/muver) | Mutation-accumulation/ancestor-descendant analysis, originally demonstrated with yeast and an older Illumina-oriented stack. No in-scope modern-SUP mixture advantage established; not proven impossible. |
| [accuMUlate](https://github.com/dwinter/accuMUlate) | Mutation-accumulation experimental models, rather than arbitrary independently analyzed mixed populations. |
| [ClairS](https://github.com/HKU-BAL/ClairS) | Human somatic tumour/normal model is a different biological contract. Current documentation includes Illumina as well as long reads; “ONT-only” would be wrong. Human somatic validation does not establish microbial calibration. |
| [NanoMGT](https://github.com/genomicepidemiology/NanoMGT), [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387619/) | ONT marker-gene mixture/typing analysis; relevant population intent, but not arbitrary whole-reference dual-platform small-variant output. Recovered from the original shortlist. |
| [LoFreq3](https://github.com/andreas-wilm/lofreq3) | Separate successor investigated briefly. Maintainer preprocessing notes remain Illumina-oriented; a newer implementation is not demonstrated ONT calibration. Do not conflate it with the audited LoFreq2 release. |
| [Nanopanel2](https://github.com/popitsch/nanopanel2) | ONT panel somatic caller encountered in the mtDNA benchmark. Its documented input is basecalled FAST5 with Guppy probability information, tested with older Guppy/HAC settings. Not a drop-in current-SUP FASTQ/BAM plus Illumina solution. The older assay comparison does not prove permanent incompatibility with every future model. |
| [VarScan](https://varscan.sourceforge.net/using-varscan.html) | Encountered in the Illumina wastewater comparison. Configurable pileup count/frequency/significance filters and VCF make it a legitimate count-based alternative, not intrinsically consensus-only. No modern-SUP microbial-mixture advantage was established; not promoted over the selected multiallelic/local-event workflow. |
| [BCFtools call](https://samtools.github.io/bcftools/bcftools.html#call) | Multiallelic SNP/indel genotyping with explicit ploidy; not synonymous with its separate consensus command. An AF-like field or adjustable ploidy does not by itself establish continuous within-sample mixture calibration. Retained as useful variant-processing infrastructure, not the selected calling model. |
| [GATK HaplotypeCaller](https://gatk.broadinstitute.org/hc/en-us/articles/360040096812-HaplotypeCaller) | Encountered in the Illumina wastewater comparison. Germline local-assembly genotyping; upstream cautions about extreme fractions relative to ploidy. Not selected as a general microbial mixture caller. This does not classify all GATK tools as germline callers. |

### Fixed-genotype and consensus candidates encountered in ONT benchmarks

These candidates were encountered in the earlier benchmark search; their primary documentation was
checked while completing this inventory. They must not be silently substituted for a mixture caller
because they perform well on haploid isolate truth sets.

| Candidate | Reason not selected |
|---|---|
| [Clair3](https://github.com/HKU-BAL/Clair3) | Strong contemporary ONT models and haploid modes are relevant to isolate genotyping. Haploid precise/sensitive output rules do not establish calibrated unrestricted mixture fractions. Older low-frequency comparison results are not a verdict on all current Clair3 models. |
| [DeepVariant](https://github.com/google/deepvariant) | Supports ONT and Illumina, but documented core target is diploid germline genotyping with human-trained models. Not the same inference problem as arbitrary microbial within-sample proportions. |
| [Longshot](https://github.com/pjedge/longshot) | Diploid long-read SNV calling/phasing; it can genotype supplied indels but does not discover them in its documented workflow. Not unrestricted microbial mixed-population inference. |
| [Medaka](https://github.com/nanoporetech/medaka) | ONT consensus polishing and haploid variant workflow. It is not literally incapable of variant output, but consensus/fixed haploid calls do not meet the mixed-frequency contract. |
| [NanoCaller](https://github.com/WGLab/NanoCaller) | Long-read neural SNP/indel calling with haplotype/phasing machinery and haploid support. Those modes do not establish arbitrary population-frequency calibration or the dual-platform contract here. |

### UMI, consensus and specialized assay workflows from the user report

Ordinary SUP reads and sample barcodes do not establish molecule identifiers. Molecular consensus
can be valuable when the assay supplies appropriate redundancy, but cannot be assumed as a
preprocessing step for these inputs. A global consensus could erase minority alleles.

| Tool | Assessment |
|---|---|
| [umi-pipeline-nf](https://github.com/genepi/umi-pipeline-nf) | UMI-tagged amplicon workflow. Its use of FreeBayes/LoFreq/Mutserve downstream does not validate those callers on raw SUP reads. |
| [ConSeqUMI](https://github.com/JGEnglishLab/ConSeqUMI) | Consensus from UMI/repeated-molecule evidence; requires the matching assay and grouping, which have not been established here. |
| [VAULT / IDMseq](https://github.com/milesjor/VAULT) | UMI-labelled molecule analysis, including long/short-read applications. A different library/input contract, not an alternative generic caller switch. |
| [longread_umi](https://github.com/SorenKarst/longread_umi) | Long-read UMI amplicon processing; cannot manufacture molecule identity from untagged data. |
| [ONT pipeline-umi-amplicon](https://github.com/nanoporetech/pipeline-umi-amplicon) | UMI extraction, clustering and consensus pipeline; deferred with the assay scope. |
| [fgbio](https://github.com/fulcrumgenomics/fgbio) | General toolkit with molecular-index grouping/consensus functionality. Not itself a replacement population caller; useful if a future assay supplies the required indices. |
| [haplotyping-KIV2-nf v0.1.0](https://github.com/AmstlerStephan/haplotyping-KIV2-nf/tree/v0.1.0) | Specialized LPA/KIV-2 haplotype workflow, including consensus-BAM inputs; neither a generic caller nor merely mandatory preprocessing. |

The user also supplied these assay papers: [umi-pipeline-nf](https://doi.org/10.1093/bioinformatics/btag160),
[LPA UMI](https://doi.org/10.1186/s13073-024-01391-8),
[ConSeqUMI](https://doi.org/10.1093/nar/gkaf1304),
[VAULT](https://doi.org/10.1186/s13059-020-02143-8),
[longread_umi](https://doi.org/10.1038/s41592-020-01041-y),
[ClairS](https://doi.org/10.1038/s41592-026-03152-4), and
[PCR errors](https://doi.org/10.1371/journal.pone.0169774).
These links preserve the supplied provenance. Their full methods/results were **not all independently
audited**; the scope decisions above rely on the inspected primary tool descriptions, not blanket
acceptance of the supplied report or an assumption that PCR/UMI processing applies here.

### Assembly, phasing and lineage tools

| Tool | Assessment |
|---|---|
| [Flye / metaFlye, `--meta`](https://github.com/mikolmogorov/Flye) | Long-read de novo assembly/metagenome mode; changes the task from calling against assigned references. |
| [Strainy](https://github.com/katerinakazantseva/strainy) | Bacterial strain phasing/assembly; relevant domain, but a different output and inference contract. |
| [Floria](https://github.com/bluenote-1577/floria) | Strain haplotyping from variants and alignments; supports long or short reads. Not the missing per-site frequency layer. |
| [Floria-PL](https://github.com/jsgounot/Floria_analysis_workflow) | Workflow around strain phasing; no need to introduce it to publish per-group calls. |
| [HairSplitter](https://github.com/RolandFaure/Hairsplitter) | Splits collapsed assembly sequences using long reads and produces an assembly; outside assigned-reference analysis. |
| [myloasm](https://github.com/bluenote-1577/myloasm) | Modern long-read metagenome assembly; not per-reference AF calling. |
| [Freyja](https://github.com/andersen-lab/Freyja) | Encountered through the iVar comparative study. Lineage-barcode deconvolution is distinct from locus AF; the SARS-CoV-2 abundance endpoint must not be attributed to iVar alone. |

Aligners, trimming tools and evaluators mentioned only as dependencies or study methods were not
alternative caller proposals. Their incidental appearance does not imply that quickalign should
replace its mapping pipeline or import a study's complete preprocessing stack.

## Visualization and full-depth composition

JBrowse 4.3.0 already creates SNP coverage within the default BAM alignment display. Its mismatch
fractions describe the **selected BAM** under browser filtering. If the selected track is a sampled
display BAM, the evidence is sampled. The existing coverage BigWig contains total depth, not
A/C/G/T composition. At extreme density the full BAM may not render; choosing it is not a general
solution for inspecting all observations.
[JBrowse default display construction][jb-display];
[quickalign baseline README](../../README.md#display-tracks-and-coverage).

| Proposal actually assessed | Decision and semantics |
|---|---|
| [Native VCF VariantTrack / VcfTabixAdapter][jb-variants] | Preferred standard representation of accepted small-event calls. VCF fields retain allele identity; a variant track is not automatically an AF graph. Native caller VCF must remain distinguishable from derived display files. |
| [QuantitativeTrack / BigWig or indexed bedGraph][jb-quant] | Standard numeric display can support frequency/composition products. Exact integer counts must remain in a lossless export; floating plots are not the sole record. Sparse accepted-call AF and all-position composition have different missing/zero semantics. |
| [BAM SNP coverage and pileup][jb-display] | Already useful interactive observed evidence. Does not replace a reproducible full-depth export independent of display subsampling or successful BAM rendering. |
| [JBrowse multi-sample variant/genotype displays][jb-variants] | Genotype dosage/frequency across samples is not read-frequency within one sample. Do not repurpose that statistic as mixed-population AF. |
| [Quantseq](https://github.com/GMOD/jbrowse-plugin-quantseq) | Combines reference letters with one numeric signal, not an A/C/G/T mixture logo. Examined commit `0f7f54a5be1987a9abdb89ac802b59c32d72379c`; published 0.0.6 has an old `@jbrowse/core ^1.3.0` contract. Desktop 4.3/offline compatibility was not demonstrated. No custom plugin needed for this decision. |
| [MsaView](https://github.com/GMOD/jbrowse-plugin-msaview) / [JBrowseMSA sequence logos](https://github.com/GMOD/JBrowseMSA/blob/main/docs/user_guide.md) | Require aligned sequence rows; logo column frequencies/information content are not inferred population fractions from a VCF. Reconstructing rows would require additional sequence/haplotype assumptions. Not selected. |
| Breseq's native HTML / a new standalone viewer | Native HTML is useful if breseq is used, but no longer a selection requirement. A generic importer/exploration app would exceed quickalign's no-UI scope. Preserve portable original data and useful reporting without introducing a new generic application. |

Full-depth composition was explicitly selected because it adds reproducible counts at **uncalled**
positions, remains independent of caller acceptance, and can support dense-region inspection
without decoding every read. Its source must be the canonical full BAM, never a sampled display BAM.
“All-depth” means no silent cap/downsampling; it does not mean no read/base filters. The formal plan
must define flags, MAPQ/BQ, mate overlaps, BAQ, strand counts, N/deletion/ref-skip handling, coordinates
and zero-depth behavior. It need not equal FreeBayes DP, because their evidence units differ.
[samtools 1.22 pileup controls][samtools-manual].

For composition, the relevant default is specifically **htslib 1.22.1 proper-pair overlap adjustment**,
not unconditional removal of every overlapping mate. It applies to proper pairs with mapped mates;
with `-A`, non-proper pairs can enter the pileup and both overlapping observations remain. For agreeing
bases, one mate chosen by a read-name hash receives the summed quality (capped at 200), the other
quality zero. For disagreements, the higher-quality base survives with integer-truncated `0.8 × Q`;
equal qualities use the hash choice. The survivor can fall below the chosen minimum BQ, removing both
observations. BQ zero would retain the deliberately zeroed observations. Strand columns describe the
surviving mate, not two independent strand observations. Deletion mismatches receive special handling;
reference skips are not handled by that overlap routine.
[htslib sam.c:5910–6017,6030–6034][htslib-overlap].

Pileup deletion/ref-skip entries also face the base-quality threshold using the quality at their
pileup query position, rather than a separately calibrated event quality. They must not be presented
as quality-weighted indel frequencies. A depth-one deletion with quality character `*` (Q9) can differ
from the zero-depth `0 * *` representation, so the depth field matters. `-d 0` maps to `INT_MAX` in
samtools 1.22.1: it removes the normal depth cap, not finite memory/integer limits. Dense-data
feasibility remains a runtime question; no unlimited-depth performance measurement was made here.
[bam_plcmd.c:578–579,642–646][samtools-pileup].

Caller analysis and composition should remain independent of display seed/targets. The existing
full BAM and display/coverage behavior must remain intact when the optional mode is off. Original
caller data, derived displays and provenance must travel through relative local bundle paths.
The separately authorized `--skip_display_tracks` control is an operational choice, default false:
when enabled it should skip sampled display BAM production while retaining full BAM, coverage,
calling and composition. It does not change caller choice or frequency semantics. This is approved
future scope, not an assertion that the baseline already implements it; the revised formal plan
owns bundle, cache and default-session behavior.

## Remaining uncertainty and future extensions

LoFreq merits a future calibrated **SNV comparator**, not rejection because it has documented ONT
errors: the same evidence shows useful detection, and untested alternatives are not proven better.
Indel comparison needs separate justified BI/BD preparation and evaluation. Arbitrary Phred
subtraction, an Illumina Dindel preset or uniform Q50 borrowed from one study should not become
a universal ONT default.

Optional caller selection per read group and a breseq microbial structural-evidence branch are
reasonable future investigations. They would require explicit caller/version/filter provenance
and distinct frequency labels. They are not part of the first runtime integration, and they must
not force every group through four callers or silently combine their outputs.

Before any accuracy claim, representative controls should assess false positives, truth-site recall
and frequency error including missed calls. Separate SNVs from indels/repeats, cover useful depths,
and include a known multiallelic locus if that capability is claimed. A clonal negative and moderate
known mixtures are more relevant to this objective than promising an unverified rare threshold.
In-silico read mixing is a software check, not a complete test of physical-library bias.

Material missing facts remain exact chemistry/model, usable per-group depth and strand distribution,
library/primer protocol, reference divergence/repeats and desired frequency range. No numerical
detection limit follows from tool defaults, SUP branding or this report.

## Source verification and durable reproduction

The primary releases/source commits inspected were:

| Component | Release / commit |
|---|---|
| FreeBayes | [v1.3.10](https://github.com/freebayes/freebayes/releases/tag/v1.3.10), `b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993` |
| breseq | [v0.40.3](https://github.com/barricklab/breseq/releases/tag/v0.40.3), `1ff99323299a7c3d2089ae497a737982be0b65d1` |
| LoFreq2 | [v2.1.5](https://github.com/CSB5/lofreq/tree/v2.1.5), `8fe42b04dcd9775fb618d8004649421c0632b35c` |
| iVar | [v1.4.4](https://github.com/andersen-lab/ivar/releases/tag/v1.4.4), `e666e4c1663ba37a34b9d209b7bd5aea58299121` |
| JBrowse | [v4.3.0](https://github.com/GMOD/jbrowse-components/tree/v4.3.0), `3365240b9ad07ebcd2e060a745b5ebbc3120d773` |
| samtools pileup | [1.22.1](https://github.com/samtools/samtools/tree/1.22.1), `bam_plcmd.c`; [versioned 1.22 manual][samtools-manual] |
| htslib overlap handling | [1.22.1](https://github.com/samtools/htslib/tree/1.22.1), `sam.c`; linked source, not the floating manual, fixes the exact overlap semantics |

LoFreq's installation page mentions 2.1.6, but the fresh upstream tag listing and distribution
directory exposed 2.1.5 as the newest published tag/distribution. Its GitHub Releases page had no
release entries. Do not silently replace the audited source with master or LoFreq3.
[Installation](https://csb5.github.io/lofreq/installation/);
[distribution directory](https://github.com/CSB5/lofreq/tree/master/dist).

Critical source paths for reproduction are the linked files above: FreeBayes `src/Parameters.cpp`,
`src/freebayes.cpp`, `src/ResultData.cpp`, `src/Sample.cpp`, `src/AlleleParser.cpp`;
breseq `src/c/breseq/{settings,anyoption,identify_mutations,mutation_predictor,breseq_cmdline}.cpp`;
LoFreq `src/lofreq/{defaults.h,lofreq_call.c,lofreq_filter.c,lofreq_indelqual.c,plp.c,snpcaller.c}`;
iVar `src/{ivar,call_variants,allele_functions}.cpp`; samtools 1.22.1 `bam_plcmd.c`;
htslib 1.22.1 `sam.c`. GitHub `blob/<commit>/<path>` pages map to
`https://raw.githubusercontent.com/<owner>/<repo>/<commit>/<path>`. Use commit-pinned text for
semantic claims and preserve line numbering.

A bounded source-only reproduction, from a clean quickalign checkout, needs no package installation
or caller execution. For example:

```bash
test -z "$(git status --porcelain)" || exit 1
source_dir="${QUICKALIGN_RUN_BASE:-$HOME/quickalign-runs}/caller-sources-$(date -u +%Y%m%dT%H%M%SZ)-$$"
mkdir -p "$source_dir"
printf 'commit: %s   dirty: no\nstarted: %s\npurpose: caller source verification\n' \
  "$(git rev-parse HEAD)" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$source_dir/RUN.txt"
curl --fail --location -H 'Cache-Control: no-cache, no-store' -H 'Pragma: no-cache' \
  'https://raw.githubusercontent.com/freebayes/freebayes/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/src/ResultData.cpp' \
  -o "$source_dir/freebayes-ResultData.cpp"
sha256sum "$source_dir/freebayes-ResultData.cpp" > "$source_dir/SHA256SUMS"
nl -ba "$source_dir/freebayes-ResultData.cpp" | sed -n '310,325p;515,535p'
git status --short
```

Repeat with the exact source paths/commits above; record URL, retrieval date, hash and relevant lines.
Use `git ls-remote --tags https://github.com/CSB5/lofreq.git` for its tag inventory rather than
assuming a Releases API entry exists. For other inventory tools, linked primary README/manual
descriptions were inspected on 6 October; most were **not release audits**. Recheck their input/model
contracts before future adoption. The supplied assay DOI list explicitly distinguishes retained
provenance from fully inspected evidence.

The review follow-up independently re-read the material study passages and re-fetched the linked
released caller source. Durable verification anchors are:

| Claim group | Primary verification location |
|---|---|
| FreeBayes selection and frequency meaning | `Parameters.cpp:186–188`; `freebayes.cpp:573–582`; `ResultData.cpp:63–66,316–322,521–530`; `Sample.cpp:52–58`. These support model/output fit, not empirical ONT superiority. |
| Header safety, flags and threshold precision | `AlleleParser.cpp:295–325,2009–2035,3925–3929`; samtools `bam_plcmd.c:1032`; htslib `sam.c:5910–6034`. |
| breseq two-allele model, calibration, preset | `identify_mutations.cpp:992–1125,1775–1819`; `breseq_cmdline.cpp:2094–2106`; `settings.cpp:228,311–320,550–577,618–625`; `anyoption.cpp:548–569`. |
| LoFreq fractions, qualities, indel heuristic | `snpcaller.c:375–465`; `lofreq_call.c:130,332,396,641–718,813–860`; `lofreq_indelqual.c:310–328`; `defaults.h:38–77`; `plp.c:613–627`. |
| iVar fractions, PASS, indel parsing | `call_variants.cpp:3,14–29,103–170`; `allele_functions.cpp:96–121`. The strand concern is static inspection, not a reproduced runtime failure. |
| Zair | Published Methods: truth-set construction, bioinformatics and statistical analysis; Results: Figs 1 and 4, quality-adjustment analysis. Publication date and methods supersede preprint/abstract shorthand. |
| Lüth | Methods 2.1.3 and 2.2.3–2.2.4; Table 1 and Discussion. Exact FreeBayes options remain unverified because Supplementary Text 1 was not accessible; main-text comparisons are verified. |
| Garcia-Pedemonte | Methods 4.3–4.8 and Discussion: technology/models, caller versions, removed insertions and abundance estimators. |
| Persistent-bacteremia preprint | Results: measurement performance; Methods: WGS and variant identification/filtering. The lower control thresholds and Illumina frequency experiment are explicit. |
| Fixed-variant/context limits | Hall Methods: mutated-reference generation and haploid/major-allele assessment; wastewater Methods: Illumina sequencing; SUP cgMLST Methods and Discussion: model versions and assembly-error endpoints. |

This verifies the claims used here, not every supplement, all assay methods or all triaged software.
Linked publication sections are the durable recipe when article HTML line numbers change; preserve
retrieved text and hashes when repeating the check. The inaccessible Lüth command supplement remains
a gap and must not be silently reconstructed from contemporary FreeBayes documentation.

No caller executions, synthetic accuracy experiments, container checks or product gates were run
for this decision record. Source inspection establishes software behavior, while cited study
results retain their assay/version limits. It does not prove runtime feasibility of the eventual
container/module combination or performance on the user's files. The immutable historical
quickalign plans were consulted for the relevant design contracts, not re-audited as implementations.

[fb-parameters]: https://github.com/freebayes/freebayes/blob/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/src/Parameters.cpp#L186
[fb-emission]: https://github.com/freebayes/freebayes/blob/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/src/freebayes.cpp#L573
[fb-result]: https://github.com/freebayes/freebayes/blob/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/src/ResultData.cpp#L316
[fb-sample]: https://github.com/freebayes/freebayes/blob/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/src/Sample.cpp#L52
[fb-parser]: https://github.com/freebayes/freebayes/blob/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/src/AlleleParser.cpp#L430
[fb-readme]: https://github.com/freebayes/freebayes/blob/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/README.md
[gd]: https://breseq.barricklab.org/latest/genomediff-file-format/
[breseq-output]: https://breseq.barricklab.org/latest/output/
[breseq-identify]: https://github.com/barricklab/breseq/blob/1ff99323299a7c3d2089ae497a737982be0b65d1/src/c/breseq/identify_mutations.cpp#L992
[breseq-predictor]: https://github.com/barricklab/breseq/blob/1ff99323299a7c3d2089ae497a737982be0b65d1/src/c/breseq/mutation_predictor.cpp#L1685
[breseq-cmdline]: https://github.com/barricklab/breseq/blob/1ff99323299a7c3d2089ae497a737982be0b65d1/src/c/breseq/breseq_cmdline.cpp#L2094
[breseq-methods]: https://github.com/barricklab/breseq/blob/1ff99323299a7c3d2089ae497a737982be0b65d1/src/doc/methods.rst
[breseq-settings]: https://github.com/barricklab/breseq/blob/1ff99323299a7c3d2089ae497a737982be0b65d1/src/c/breseq/settings.cpp#L228
[breseq-parser]: https://github.com/barricklab/breseq/blob/1ff99323299a7c3d2089ae497a737982be0b65d1/src/c/breseq/anyoption.cpp#L548
[gd2vcf]: https://github.com/barricklab/breseq/blob/1ff99323299a7c3d2089ae497a737982be0b65d1/src/c/breseq/genome_diff.cpp#L4404
[lofreq-model]: https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/lofreq/snpcaller.c#L274
[lofreq-call]: https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/lofreq/lofreq_call.c#L813
[lofreq-commands]: https://csb5.github.io/lofreq/commands/
[lofreq-indelqual]: https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/lofreq/lofreq_indelqual.c#L310
[lofreq-defaults]: https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/lofreq/defaults.h#L38
[lofreq-filter]: https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/lofreq/lofreq_filter.c#L166
[lofreq-pileup]: https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/lofreq/plp.c#L613
[ivar-call]: https://github.com/andersen-lab/ivar/blob/e666e4c1663ba37a34b9d209b7bd5aea58299121/src/call_variants.cpp#L14
[ivar-alleles]: https://github.com/andersen-lab/ivar/blob/e666e4c1663ba37a34b9d209b7bd5aea58299121/src/allele_functions.cpp#L112
[ivar-manual]: https://andersen-lab.github.io/ivar/html/manualpage.html
[samtools-pileup]: https://github.com/samtools/samtools/blob/1.22.1/bam_plcmd.c#L1027
[samtools-manual]: https://www.htslib.org/doc/1.22/samtools-mpileup.html
[htslib-overlap]: https://github.com/samtools/htslib/blob/1.22.1/sam.c#L5910
[fb-readgroups]: https://github.com/freebayes/freebayes/blob/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/src/AlleleParser.cpp#L295
[fb-candidate]: https://github.com/freebayes/freebayes/blob/b0d8efd9fa7f6612c883ec5ff79e4d17a0c29993/src/AlleleParser.cpp#L3925
[breseq-usage]: https://breseq.barricklab.org/latest/usage-breseq/
[lofreq-indel-filter]: https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/lofreq/lofreq_call.c#L641
[zair]: https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0356259
[luth]: https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2022.887644/full
[garcia]: https://pmc.ncbi.nlm.nih.gov/articles/PMC10743471/
[pseq]: https://pmc.ncbi.nlm.nih.gov/articles/PMC13142475/
[hall]: https://pmc.ncbi.nlm.nih.gov/articles/PMC11466455/
[wastewater]: https://pmc.ncbi.nlm.nih.gov/articles/PMC10210938/
[sup-errors]: https://pmc.ncbi.nlm.nih.gov/articles/PMC12506013/
[jb-display]: https://github.com/GMOD/jbrowse-components/blob/3365240b9ad07ebcd2e060a745b5ebbc3120d773/plugins/alignments/src/LinearAlignmentsDisplay/model.ts#L224
[jb-variants]: https://github.com/GMOD/jbrowse-components/blob/v4.3.0/website/docs/config_guides/variant_track.md
[jb-quant]: https://github.com/GMOD/jbrowse-components/blob/v4.3.0/website/docs/config_guides/quantitative_track.md
