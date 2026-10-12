# Sequence analysis scope and responsibility record

> **Superseded on 2026-10-12.** The maintained record is
> [SCHAV scope and responsibilities](https://github.com/jonjoet/schav/blob/main/docs/discussions/sequence-analysis-scope.md).
> The contents below are preserved as a historical snapshot. Continue updates in
> SCHAV; the repository-name and creation questions below have since been settled.

Started from discussion on 2026-10-11; updated through 2026-10-12.
Recorded by GPT-6 Astra (`gpt-6-astra`).

The intended scientific task is to take a reference sequence, align reads and/or
consensus sequences, and call differences. The discussion is about which existing
and future projects should own that work. It began by reconsidering the proposed
quickalign PR17 circular implementation, rather than starting it.

**Status:** discussion record, not an implementation specification. The user has
authorized recording the discussion and research. Product work remains read-only.
There is no decision here to merge, revert, extract code, create a successor repo,
or change any existing pipeline. Earlier handoff instructions to begin implementation
do not govern this discussion.

## User directions

| Topic | Direction established in the conversation |
| --- | --- |
| quickalign | Return its intended scope to simple read alignment against references with basic calculated tracks. Variant calling belongs in gcev or its successor. |
| Successor purpose | Determine how reads and/or assemblies match a reference or intended sequence. Comparison methods should be flexible. |
| Population assumptions | Support assumed-clonal analysis, assumed-mixed analysis, or both, to help the user judge whether a sample is actually clonal. |
| Sequence types | Consider genome, plasmid and amplicon modes under a more general name. A separate plasmid verifier was considered, but the user leans toward the common purpose. |
| Execution interface | Remain a Nextflow pipeline with input files explicitly specified. |
| External automation | Plasmidsaurus detection/import and Benchling interaction belong in SLS or a new automation repo built on SLS and this pipeline. |
| splicemid | Treat its existing approach as an unsuccessful attempt, with potentially useful code and lessons. Revisit later with an approach drawn from mitochondrial genome analysis. Its specific goal of mixed structural plasmid populations does not belong in the gcev successor. |
| Vendor numerical evidence | Prefer Plasmidsaurus per-base TSVs over extracting numbers from AB1. The user generally trusts their bioinformatics and numbers; undocumented internals alone are not a reason to reject their evidence. |
| Independent per-base calculations | Retain our own calculation capability for samples without vendor TSVs and for use alongside vendor data. Vendor TSV inclusion and our calculations are independently controlled options; both can be output side by side with their sources identified. |

The original question of evolving gcev versus building a new gcev2 remains open.
`gcev successor` is a working description, not a chosen project name.
The user has proposed creating the successor repo and moving these records there;
the user has specified a private repository under `jonjoet` and is choosing its name.
Repository creation and document migration are waiting for that name.

## What goes where

| Component | Intended responsibility | Boundary or unresolved detail |
| --- | --- | --- |
| quickalign | Explicit read/reference assignments, alignment, basic calculated tracks and inspectable browser bundles. | Exact basic-track scope, including composition, remains open. Circular alignment can matter here independently of calling. |
| gcev successor | Reference/expected-sequence comparison using reads, consensus/assemblies, or both; differences and supporting evidence under explicit population assumptions. | File schemas, callers, modes, outputs and the extent of optional vendor-evidence support are not designed yet. |
| SLS or an automation repo above SLS and the pipeline | Automated vendor detection/import, result-file discovery and coordination with Benchling. | This discussion did not inspect SLS or decide whether that automation is inside SLS or a new repo. Generating pipeline input declarations is a plausible integration, not a settled interface. |
| asat | Assembly scaffolding/improvement and annotation transfer. | Remains a separate concern; not a mandatory prerequisite for every future verifier input. |
| splicemid or a future replacement | Reconsider mixed structural plasmid-population analysis separately. | Reuse specific code only after evaluating its assumptions; do not inherit the current clustering strategy or product goal. |

Ordinary structural differences between an observed assembly and its intended
reference can still belong in the successor. That does not imply reconstructing
all distinct structural molecules in a mixed plasmid sample. This is the proposed
interpretation of the user's scope exclusion, not a detailed structural-calling design.

## Why one analysis pipeline currently makes sense

The user summarized the common task as:

> fundamentally, the task is take a reference sequence, align reads and/or consensus, and call differences.

Different vendor deliverables initially suggested either multiple packages or a
vendor importer within the analysis package. The subsequent interface clarification
places automated Plasmidsaurus import and Benchling interaction outside the pipeline.
That removes a major reason to split the scientific analysis by vendor service.

The current working preference is therefore one analysis pipeline, with separate
internal workflows where evidence or assumptions differ. The final repository/package
choice is still open. Service-specific files may require explicit parsers inside the
pipeline if we decide to consume them; that is distinct from detecting services,
discovering downloads or managing vendor orders.

The following are design proposals to carry forward, rather than approved contracts:

- Keep evidence availability (reads, assembly or both), per-contig topology,
  population/ploidy assumptions, and reference roles separate. Genome/plasmid/amplicon
  presets need not silently determine all four.
- Preserve gcev's useful distinction between query/observed sequence, expected
  sequence and parent sequence. Retain coordinate ownership and donor evidence
  where relevant without requiring all inputs for every use case.
- Allow reads-only and assembly-only paths. Current gcev's finished-assembly/GFF
  entry requirements should not be inherited automatically for small constructs.
- Present evidence supporting a clonal interpretation alongside evidence it does
  not explain. Disagreement alone is not proof of a mixture.
- Distinguish supported agreement, supported disagreement and insufficient evidence.
- Preserve whether evidence is vendor-provided or independently calculated, and
  which sequence supplies its coordinates. A vendor-consensus table cannot simply
  be relabelled as an intended-reference table.

## Existing work to preserve and assess

quickalign main already has the simpler alignment-and-tracks scope. Mixed calling,
composition and independent display skipping are implemented on PR17's branch.
Consequently, reconsidering their destination does not itself require a functional
rollback on main. No decision has been made about PR17's eventual disposition or
about separating its independently useful display control.

The [circular-reference research note](../research/2026-10-10-circular-reference-findings.md)
preserves the important scientific findings and limits. Mapper/circular-coordinate
work, caller integration and browser alignment representation are distinct problems;
moving calling between repos does not settle all three.

The [Plasmidsaurus research note](../research/2026-10-11-plasmidsaurus-deliverables.md)
records service differences and the user's preference to use vendor TSV evidence.
Vendor evidence does not require independent recalculation as an acceptance gate,
but the pipeline must still offer its own per-base calculations independently.
Either source can be enabled alone, or both can be presented side by side.

The first local repository survey also identified these adjacent projects:

- `cc_homrecpred`: an upstream source of predicted intended sequences.
- `cc_dna_concat` and `crispr-drawer`: construct/design and donor context.
- `reannot`: annotation work, rather than the proposed comparison product.
- `mmseek`: sequence searching, with a different primary purpose.
- `oe_verify`: descriptive proteome comparison, rather than read/reference verification.
- `jt-dockerfiles/Services/Plasmidsaurus_AutoDownloader`: existing acquisition tooling
  identified in the survey; no decision to modify or incorporate it.

The survey was of available local repositories, not an exhaustive GitHub account audit.
As checked on 2026-10-11, splicemid's two issues concerned
[depth performance](https://github.com/jonjoet/splicemid/issues/1) and
[polished-consensus display](https://github.com/jonjoet/splicemid/issues/2).
Neither recorded the mitochondrial-analysis direction; no issue was created.

## Questions still open

1. Evolve gcev or create a successor repo; choose its eventual name and migration path.
2. Which basic calculated tracks belong in quickalign, and which PR17 components
   should be reused elsewhere or retained independently?
3. What are the exact explicit file/metadata contracts for each evidence type?
4. Beyond the established independent vendor-TSV and per-base-calculation options,
   which vendor outputs should be consumed and how should they influence the report?
   Parameter names, defaults and the exact side-by-side presentation remain open.
5. What do genome, plasmid and amplicon modes actually change? Which population and
   ploidy assumptions are configurable independently?
6. How should circular references, indel/complex representations, counts and coordinate
   transforms be handled in analysis and display?
7. Which current implementations can be reused with confidence? A shared library,
   direct pipeline dependency or copied modules has not been selected.
8. What evidence and reporting are sufficient to help assess clonality without
   implying structural-population reconstruction or calibrated clone abundance?

## Discussion history and provenance

- **2026-10-11:** user replaced the implementation handoff with a read-only scope
  discussion; proposed narrower quickalign and a broader gcev successor.
- **2026-10-11:** user clarified splicemid's failed-attempt status and excluded its
  mixed structural-population goal while retaining potential code reuse.
- **2026-10-11:** GPT-6.1 Sol (`gpt-6.1-sol`, Fast/priority) researched the five
  Plasmidsaurus services through Paseo. Parent agent checked key official pages.
- **2026-10-12:** side discussions clarified vendor software disclosure and the
  preference for TSV evidence without mandatory independent recalculation.
- **2026-10-12:** user reaffirmed Nextflow with explicit input files and placed
  automated Plasmidsaurus/Benchling interaction in SLS or an upstream repo.
- **2026-10-12:** user authorized these durable records. No new Opus second opinion
  on the suite architecture has been requested yet; the earlier circular-research
  Opus review is separate.
- **2026-10-12:** user clarified that using vendor TSVs does not replace our per-base
  calculation capability: the two options should be independently controlled and
  support side-by-side output. User also proposed creating the successor repo and
  moving the discussion/research there before further work, specifying private
  visibility under `jonjoet`; the repository name is pending.

Repository snapshots examined for this discussion:

| Repository or branch | Commit |
| --- | --- |
| quickalign main | `a2863b5d0aa40b66bff768b80437be6f173d09a6` |
| quickalign PR17 feature checkout | `426a4fd8e8a72556868fd9bb67f3999ab9c55cdb` |
| cc_gcev main | `002b0aa33199058f212de172afe1ae3855ae1049` |
| splicemid main | `f7b45ced640f885fa3fe074277151b6d15ce3703` |
| Other local README survey | cc_asat `5db41dc`; oe_verify `beb6773`; mmseek `0547621`; cc_homrecpred `507a795`; crispr-drawer `e74c1e3`; reannot `20a014f` |

This record lives in quickalign because that is where the reconsideration started.
If a successor repository is selected, explicitly move or link the record; avoid
maintaining conflicting copies. Keep user directions distinct from proposals when
updating it, and preserve the reasoning when a decision changes.
