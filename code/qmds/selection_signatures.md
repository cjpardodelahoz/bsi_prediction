# Selection signatures in the public E. faecium collection

## Aim and scope

Identify core loci with a small number of common, divergent protein allelic
families. Such architectures nominate candidates for functional and evolutionary
investigation; they do not by themselves establish positive or balancing selection.
The first stage is orthologous-group inference, not allelic-family discovery.

The source collection and uniform Prodigal/CheckM2 preprocessing are described in
[efaecium_public_genomes.qmd](efaecium_public_genomes.qmd).
Selection-specific scripts reside in `code/scripts/selection_signatures/`, and
their outputs and SLURM logs in `analyses/selection_signatures/`. The public
manifest, canonical Prodigal files, existing Pbp1B HMM/reference, and existing
genotype classifier are shared upstream inputs; they are not duplicated or
modified by this module.

## First-pass cohort

Include manifest rows satisfying all three criteria:

- `species == "Enterococcus faecium"`;
- `assembly_status == "complete"`;
- `checkm2_qc_status == "pass"`: completeness >=90%, contamination <=10%.

The current panel contains **638 genomes**: 432 RefSeq, 151 Mills, and 55
Grieshop/Behr. No host, ST, or clade filter is applied. In particular, this is
**not yet an A1-only panel**. Species labels and recorded assembly completeness
are metadata classifications, not new genomic validation of species or closure.
Counts are per accession, without additional patient or near-clone deduplication.

[prepare_selection_cohort.py](../scripts/selection_signatures/prepare_selection_cohort.py)
selects the cohort, checks QC metrics and Prodigal completion records, verifies
all required inputs, and freezes metadata and SHA-256 input checksums. It refuses
to replace an existing cohort. The local and HPC source manifests were checked
to have identical SHA-256 hashes before freezing.

## Software installation

[install_pgap2.sh](../scripts/selection_signatures/install_pgap2.sh) creates the dedicated
HPC conda environment `/data1/xavierj/carlos/conda_envs/pgap2` using conda-forge
and Bioconda. The script refuses to overwrite an existing environment and records
the resolved PGAP2 version, complete explicit package list, environment export,
and installed CLI help under the run's `environment/` directory.

Installation was submitted on 2026-11-10 as SLURM job **8961178** (4 CPUs,
16 GB RAM, 2 hours) and completed successfully in 5 minutes 26 seconds.
The installed version is **PGAP2 2.4.3**, with Python 3.10.

## Input compatibility and gene accounting

PGAP2 receives matching accession-prefixed **Prodigal GFF + original assembly
FASTA** pairs. The `.fna` in its input directory links to the original whole
assembly, **not** to the Prodigal CDS FASTA. Canonical FAA, CDS, GFF, and completion
records are preserved unchanged. No functional annotation is added at this stage.

[audit_pgap2_inputs.py](../scripts/selection_signatures/audit_pgap2_inputs.py) invokes
the **installed PGAP2 GFF parser** directly with its default protein-length cutoff
(20 aa), genetic code 11, and no reannotation/retrieval. It compares every retained
protein to the canonical Prodigal protein using the GFF `ID` embedded in the FAA
header. Cross-genome identifiers are accession plus original Prodigal ID.
It verifies frozen checksums and accounts for every original gene.

PGAP2 translates annotated CDSs using complete-CDS rules: terminal partial CDSs,
invalid start/stop codons, internal stops, and proteins below its length cutoff
can be excluded even when Prodigal emitted them. Exclusions are explicitly
recorded by accession, gene ID, partial flag, and reason; they are not silently
classified as biological gene absence. Unexplained losses or retained-protein
disagreements fail the audit, except for two explicitly verified default-parser
transformations:

1. A start-partial CDS can begin with a bacterial alternative start
codon, and PGAP2's complete-CDS translation changes its first residue to M.
This is permitted only at the biological start of a partial CDS when the
original residue matches ordinary code-11 translation of that codon.
2. Prodigal emits X at ambiguous codons that Biopython can sometimes resolve to
a unique amino acid (e.g. GGN -> G). This is permitted only when the canonical
residue is X, the original codon contains an ambiguity code, and PGAP2's residue
matches code-11 translation of that codon.

All other residues must agree. `translation_changes.tsv` records each changed
residue, position, original codon, and explanation; canonical Prodigal files are
not modified. For example, FM013 gene `4_1` is start-partial (`partial=10`), starts
with ATC, and changes only its initial I to M under PGAP2.
Prodigal partial flags describe genomic left/right ends; the audit interprets
the start-partial flag in the context of strand (e.g. FM015 gene `4_5` is
reverse-strand, start-partial with `partial=01`). Both orientations have
synthetic regression tests.

[audit_pgap2_inputs.sh](../scripts/selection_signatures/audit_pgap2_inputs.sh) distributes
this independent validation across a SLURM array, **25 genomes/task**, 1 CPU,
4 GB RAM, 30 minutes per task. The complete panel requires 26 tasks. Per-task JSON
results are merged and checked against the exact cohort before partitioning.

## Orthologous-group inference

[pgap2_selection.sh](../scripts/selection_signatures/pgap2_selection.sh) runs
`pgap2 main` jointly on the frozen panel using **default biological parameters,
including strict sensitivity**. Only input/output paths and thread count are
specified. There is no `--annot`/`--reannot`, `--retrieve`, `--exhaust_orth`,
`--accurate`, or alternative clustering override.

The **installed 2.4.3 defaults** include MMseqs2 clustering, DIAMOND alignments, identity
parameters 0.99/0.98/0.7, neighborhood radius 3, and genetic code 11. The installed
CLI help is retained as the authoritative version-specific parameter record.
The wiki's CD-HIT default is outdated relative to this installation; no override
is applied. Other installed defaults include `hconf_thre=1`, `max_targets=2000`,
`LD=AS=AL=0.6`, `evalue=1e-5`, CDS features selected using the GFF `ID` attribute,
and the 20-aa minimum protein length.
These identity parameters operate within PGAP2's multistage algorithm and are
not simple final within-locus identity cutoffs.

The pangenome is **one joint SLURM job**, not independent genome batches: splitting
the cohort into separate pangenomes would not infer a consistent global set of
groups. The job requests 16 CPUs, 128 GB RAM, and 24 hours; these are initial
resource reservations, not measured requirements. It must depend on successful
completion of the input-audit array.
[validate_pgap2_outputs.py](../scripts/selection_signatures/validate_pgap2_outputs.py)
checks exact audited-gene coverage in native annotations, protein FASTA, cluster
membership, and PAV copy counts, including unique assignment of every gene and
coverage of every cohort genome. A completed run must exit successfully, provide
all documented outputs, and pass these checks before publishing `complete.tsv`.

### Submitted jobs (2026-11-10)

| SLURM job | Purpose | Dependency |
|---|---|---|
| `8961178` | Install the dedicated conda environment | None |
| `8963546`, task 1 | Initial parser pilot; stopped on FM013's partial-start recoding | Installation succeeded |
| `8963785`, tasks 2-26 | Cancelled automatically after the initial pilot failed | Initial pilot |
| `8963828` | Cancelled automatically; no pangenome calculation started | Initial audits |
| `8964906`, task 1 | Second pilot identified the reverse-strand counterpart of partial-start recoding | None |
| `8965694`, task 1 | Strand-aware parser audit of 25 genomes; completed successfully in 16 seconds | None |
| `8965850`, tasks 2-26, concurrency 16 | Audit of the remaining 613 genomes | Successful strand-aware pilot |
| `8965891` | Cancelled after seven audit tasks flagged ambiguous-codon translation differences; pangenome never started | Previous audits |
| `8967148`, tasks 1-26, concurrency 16 | Full audit with both translation effects explicitly accounted for | None |
| `8967226` | Joint default-strict PGAP2 partition of all 638 genomes | Full audit `8967148` succeeds |

Audit task 1 also runs the preparation and parser/output-validation unit tests.
The joint job cannot start unless all input checks succeed. Failed dependencies
are blockers, not completed analyses; inspect SLURM status and logs before any
retry. The initial pilot verified the need for the explicit translation-change
accounting above; it did not alter inputs or run the pangenome.
The successful strand-aware pilot passed 13 synthetic tests before auditing the
real genomes. The final audit adds an ambiguous-codon regression test, for
**14 tests** in total (4 cohort preparation, 6 native-parser behavior,
4 output validation). Initial audit job `8965850` had 18 successful tasks and
7 failed tasks; its partial results are superseded by the full rerun.

### Validated input audit and completed run

The final audit **8967148 completed all 26 tasks with exit code 0:0**.
Its merged accounting covers all 638 selected genomes:

| Metric | Count |
|---|---:|
| Original Prodigal proteins | 1,846,746 |
| Proteins retained by PGAP2's default parser | 1,844,716 |
| Explicitly recorded exclusions | 2,030 |
| Explained changed residues, across 636 retained proteins | 1,674 |
| Partial-start residue changed to M | 153 |
| Resolvable ambiguous codon changed from X | 1,521 |

The 2,030 exclusions (about 0.11% of original proteins) are accounted for in
`excluded_genes.tsv`; the observed reasons are failed complete-CDS start/stop
validation and internal stop codons. No unexplained retained-protein differences
remain. The audit also verifies that input files still match their frozen hashes.

Job **8967226 completed successfully (exit 0:0) on node iscb027**, using the default strict
configuration. PGAP2's own loading log reports exactly **1,844,716 loaded genes
and 2,030 invalid/excluded genes**, matching the independent audit.
The job finished at **2026-11-10 18:43:56 EST** (23:43:56 UTC), with total
elapsed time **13 minutes 37 seconds** and SLURM-reported batch-step peak memory
**14,560,556 KiB (about 13.9 GiB)**, against the 128-GB reservation.

The scripted output validator passed: all **638 genomes** and **1,844,716
retained genes** are represented, every retained gene is assigned to exactly
one of **22,704 groups**, and membership/PAV copy counts agree. Frozen input
hashes were rechecked. Both `output_validation.json` and `complete.tsv` were
published. The partition log contains no warning/error lines beyond the
documented per-genome invalid-gene counts.

| PGAP2 category | Genome prevalence | Groups | Groups without duplicated genomes |
|---|---|---:|---:|
| Strict core | 100% | 641 | 566 |
| Core | >=99%, <100% | 810 | 686 |
| Soft core | >=95%, <99% | 268 | 215 |
| Shell | >=15%, <95% | 1,776 | 962 |
| Cloud | >0%, <15% | 19,209 | 18,012 |
| **Total** | | **22,704** | **20,441** |

Thus **1,451 groups occur in >=99% of genomes**, including **1,252 without
within-genome duplication**. At a >=95% presence threshold these become
**1,719 groups**, including **1,467 without within-genome duplication**.
The latter counts mean one copy in each genome where present, not presence
in every genome. These are initial screening sets, not validated biological
orthologs or evidence of selection. The relatively small strict core and large
cloud warrant checking population diversity and divergent-allele splitting
before interpreting apparent gene absence.

Completion records, summary statistics, detailed group metadata, membership,
and PAV matrices were fetched locally. Full sequence/annotation and graph/pickle
outputs remain on HPC; original inputs were not modified. No new analyses or
reruns were submitted during this completion audit.

### Execution and submission

Author scripts locally and sync the named scripts to the matching HPC directory.
All commands below run from the HPC project root via the authenticated SSH
connection. Check the user queue before each submission.

```bash
mkdir -p analyses/selection_signatures/logs
sbatch code/scripts/selection_signatures/install_pgap2.sh
python code/scripts/selection_signatures/prepare_selection_cohort.py \
  --project /data1/xavierj/carlos/bsi_prediction
sbatch --array=1 code/scripts/selection_signatures/audit_pgap2_inputs.sh
sbatch --dependency=afterok:PILOT_JOB_ID --array=2-26%16 \
  code/scripts/selection_signatures/audit_pgap2_inputs.sh
sbatch --dependency=afterok:PILOT_JOB_ID:AUDIT_ARRAY_JOB_ID \
  code/scripts/selection_signatures/pgap2_selection.sh
```

Run preparation with Python >=3.10; run auditing and PGAP2 with the new
environment (activated by the SLURM scripts). Submit the audit only after the
installation succeeds, or attach an `afterok` dependency to the installation.
Do not rerun preparation or replace inputs while downstream jobs are active.

## Output layout

The initial-run outputs are under `analyses/selection_signatures/pgap2_default/`;
the sweep, neighborhood, and logs have separate directories under
`analyses/selection_signatures/`:

| Location | Contents |
|---|---|
| `manifest_snapshot.csv`, `manifest.sha256` | Frozen full source metadata and checksum |
| `cohort.tsv` | Selected metadata, source paths, and input checksums |
| `input/{accession}.gff`, `input/{accession}.fna` | Links to canonical GFF and original assembly |
| `environment/` | Version, CLI defaults, exact package provenance |
| `audit/{task}.json` | Parser/protein validation and exclusions per task |
| `input_audit.tsv`, `excluded_genes.tsv` | Collection-wide gene accounting |
| `translation_changes.tsv` | Explicit partial-start recodings and resolvable ambiguous codons |
| `result/` | Native PGAP2 partition outputs and logs |
| `output_validation.json` | Validated output genome, gene, and cluster counts |
| `run_started.tsv`, `complete.tsv` | Joint-run lifecycle records |

Preserve `total.involved_annot.tsv`, `total.involved_prot.fa`, cluster membership,
PAV, duplication counts, and summary statistics. These are needed to reconstruct
per-locus proteins and nucleotide sequences; a PAV matrix alone is insufficient.
Original assemblies, Prodigal outputs, Prokka outputs, and the public manifest
are not modified.

## Interpretation and follow-up

### Pbp1B positive-control check

[check_pgap2_pbp1b.sh](../scripts/selection_signatures/check_pgap2_pbp1b.sh) and
[check_pgap2_pbp1b.py](../scripts/selection_signatures/check_pgap2_pbp1b.py) search the
**current canonical Prodigal FAA files**, not the historical mixed-annotation
public survey. The check was submitted as SLURM job **8977487**, requesting
1 CPU, 8 GB RAM, and 30 minutes.

For each frozen-cohort genome, the existing Pbp1B profile HMM is searched with
HMMER at full-sequence E-value <=1e-10. All reported hits are saved; the
highest-bit-score hit is the candidate Pbp1B, with the second-best score retained
to assess competition from related proteins. The canonical FAA checksum must
match the cohort freeze. Candidate gene IDs are joined to PGAP2 cluster
membership using accession plus original Prodigal ID.

Candidate proteins are globally aligned to the established `1179C_ST18`
reference using BLOSUM62, gap-open -10 and gap-extension -0.5. The existing
21-diagnostic-site classification rules are reused unchanged: >=11 shared sites
covered, >=80% agreement with the fast or slow consensus to call that type;
otherwise intermediate or insufficient coverage. Coverage, identity, all
diagnostic residues, protein length, and cluster are retained. The labels
describe sequence classes, not independently measured phenotypes.

Outputs are under `pgap2_default/pbp1b_check/`: `best_hits.tsv`,
`all_hmm_hits.tsv`, `best_hits.faa`, per-genome HMMER tables, and `summary.json`.
Cluster member counts are compared with best-hit counts to detect additional
members that could indicate paralog merging. This is a targeted positive
control, not a validation of every pangenome group.

#### Results: strict partitioning splits the Pbp1B control

Job **8977487 completed with exit 0:0 in 1 minute 21 seconds**. A candidate
Pbp1B was identified in every genome, but the candidates occupy **three PGAP2
groups**, not one:

| PGAP2 group | Best-hit genomes | Sequence classification | Total group members |
|---|---:|---|---:|
| `clust_585` | 467 | 467 fast-type | 467 |
| `clust_587` | 170 | 169 slow-type, 1 intermediate | 171 |
| `clust_586` | 1 | Fast-type, but only 467 aa | 1 |

The two major groups are both classified as **Shell**, despite together covering
637/638 genomes. Their best-hit genome sets are disjoint. A naive core-group
filter would therefore discard this positive control. The singleton
`clust_586` is accession `GCA_026073475.1`, gene `1_2087`, covering only 59.8%
of the 781-aa reference. Its fast-type call uses 16 covered diagnostic sites,
so it must not be interpreted as evidence of an intact full-length allele.

Most best hits have the expected lengths: **502 are 781 aa and 131 are 873 aa**.
Five are shorter (731, 467, 751, 509, and 774 aa). All best hits have >=97.1%
identity over the aligned reference/target residues, but that does not imply
full-length coverage; each row retains its coverage and length.

The extra member in `clust_587` is a second Pbp1B-like copy in **FM036**:
gene `7_2416` on contig_7 (781 aa) and gene `19_9` on contig_24 (873 aa).
Both are complete CDS predictions, and their HMM scores are nearly tied
(1856.1 versus 1853.9 bits). The best-scoring copy is the sole intermediate
call (6/21 fast-consensus and 15/21 slow-consensus matches). This genome must
be treated as an ambiguous multicopy case, not a clean one-allele observation.
The duplication's biological versus assembly origin has not been established.

**Conclusion:** default-strict PGAP2 does not preserve the major Pbp1B forms
in a single orthologous group. This supports a sensitivity comparison and/or
synteny-guided review of mutually exclusive homologous groups **before**
applying the core-locus filter. Do not automatically merge these groups:
review flanking context, the short predictions, and FM036 first. This check
establishes allele-associated splitting, not the precise algorithmic cause.
The new check's compact result tables and extracted best-hit proteins were
fetched locally; per-genome HMMER tables remain on HPC.

This default-strict run is a baseline. Inspect pbp1B as a known divergent-locus
control, and check that related PBP paralogs remain distinguishable. Strict
partitioning may split divergent same-locus alleles into mutually exclusive
clusters; inspect homologous clusters with conserved flanks before rejecting
them as non-core. Conversely, clusters containing multiple copies require
paralogy review before allelic analysis. Do not equate PGAP2 groups with a
validated one-to-one ortholog set automatically.

After validating locus definitions, determine core/single-copy membership, align
proteins and corresponding CDSs, identify major allelic families, quantify
frequency/evenness and divergence, and assess population-structure/recombination
confounding. Use the partial/exclusion and translation-change records to avoid
counting annotation-boundary artifacts as protein allelic differences.
For subsequent allele counts, retrieve canonical Prodigal FAA sequences by
accession plus gene ID; do not silently substitute PGAP2's retranslated proteins.
Complete-assembly ascertainment and uneven ST sampling mean this
panel is not a population-frequency estimate; candidate alleles should later
be evaluated in the broader QC-passing collection.

## Primary parameter sweep

The frozen 638-genome panel is used for **27 combinations** of:

| Parameter | Values |
|---|---|
| `--sensitivity` | strict, moderate, soft |
| `--orth_id` | 0.98, 0.95, 0.90 |
| `--hconf_thre` | 1.00, 0.99, 0.95 |

All remaining biological settings stay at the installed PGAP2 2.4.3 defaults.
Each configuration is a joint pangenome of the entire panel, not a genome batch.
The default combination reuses its validated native result files; only
**26 new pangenomes** are computed. Each new run gets a separate output directory
and cache, avoiding cross-configuration reuse of PGAP2 intermediate state.

[pgap2_grid.py](../scripts/selection_signatures/pgap2_grid.py) prepares the frozen
`configurations.tsv`, records cohort/HMM-hit/configuration checksums and software
version, summarizes validated partitions, and collects the 27 completed results.
[pgap2_grid.sh](../scripts/selection_signatures/pgap2_grid.sh) executes one combination
per array task and runs the existing exact gene-coverage/PAV validator before
publishing per-run metrics and completion records.

The array requests **16 CPUs and 128 GB RAM per task**, with **four concurrent
tasks**: at most **64 CPUs and 512 GB RAM reserved** for the grid. The baseline
task also requests these resources but only validates and summarizes existing
outputs. Time limit is 24 hours per task.

### Submissions and operational checks

- Initial array `8979005` exposed a CRLF parsing issue in the final TSV field:
  the reuse flag was not recognized, so new partitions were skipped and the
  missing-output validator failed. The array and its report job `8979055` were
  stopped; no successful new partitions were produced by that submission.
  Baseline task 1 completed successfully and was retained.
- Corrected array **`8979154`, tasks 2-27, concurrency 4**, is the active sweep.
  The submission script explicitly normalizes/validates the reuse flag; future
  configuration writers use LF line endings.
- Report job **`8979184`** depends on successful completion of the corrected
  array. It will not publish a success-shaped partial comparison if a run fails.

```bash
python code/scripts/selection_signatures/pgap2_grid.py \
  --project /data1/xavierj/carlos/bsi_prediction --prepare
sbatch --array=1-27%4 code/scripts/selection_signatures/pgap2_grid.sh
sbatch --dependency=afterok:GRID_ARRAY_JOB_ID \
  code/scripts/selection_signatures/report_pgap2_grid.sh
```

The commands above describe a fresh sweep; do not reinitialize the existing
grid or resubmit completed task 1. The actual corrected submission uses tasks
2-27 because the validated baseline summary is already complete.

### Reports and graphics

[report_pgap2_grid.sh](../scripts/selection_signatures/report_pgap2_grid.sh) collects
results only after every configuration has a completion record.
[plot_pgap2_grid.R](../scripts/selection_signatures/plot_pgap2_grid.R) generates a
written Markdown report, a 27-row metrics table, and four PNG comparisons under
`analyses/selection_signatures/pgap2_grid/report/`:

| File | Purpose |
|---|---|
| `report.md`, `metrics.tsv` | Written interpretation, per-configuration counts, raw diagnostics |
| `pangenome_grid.png` | Total groups, >=99% single-copy core, and duplicated-group heatmaps |
| `pbp1b_grid.png` | Pbp1B consolidation versus potential overmerging |
| `partition_stability.png` | Gene-pair co-clustering agreement with the default baseline |
| `pbp1b_class_partitions.png` | Fast/slow/intermediate composition within each run's groups |
| `pbp1b_cross.tsv` | Underlying allele-class/group counts |

Per-run `metrics.json` and `pbp1b_membership.tsv` remain under
`pgap2_grid/runs/{run_id}/`. Cluster names are **local to each run**; compare
gene membership, not matching `clust_` numbers across configurations.

Metrics include core presence at 100%, >=99%, and >=95%, copy-number excess,
and several Pbp1B diagnostics. High-confidence best-hit Pbp1B candidates require
>=90% reference coverage/identity and a >=100-bit lead over the second HMM hit,
excluding the two severe truncations and FM036's near-tied copies.
The all-copy diagnostic retains all **639 baseline Pbp1B-like members**.
Any additional genes merged into their groups are flagged, not automatically
declared errors. Baseline related-PBP groups `clust_297` and `clust_14839` are
provisional separation controls, not independently validated truth sets.

Pairwise co-clustering metrics distinguish splitting and merging **relative to
the default baseline**: baseline-pair retention falls with splitting;
the proportion of run pairs also found in the baseline falls with merging.
They are gene-pair-weighted and emphasize large families; baseline agreement
is a stability diagnostic, not accuracy. Do not select settings merely by
maximizing core size, baseline agreement, or successful Pbp1B consolidation.

Synthetic tests cover exact grid coverage, reuse, partition split/merge metrics,
strand-normalized neighborhoods, contig-edge handling, and end-to-end rendering
of all four sweep graphics.

### Completed sweep results (audited 2026-11-11)

All **26 new array tasks completed with exit 0:0**, taking 8m56s to 15m48s
each. Together with the reused baseline, all **27 configurations** passed
exact coverage checks for **638 genomes and 1,844,716 genes**. Report job
`8979184` completed successfully at **2026-11-10 20:40:57 EST**.
The complete report and graphics were fetched locally.

| Sensitivity | Total-group range | Single-copy >=99% core range | Runs consolidating high-confidence Pbp1B |
|---|---:|---:|---:|
| Strict | 22,461-22,704 | 1,252-1,289 | 0/9 |
| Moderate | 20,345-20,575 | 1,400-1,410 | 5/9 |
| Soft | 19,307-19,525 | 1,440-1,449 | 6/9 |

At `orth_id=0.98`, no configuration consolidated high-confidence Pbp1B.
At `orth_id=0.95`, moderate succeeded at `hconf_thre=1.00` and `0.95`, but
not `0.99`; soft succeeded at all three confidence thresholds.
At `orth_id=0.90`, moderate and soft succeeded at every confidence threshold.
Strict never consolidated all high-confidence candidates, even at 0.90.
The nonmonotonic response to `hconf_thre` cautions against interpreting this
parameter simply as a continuously increasing degree of permissiveness.

All **11 successful configurations** also placed all **639 baseline Pbp1B-like
copies**, including short predictions and FM036's extra copy, in a single group.
No configuration added noncontrol genes to the Pbp1B groups, merged Pbp1B with
either provisional related-PBP control, or crossmerged those two controls.
These limited controls do not establish genome-wide freedom from paralog merging.

A conservative **provisional working configuration** is
`sensitivity=moderate`, `orth_id=0.95`, `hconf_thre=1.00`:
20,539 groups, 1,400 single-copy >=99% core groups, and 1,583 single-copy >=95%
core groups. Its Pbp1B group (`clust_2771`, local to this run) contains best hits
from all 638 genomes: 468 fast-type, 169 slow-type, and one intermediate;
the extra FM036 copy brings group membership to 639.
It preserves 98.99% of baseline co-clustered pairs, while 96.03% of its own
co-clustered pairs also occur in the baseline. This is a stability diagnostic,
not independent accuracy. This configuration is not declared globally optimal:
broader locus/paralog controls and comparison with nearby successful settings
are still needed before freezing discovery groups.

[Full written report](../../analyses/selection_signatures/pgap2_grid/report/report.md)
and [all configuration metrics](../../analyses/selection_signatures/pgap2_grid/report/metrics.tsv).

![Pangenome group, single-copy core, and duplication comparisons across all 27 configurations.](../../analyses/selection_signatures/pgap2_grid/report/pangenome_grid.png)

![Pbp1B consolidation and potential overmerging diagnostics across the primary grid.](../../analyses/selection_signatures/pgap2_grid/report/pbp1b_grid.png)

![Gene-pair co-clustering agreement with the default baseline.](../../analyses/selection_signatures/pgap2_grid/report/partition_stability.png)

![Sequence-class composition of each configuration's Pbp1B groups.](../../analyses/selection_signatures/pgap2_grid/report/pbp1b_class_partitions.png)

## Pbp1B genomic neighborhood

[pbp1b_neighborhood.py](../scripts/selection_signatures/pbp1b_neighborhood.py) and
[pbp1b_neighborhood.sh](../scripts/selection_signatures/pbp1b_neighborhood.sh) extract
the **five canonical CDS predictions on each side** of each Pbp1B candidate.
This analysis replaces the earlier strict-run neighborhood analysis and uses the
provisional **moderate, `orth_id=0.95`, `hconf_thre=1.00`** partition for
both centers and flanks. The script checks the completed run and frozen input
hashes, requires all best hits in one selected-run group, and verifies that the
group members match the HMM candidate set. The center is displayed as `Pbp1B`,
while flank labels are run-specific PGAP2 groups. `summary.json` records the
run ID, center group, cohort, best-hit and membership checksums.

Order and strand are normalized to the Pbp1B transcription direction.
Excluded predictions remain `UNASSIGNED`; contig edges are explicit and are
not wrapped without validated circularity. Distances are gene offsets, not
physical base-pair distances. Patterns are exact ordered group-and-orientation
matches; they are not continuous DNA alignments.

```bash
sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
  code/scripts/selection_signatures/pbp1b_neighborhood.sh
```

Job **9201024** completed successfully in 33 seconds. It covers **638 best-hit
loci plus the extra FM036 copy** in selected group `clust_2771`. The extra copy
is retained in detailed tables but not counted in one-locus-per-genome plots.
There are complete +/-5-CDS windows for **637/638** best hits; both immediate
neighbors are available in all 638.

### Results

- There are **82 exact 11-gene patterns**; the most common contains 302 genomes,
  and the top 20 cover 570/638. None of the 82 exact patterns is shared between
  fast-type and slow-type genomes. This does not imply that individual flanks
  are unshared.
- The same immediate-upstream group and orientation (`clust_2370`, at -1) occurs
  in **445/468 fast-type and 168/169 slow-type** genomes. The intermediate has
  a different selected-run group at -1.
- Shared upstream groups `clust_19756` at -2 and `clust_18951` at -3 occur
  respectively in 434/468 and 379/468 fast-type, and 166/169 and 163/169
  slow-type genomes. Allowing positional shifts within five upstream CDSs,
  both groups are present in **633/638** genomes: 463 fast, 169 slow, and the
  one intermediate.
- At +1, `clust_4454` occurs in **446/468 fast-type** genomes, while slow-type
  genomes most often have `clust_5111` (92/169) or `clust_7` (70/169).
  The most common immediate flank pair occurs in 424 fast and one slow genome.

[plot_pbp1b_neighborhood.R](../scripts/selection_signatures/plot_pbp1b_neighborhood.R)
produces the graphics from tables under
`analyses/selection_signatures/pbp1b_neighborhood/`. Each horizontal bar in the
class-composition plot is one complete exact pattern; colors count sequence
classes, not independently measured phenotypes.

![The 20 most common strand-normalized Pbp1B neighborhoods.](../../analyses/selection_signatures/pbp1b_neighborhood/neighborhood_patterns.png)

![Most frequent assigned flank group and orientation at each offset, by allele class. Denominators include all genomes in that class.](../../analyses/selection_signatures/pbp1b_neighborhood/neighborhood_conservation.png)

![Allele-class composition of the displayed neighborhood patterns.](../../analyses/selection_signatures/pbp1b_neighborhood/neighborhood_class_composition.png)

The same job compares modal observed proteins for the 12 dominant flank groups
(>=10% at any +/-1 to +/-3 offset in either major class), using global BLOSUM62
alignments. Grey heatmap cells indicate <80% aligned-residue coverage of either
protein; they do not mean zero identity. None of the off-diagonal comparisons
meets that coverage threshold. For example, the modal `clust_4454` and
`clust_5111` proteins are 333 and 88 aa, with 23.9% identity across 88 aligned
residues and 26.4% coverage of the longer protein. This does not establish the
identity or function of the downstream loci.

**Interpretation:** shared upstream structure is now apparent without manually
combining distinct group labels, while downstream group composition remains
class-associated. These are associations in a non-deduplicated, structured
collection: group labels and predictions can still be imperfect, and this does
not establish selection, a physical breakpoint, or the mechanism of any
architectural difference. Continuous DNA comparisons and phylogenetic controls
are needed.

![Modal-protein similarity among dominant flank groups; grey indicates inadequate coverage.](../../analyses/selection_signatures/pbp1b_neighborhood/flank_protein_similarity.png)

## Protein-family discovery: locus audit

The discovery cohort uses the provisional moderate/0.95/1.00 partition, not
the stricter single-copy-core count in the sweep report. The initial locus audit
requires presence in at least 99% of the cohort, exactly one assigned copy in
at least 95%, and more than one copy in at most 1%. A missing assignment is not
assumed to be biological absence. Multicopy genomes are uncalled; no copy is
automatically selected. This permits evaluation of Pbp1B despite FM036.

[audit_family_loci.py](../scripts/selection_signatures/audit_family_loci.py)
checks partition and cohort provenance, retrieves canonical Prodigal proteins,
and verifies the frozen FAA checksums. Protein calls must have `partial=00`,
no internal stop, and only the 20 standard amino acids; ambiguous residues are
conservatively excluded. The initial audit does not filter on protein length,
since a real allelic family may have a substantial insertion. The subsequent
alignment stage must assess length and overlap. A locus is marked eligible
after protein QC if at least 95% of the full cohort have callable proteins.
Exact sequences are identified by SHA-256, with genome and ST mappings retained.

The audit writes `locus_audit.tsv`, `genome_calls.tsv`, `eligible_loci.tsv`,
`unique_proteins.faa`, provenance, and a completion marker under
`analyses/selection_signatures/family_discovery_audit/`. An incomplete directory
is not a successful result. Run through the SLURM wrapper, which also runs the
audit's regression tests:

```bash
sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
  code/scripts/selection_signatures/audit_family_loci.sh
```

Job **9205632** completed with exit 0:0 in 37 seconds; all four audit regression
tests passed. Of 20,539 groups, **1,600** passed the occupancy rules and all
1,600 also met the callable-protein threshold. Pbp1B (`clust_2771`) was present
in all 638 genomes, had 637 callable single-copy genomes and one multicopy
genome (FM036), and contained 64 distinct callable exact proteins. This is
an exact-sequence count, not the number of allelic families.

### Protein families and diversity screen

The following pipeline does not search for split groups,
infer a phylogeny, or perform candidate-level selection tests.

[family_prepare.py](../scripts/selection_signatures/family_prepare.py) freezes
the 1,600 callable loci and checks canonical Prodigal CDS files against the
cohort checksums. Complete CDSs are translated with code 11 and compared with
the canonical protein, including bacterial alternative starts. Translation
failures are explicitly excluded from nucleotide calculations but do not
silently alter protein calls. Each genome's ST and each protein's exact
sequence hash are retained in the input database.

[family_screen.py](../scripts/selection_signatures/family_screen.py) aligns
unique proteins with MAFFT `--auto`, then maps the alignment to the genomes
carrying each sequence. It uses the most frequent exact protein (ties resolved
by hash) as an anchor. Proteins with less than 80% reciprocal aligned-residue
coverage to that anchor are excluded from family calculations and reported
separately. A locus is not clustered if fewer than 607 of the 638 genomes remain
or if any retained pair has less than 80% reciprocal coverage. Overlap filtering
can exclude genuinely divergent or structurally different alleles; inspect the
exclusions and original alignments before interpreting a negative result.

The amino-acid distance is the mismatch fraction at positions containing a
residue in both aligned proteins; gaps are not substitutions. No additional
column-confidence mask is applied, so ambiguous homology within an otherwise
well-covered alignment remains a limitation. Gap patterns are recorded
separately and do not determine the clusters. Exact sequence counts, gap
patterns, distance and overlap matrices, alignments, and call mappings are
retained for each locus. A pair with no comparable residues has an explicitly
missing distance.

Complete and average linkage are evaluated at mismatch fractions of 0.001,
0.0025, 0.005, 0.01, 0.02 and 0.05. Each exact protein has one clustering
observation; family frequencies count genomes. A major family has at least 5%
of the retained callable genomes and at least 10 genomes. Every family, not only
major families, remains in the assignment table. Stability between adjacent
thresholds and agreement between linkage methods use the genome-weighted
adjusted Rand index (ARI). A descriptive ranking counts the longest run of
adjacent thresholds with 2–4 major families and adjacent ARI >=0.95; this
criterion is not a selection test or an automatic biological classification.
The 1% threshold is displayed for convenience, not declared optimal.

For nucleotide comparisons, validated complete CDSs are backtranslated onto
their exact-protein alignments. Mean nucleotide diversity uses columns with
unambiguous bases in at least 80% of the retained protein calls. Fourfold-site
diversity (`pi4`) uses third positions where all observed unambiguous codons
have the same fourfold-degenerate two-base prefix. It is a restricted proxy,
not a full synonymous-diversity or dN/dS estimate. Locus-level protein diversity
is compared descriptively with loci within a factor of two in alignment length
and nonzero `pi4`, each with at least 20 fourfold sites; a percentile is shown
only when at least 20 other loci match. This empirical comparison does not
model local ancestry, recombination, or a formal null distribution.

To assess sampling sensitivity, each locus and clustering configuration is
also evaluated in 100 reproducible draws of one genome per known ST. Unknown
STs are excluded from these draws and remain in the full-sample results. The
median and 2.5–97.5% draw quantiles of the second-largest family frequency are
reported alongside ST counts for each family. ST is a coarse sampling proxy,
not a phylogeny or a population-representative weighting scheme.

[family_indels.py](../scripts/selection_signatures/family_indels.py) tabulates
inserted and deleted residues and gap runs for each retained exact protein,
relative to the modal anchor sequence. These are alignment-relative differences;
neither their ancestral direction nor the number of historical events is known.
[family_intermediates.py](../scripts/selection_signatures/family_intermediates.py)
screens loci with exactly two major complete-linkage families at a chosen
threshold, preferring 1%, then 2%, 0.5%, 0.25%, 0.1%, and 5%. It reports
distances to each major family and flags approximately equidistant sequences.
It also identifies alignment columns where each family has a different
>=90%-frequency residue, and flags proteins with different family-like signals
in separate 100-column windows. A window needs at least three callable
diagnostic positions with >=80% matching one family. These are exploratory
flags, sensitive to clustering, alignment, short windows, and common ancestry;
they do not establish intermediacy, recombination, or mosaic ancestry.

The workflow uses the MAFFT, Python, NumPy, SciPy and Biopython already installed
in the existing PGAP2 environment and the established R plotting environment:

```bash
sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
  code/scripts/selection_signatures/family_prepare.sh
sbatch --array=1-80%12 --chdir=/data1/xavierj/carlos/bsi_prediction \
  code/scripts/selection_signatures/family_screen.sh
sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
  code/scripts/selection_signatures/family_report.sh
```

In practice, preparation must succeed before the arrays start, and the report
must wait for all array tasks. Outputs are under
`analyses/selection_signatures/family_discovery/`. Scripts refuse to overwrite
existing task directories. A completed report validates task provenance,
expected locus counts, and assignment counts before generating summary tables
and graphics; the report completion marker is written only after plotting.

For alignment sensitivity, [family_accurate.py](../scripts/selection_signatures/family_accurate.py)
realigns Pbp1B and up to the ten highest-ranked other loci with at least two
stable 2–4-family thresholds using MAFFT `--localpair --maxiterate 1000`.
It reapplies the same anchor and overlap rules and compares family assignments
against the first-pass alignment by ARI among genomes retained by both. This
is a sensitivity analysis, not a proof of correct homology.

On 2026-11-11, initial preparation `9205838` was cancelled because random
database updates on shared storage were slow; its partial directory was
preserved as `family_discovery_incomplete_9205838`, and its queued dependents
were cancelled. The revised preparation uses node-local temporary storage
before copying the completed database to the analysis directory. Replacement
jobs are: preparation `9207810`, pilot array `9207822` (tasks 1 and 20,
including Pbp1B), pilot verification `9207823`, remaining array `9207828`,
report `9207830`, accurate-alignment array `9207833`, and accurate-alignment
verification `9207835`. These are connected by `afterok` dependencies;
queued or submitted jobs are not completed results. Preparation `9207810`
completed with exit 0:0 in 2 minutes 38 seconds: all **1,018,826** callable
CDSs were valid complete translations matching their canonical proteins.

After the first screen completed, an independent overlap-matrix audit
(`9209157`) found **zero** no-overlap pairs among 1,083,809 matrix cells.
The screen was nevertheless hardened so a pair with no comparable residues
is represented by a missing distance rather than zero. Seven regression tests,
including this edge case and a synthetic 610-genome MAFFT-to-screen integration
test, passed in job `9209180`. The first screen was preserved under
`family_discovery/archived_screen_9207828/` and rerun with the hardened code:
pilot `9209186`, pilot check `9209188`, remaining array `9209190`, report
`9209192`, accurate-alignment array `9209195`, and accurate report `9209196`.
Indel-summary job `9209837` completed with exit 0:0, including three tests.
The first intermediate scan `9210256` was superseded by `9210284`, which also
includes loci with two major families at thresholds other than 1%. Job
`9210284` completed with exit 0:0, including three tests. Plot-only job
`9210705` regenerated the figures with readable integer Pbp1B family ranks.

### Initial results

The pilot, all 78 remaining array tasks, both report stages, and all 11
accurate-alignment tasks completed with exit 0:0. Of 1,600 loci, **1,424**
were clusterable; **156** retained at least one pair below 80% overlap, and
**20** had fewer than 607 calls after anchor-overlap filtering. These 176
groups have no family assignments, rather than a made-up distance or group.
The [locus metrics](../../analyses/selection_signatures/family_discovery/report/locus_metrics.tsv)
and per-locus exclusions distinguish these cases.

At the illustrative 1% threshold, complete linkage produced one major family
for 630 of the 1,424 clusterable loci; 571 had two, 182 had three, 28 had four,
and 13 had five or more. Across thresholds, **830** loci had 2–4 major families
over at least two adjacent cuts with ARI >=0.95. This is a permissive *screen
flag*, not a count of loci under selection or of independent biological
allelic families. In particular, adjacent low thresholds can produce identical
partitions simply because a single amino-acid difference is larger than both
thresholds, and common proteins may reflect shared population ancestry.
The [ranking](../../analyses/selection_signatures/family_discovery/report/candidate_ranking.tsv)
is exploratory; its top loci are not independently validated.

For Pbp1B, two proteins failed the anchor-overlap filter and FM036 remained
uncalled for multicopy status, leaving **635** genomes. At the 2% cut, complete
linkage produced two families corresponding exactly to the diagnostic
sequence labels among these calls: **466 fast-type and 169 slow-type**. At 1%,
the slow-type proteins were split into groups of 117 and 52, with the fast-type
proteins in a 465-genome group and a singleton. For the 2% cut, the median
second-family frequency in one-genome-per-known-ST resampling was **26.0%**
(2.5–97.5% draw quantiles 25.3–27.4%); these quantiles measure only this
resampling scheme, not population-frequency uncertainty. Pbp1B's descriptive
amino-acid divergence was at the **54th percentile of 24 matched loci** under
the provisional length/`pi4` matching rule; this is not evidence for or
against selection.

The [indel summaries](../../analyses/selection_signatures/family_discovery/report/indel_variants.tsv)
cover 33,301 retained exact proteins across the 1,600 loci. For Pbp1B,
131/635 genomes carry a 92-residue insertion relative to the modal anchor.
That is an alignment-relative description, not a reconstruction of insertion
or deletion history.

The intermediate/mosaic scan evaluated **1,048** loci with two major families
at one of the tested thresholds. It flagged at least one potentially
intermediate genome at 80 loci and a putative mosaic at 13 loci under the
specific heuristics above. These counts are exploratory, not validated
biological calls. For Pbp1B at 2%, 17 columns met the diagnostic-site criterion,
and no retained protein met either flag. FM036 and the two low-overlap proteins
were not assessed. See the [locus summaries](../../analyses/selection_signatures/family_discovery/report/intermediate_mosaic_loci.tsv)
and [protein-level flags](../../analyses/selection_signatures/family_discovery/report/intermediate_mosaic_variants.tsv).

All 11 accurate reruns gave ARI 1.0 at all tested thresholds for both linkage
methods. However, the first-pass `--auto` logs show that MAFFT had already
chosen the same **L-INS-i** strategy for all 11 loci; these reruns therefore
confirm reproducibility under essentially the same alignment strategy, not an
independent robustness test.

[Screen summaries and ranking](../../analyses/selection_signatures/family_discovery/report/)
and [accurate-alignment comparisons](../../analyses/selection_signatures/family_discovery/accurate/).
Complete per-locus alignments, calls, distance and overlap matrices, and the
input database are retained on HPC; the compact report, plots, Pbp1B locus,
and accurate-rerun results have also been fetched locally.

![Numbers of groups retained by the screening stages.](../../analyses/selection_signatures/family_discovery/report/eligibility.png)

![Number of exact proteins per locus.](../../analyses/selection_signatures/family_discovery/report/exact_variants.png)

![Major-family counts across substitution-distance thresholds.](../../analyses/selection_signatures/family_discovery/report/families_by_threshold.png)

![Second-family frequencies and between-family divergence at 1%, with Pbp1B highlighted.](../../analyses/selection_signatures/family_discovery/report/frequency_separation.png)

![Second-family frequencies and between-family divergence at 2%, with Pbp1B highlighted; axes and colors match the 1% plot.](../../analyses/selection_signatures/family_discovery/report/frequency_separation_2pct.png)

![Full-cohort and ST-balanced second-family frequencies at 1%.](../../analyses/selection_signatures/family_discovery/report/st_balancing.png)

![Protein divergence and covered-site nucleotide diversity.](../../analyses/selection_signatures/family_discovery/report/protein_nucleotide_diversity.png)

![Pbp1B family assignments against diagnostic sequence labels.](../../analyses/selection_signatures/family_discovery/report/pbp1b_family_control.png)

![Agreement between complete and average linkage across thresholds.](../../analyses/selection_signatures/family_discovery/report/linkage_stability.png)

## Ranking discrete family structure at 1%

This follow-up ranks **the two largest families** at the 1% complete-linkage
cut, even when the locus has additional major families. Of the 1,424
clusterable loci, 794 have at least two major families and can be evaluated.
Only loci meeting all three criteria enter the ranking:

1. The raw frequency of the second-largest family is >=10% of callable genomes.
2. The existing median second-family frequency across 100 one-genome-per-known-ST
   draws is >=10%. In each draw families are ranked by their sampled frequency;
   the second-ranked family can differ from the second-largest in the full
   collection. Unknown STs are omitted from the draws.
3. The 10th percentile of the between-family amino-acid distance distribution
   exceeds the **larger** of the two individual 90th percentiles of the
   within-family distance distributions. The difference is the separation gap.

The distributions weight every unordered genome pair equally, including
zero-distance comparisons between genomes with identical proteins. Distances
are the fraction of different residues among positions with residues in both
proteins; gaps are excluded. Percentiles use linear interpolation. Thus the
gap is a descriptive summary of a partition inferred from these same
distances, not an independent statistical test. This weighting can emphasize
frequently sampled STs, and selecting a positive gap does not guarantee that
every between-family distance exceeds every within-family distance.

The **223 qualifying loci** are ordered by the median number of differing
aligned residues between the two largest families, again genome-pair weighted.
Ties receive the same competition rank. The [full ranked table](../../analyses/selection_signatures/family_discovery/discrete_ranking_1pct/ranking_st.tsv)
includes the range of amino-acid lengths among all retained callable proteins,
the length range within the top two families, and minimum, median, and maximum
number of comparable aligned residues across pairs in those two families.
It also includes raw and ST-balanced frequencies, ST counts, separation
percentiles, gap, and linkage agreement. The [all-locus table](../../analyses/selection_signatures/family_discovery/discrete_ranking_1pct/all_loci.tsv)
includes nonqualifying loci with at least two major families.

| Rank | Selected-run PGAP2 group | Median differing residues | Second-family frequency | Separation gap | Callable protein length (aa) | Comparable pair length (aa), min–median–max |
|---:|---|---:|---:|---:|---:|---:|
| 1 | `clust_1357` | 33 | 12.5% | 2.44 percentage points | 895–1,064 | 961–1,064–1,064 |
| 2 | `clust_6580` | 30 | 12.6% | 6.20 percentage points | 388–403 | 388–403–403 |
| 3 | `clust_312` | 27 | 41.0% | 4.74 percentage points | 498–554 | 549–549–549 |
| **4** | **`clust_2771` (Pbp1B)** | **23** | **18.4%** | **2.43 percentage points** | **731–873** | **751–781–781** |
| 5 | `clust_5747` | 22 | 35.2% | 3.60 percentage points | 448–530 | 522–528–528 |

These group IDs are local to the selected PGAP2 run; their functions and
orthology have not been independently validated. Ordering by an absolute
residue count favors longer comparable proteins, so the ranges and fractional
distances must be considered when interpreting the list. At 1%, Pbp1B has
three major families: its two largest contain 465 fast-type and 117 slow-type
genomes, while a second slow-type family contains 52 genomes. The rank compares
only the first two, not the entire fast-versus-slow partition.

For Pbp1B, each of the top two within-family 90th percentiles is **0.384%**,
and their between-family 10th percentile is **2.817%**. The second-largest
family has a median ST-balanced frequency of **14.4%** (2.5–97.5% draw
quantiles **13.7–15.1%**); the two full-sample families contain known STs
in 110 and 23 categories, respectively, with seven STs shared. The counts
are not independent lineages or phylogenetic replicates.

As an additional sensitivity check, 100 independently seeded draws of one
genome per known ST recompute the gap for the **fixed two full-sample
families**, without reclustering. Draws with fewer than two genomes in either
family have no gap; the table records the number of valid draws. Pbp1B has a
positive gap in **100/100** valid draws, with median **2.30 percentage points**.
The [ST sensitivity table](../../analyses/selection_signatures/family_discovery/discrete_ranking_1pct/st_sensitivity.tsv)
reports the median, 2.5–97.5% draw quantiles, positive-gap fraction, and valid
draw count. This check is descriptive and is **not an additional filter**.
It does not replace a phylogeny, re-cluster the draws, or establish selection.

The following figure places the ranked candidates in the context of all 794
loci with at least two major families: grey points are all evaluated loci,
blue are the 223 that pass the criteria, orange marks top-ten ranks, and the
purple diamond is Pbp1B. The vertical dashed line marks zero separation gap.
Point labels are competition ranks; overlapping labels may be omitted.

![Discrete-family ranking landscape, with top candidates and Pbp1B highlighted.](../../analyses/selection_signatures/family_discovery/discrete_ranking_1pct/ranking_landscape.png)

[discrete_ranking.py](../scripts/selection_signatures/discrete_ranking.py) and
[discrete_st_sensitivity.py](../scripts/selection_signatures/discrete_st_sensitivity.py)
perform the calculations; [plot_discrete_ranking.R](../scripts/selection_signatures/plot_discrete_ranking.R)
generates the figure. Pilot tasks `9353689` and `9354039`, remaining arrays
`9353812` and `9354128`, collection jobs `9353833` and `9354150`, and plot
job `9353841` completed successfully. Regression tests run in the arrays;
the Pbp1B gap and median were also independently recomputed from its alignment
and 54,405 between-family genome pairs.

## Chromosome distribution in ATCC 700221

The requested reference, **GCA_001594345.1 (ATCC 700221)**, is not a member of
the frozen discovery cohort. Positions are therefore assigned by protein
homology, not by an existing PGAP2 group membership. The public NCBI GenBank
assembly supplies annotated translations for chromosome **CP014449.1
(2,859,123 bp)** and plasmids CP014450.1, CP014451.1, and CP014452.1. Input
accessions, replicon lengths, and the compressed GenBank checksum are recorded
in [preparation.json](../../analyses/selection_signatures/family_discovery/reference_candidates/preparation.json).

DIAMOND sensitive searches query every canonical exact protein from the 1,600
occupancy-eligible groups against the 2,725 translated reference CDSs, including
plasmids. Hits require at least 80% amino-acid identity, at least 80% coverage
of **both** proteins, and E-value <=1e-10. The highest bit score across alleles
defines each group-to-reference-CDS score. A placement must be a unique best
reference CDS for the group and a unique best group for that reference CDS.
Ties and nonreciprocal matches are explicitly excluded; these are orthology
proxies, not proof of orthology. Reference pseudogenes without translations
are not searchable. No qualifying placement does **not** establish absence.

Of the **223 passing loci, 201 map to the chromosome**, none confidently map
only to a plasmid, and 22 lack a qualifying hit. The mapped denominator for
the distribution analysis is **1,308 of the 1,424 clusterable loci**, not all
annotated genes or all occupancy-eligible groups. Overall, 1,455 of the 1,600
occupancy-eligible groups have reciprocal placements; 145 lack a qualifying
hit, with no tied/nonreciprocal placements in this run. The
[mapping table](../../analyses/selection_signatures/family_discovery/reference_candidates/locus_reference_mapping.tsv)
includes every group, placement status, scores, both coverages, reference
product, coordinates, and the canonical protein used for its best hit.

**Pbp1B maps to AX771_09665, positions 1,961,793-1,964,138 on the positive
strand**, with a 100%-identity, full-length protein match. The older reference
product is the nonspecific label "transglycosylase"; the Pbp1B identity comes
from our independently validated discovery group, not from that product label.

![Passing loci in blue on the ATCC 700221 chromosome, with Pbp1B in pink and mapped clusterable loci in grey. Lower tracks show passing counts and passing fractions in 100-kb windows.](../../analyses/selection_signatures/family_discovery/reference_candidates/chromosome_distribution.png)

The lower tracks use fixed, nonoverlapping 100-kb windows, assigning each
locus by its CDS midpoint; the final bin is shorter. The black expectation
line is the number of mapped clusterable loci per bin multiplied by the
chromosome-wide passing fraction, **201/1,308 = 15.4%**. Thus a blue peak alone
is not sufficient to call a concentration: the eligible-gene denominator
must also be considered.

There is a conspicuous **1.9-2.1 Mb concentration containing Pbp1B**:
52 of 106 mapped clusterable loci pass (49.1%), approximately 3.19 times the
chromosome-wide fraction. This span contains **25.9% of the 201 mapped
candidates** in approximately 7% of the chromosome. Other enriched fixed
windows occur at 0.2-0.3 Mb and 2.4-2.5 Mb.

| Window (Mb) | Passing / mapped clusterable loci | Passing fraction | Fold over chromosome-wide fraction |
|---|---:|---:|---:|
| 0.2-0.3 | 10 / 24 | 41.7% | 2.71 |
| 1.9-2.0 | 27 / 48 | 56.3% | 3.66 |
| 2.0-2.1 | 25 / 58 | 43.1% | 2.80 |
| 2.4-2.5 | 23 / 73 | 31.5% | 2.05 |

The [window table](../../analyses/selection_signatures/family_discovery/reference_candidates/chromosome_bins_100kb.tsv)
also includes one-sided hypergeometric overrepresentation P-values and
Benjamini-Hochberg adjustments across the 29 fixed windows. These four bins
have adjusted values <0.05 **under an exchangeable-locus null only**. Linked
loci, recombination tracts, population ancestry, and reference-dependent
mappability violate that simple null. These values are exploratory
concentration flags, **not evidence of independent selection hotspots**.
The combined 1.9-2.1 Mb span is a descriptive summary after inspecting the
fixed bins, not a separately prespecified test. Window size/origin and circular
boundary sensitivity have not been assessed. A priority follow-up is to ask
whether neighboring candidates share the same family assignments across
genomes, indicating a common haplotype block rather than independent signals.

[reference_candidates_prepare.py](../scripts/selection_signatures/reference_candidates_prepare.py)
prepares inputs, [reference_candidates_report.py](../scripts/selection_signatures/reference_candidates_report.py)
assigns positions and calculates windows, and
[plot_reference_candidates.R](../scripts/selection_signatures/plot_reference_candidates.R)
draws the tracks. Mapping job `9399748` and final report/plot job `9400939`
completed successfully; the report wrapper runs reciprocal-hit, BH-adjustment,
and eggNOG-table parser regression tests. An earlier ENA-based run was
superseded by the explicitly staged NCBI assembly; no discovery groups or
ranking criteria were changed.

## Preliminary functions of the top-ranked loci

The rank-20 boundary falls within a tie: **21 loci have competition rank
<=20**. We retain all 21 rather than arbitrarily discarding one tied locus.
For each locus, the modal canonical protein is selected independently from
each of the two largest 1% families, giving **42 representative proteins**.
These are annotated against the local eggNOG database with eggNOG-mapper,
DIAMOND sensitive searches, automatic taxonomic scope, and one-to-one
ortholog transfers. No study sequences are submitted to external annotation
services. Reference products and eggNOG names/descriptions remain separate
evidence columns; names are not invented when the sources lack them.

The [per-family annotation table](../../analyses/selection_signatures/family_discovery/reference_candidates/top_families_annotations.tsv)
preserves seed orthologs, scores, E-values, taxonomic annotation levels,
preferred names, descriptions, enzyme/KEGG assignments, and Pfam annotations.
The [locus summary](../../analyses/selection_signatures/family_discovery/reference_candidates/top_loci_annotations.tsv)
joins these to the reference mappings and flags disagreements between family
representatives. A best annotation is a functional hypothesis, not proof of
substrate specificity, regulation, or a phenotypic difference between alleles.
Agreement between the two representatives supports an overall function but
does not establish the effect of their differing residues.

All **42/42 proteins received annotations**, and the two families agree in
preferred name and description at every locus. This agreement does not rule
out shared annotation errors. **20/21 top loci map to the reference**;
`clust_3842` is strongly annotated as `ligA` but has no qualifying reference
protein hit. Reference annotation gaps, pseudogenes, or sequence differences
remain possible explanations; absence has not been demonstrated.

The following is a **human-reviewed preliminary interpretation**, not an
automatic acceptance of every transferred annotation. Gene symbols ending
in "-like" are transferred hypotheses; "unnamed" means that the evidence
supports a protein family but not a dependable gene symbol. Functional
confidence is distinct from confidence in any allelic phenotype.
The [downloadable functional review](../../analyses/selection_signatures/family_discovery/reference_candidates/top_loci_functional_review.tsv)
includes confidence, a phenotype hypothesis, and a caveat for every locus.

| Rank | Group | Preliminary name / function | Phenotype direction or required clarification |
|---:|---|---|---|
| 1 | `clust_1357` | `snf`-like, SNF2-family DNA-remodeling ATPase | DNA-stress recovery; precise remodeling role unresolved |
| 2 | `clust_6580` | `ecsB`-like, ABC transporter membrane component | Envelope homeostasis / transport-associated traits; substrate unknown, not established multidrug efflux |
| 3 | `clust_312` | MutS-family ATPase | DNA repair or mutation-rate traits; resolve MutS paralog before assuming canonical mismatch repair |
| 4 | `clust_2771` | **`pbp1B`**, peptidoglycan synthase | Existing Pbp1B control and cell-wall phenotype |
| 5 | `clust_5747` | **Unresolved:** GT2 versus MetW/methyltransferase labels | Conflicting annotations; resolve function before selecting a specific phenotype |
| 6 | `clust_255` | `yqfF`-like, membrane/HD-domain signaling candidate | Environmental-response traits; signaling substrate unknown |
| 7 | `clust_1093` | **`ltaS1`-like**, putative lipoteichoic acid synthase | Teichoic-acid composition, envelope morphology, autolysis |
| 7 | `clust_19905` | `pepF`-like, M3 oligopeptidase | Peptide utilization / turnover; reference calls it PepB |
| 9 | `clust_4462` | **`fbp`**, fructose-1,6-bisphosphatase | Carbon-source-dependent growth / metabolism |
| 10 | `clust_203` | Unnamed branched-chain amino-acid transporter | Nutrient-limitation growth and amino-acid uptake |
| 11 | `clust_67` | Unnamed CLC-family channel/transporter | pH- and chloride-dependent physiology |
| 12 | `clust_4968` | Unnamed GT2 glycosyltransferase | Surface carbohydrate composition, aggregation / biofilm traits |
| 12 | `clust_5464` | Unnamed two-component response regulator | Determine kinase/stimulus/regulon before choosing a targeted phenotype |
| 12 | `clust_5799` | `ybbF`-like, beta-glucoside-family PTS | Carbon utilization across candidate beta-glucoside substrates |
| 12 | `clust_9617` | DUF4809 | Unknown function; no targeted phenotype yet |
| 16 | `clust_13198` | **`ntpI`**, V-type ATPase membrane subunit I | pH/ion homeostasis and energetic traits; specific ion unresolved |
| 16 | `clust_20085` | `yabB`-like label, **conflicting methyltransferase/nuclease evidence** | Resolve domains/orthology before proposing a substrate-specific phenotype |
| 18 | `clust_1608` | Unnamed cytochrome P450 | Substrate-dependent oxidative metabolism; substrate unresolved |
| 18 | `clust_3842` | **`ligA`**, NAD-dependent DNA ligase | DNA repair / replication-stress traits; no reference placement |
| 18 | `clust_4318` | DUF218 | Unknown function; no targeted phenotype yet |
| 18 | `clust_6040` | **`recO`**, recombination/repair mediator | DNA-stress recovery or recombination traits |

Important annotation checks:

- `clust_1093`: reference "alkaline phosphatase" and eggNOG "Sulfatase"
  are broad/older labels. The transferred `ltaS1` name, EC 2.7.8.20, and
  [K19005](https://www.kegg.jp/entry/K19005) support the **lipoteichoic acid
  synthase hypothesis**, rather than a phosphate-scavenging interpretation.
- `clust_5747`: reference GT2 and
  [K20444](https://www.kegg.jp/entry/K20444) point toward a sugar-associated
  function, whereas the eggNOG description says MetW and its Pfam field
  says Methyltransf_23. Neither methionine biosynthesis nor a specific surface
  glycan should be asserted. The KEGG O-antigen wording is not evidence that
  this Gram-positive organism produces canonical Gram-negative O-antigen.
- `clust_20085`: the methyltransferase description and
  [K15460](https://www.kegg.jp/entry/K15460) coexist with GIY-YIG and
  [K07461](https://www.kegg.jp/entry/K07461), a putative endonuclease.
  A specific RNA/DNA substrate assignment is premature.
- `clust_6580`: `ecsB` and its domain support an ABC membrane component, but
  [K01992](https://www.kegg.jp/entry/K01992) is a broad permease category.
  The reference "multidrug" label alone does not establish drug transport.

**Most immediately tractable follow-ups beyond Pbp1B** are the `ltaS1`-like
candidate (a defined envelope pathway), `fbp` and the PTS/BCAA transport
candidates (nutrient-dependent phenotypes), and the CLC/`ntpI` candidates
(pH/ion-homeostasis phenotypes). The GT2 candidate `clust_4968` is attractive
for surface traits but needs substrate/pathway context. These are assay
hypotheses, not evidence that the amino-acid families differ functionally.
DNA-maintenance loci are interesting secondary leads, but a MutS-family label
alone does not justify a "mutator" claim. Unknown-domain proteins should
remain in the discovery list without forced biological stories.

The concentration of multiple candidates near Pbp1B makes shared genomic
background particularly important: comparisons across naturally occurring
family carriers cannot attribute an effect to one neighboring locus.
Functional validation must distinguish the focal allele from linked
variation and control for lineage/background.

Annotation job `9399755` and collection/provenance job `9400984` completed
successfully using eggNOG-mapper **2.1.13**, eggNOG DB **5.0.2**, and DIAMOND
**2.2.2** in the existing dedicated environment. The mapping search used the
separate discovery environment, whose DIAMOND version is retained alongside
the mapping results. Database paths, sizes, timestamps, software version,
seed orthologs, and representative-sequence checksums are retained.
[top_family_annotations.py](../scripts/selection_signatures/top_family_annotations.py)
creates the machine-readable joins; the functional review is explicitly
human-curated. Final aligned-panel rendering is independent of the annotation
jobs (`9419052`) and does not change any positions or window statistics.

## Regional co-segregation of 1% protein families

This follow-up is restricted to the two requested reference intervals,
**1,900,001-2,100,000 bp** and **2,400,001-2,500,000 bp**, using the same CDS
midpoint rule and reciprocal reference placements as the chromosome plot.
**Every assignment is from 1% complete linkage. No 2% sensitivity analysis
is used here.** No new alignments, clusters, discovery filters, or rankings
are introduced.

| Region | Passing candidates | All mapped clusterable regional loci | Candidate pairs | All regional pairs |
|---|---:|---:|---:|---:|
| 1.9-2.1 Mb | 52 | 106 | 1,326 | 5,565 |
| 2.4-2.5 Mb | 23 | 73 | 253 | 2,628 |

### Measurements and sampling controls

- **All-family adjusted Rand index (ARI):** compares locus-specific genome
  partitions on jointly callable genomes, ignoring arbitrary family numbers.
  Every family is retained, including minor families. Pairs where either
  partition is invariant are undefined, not reported as perfect agreement.
- **Binary r-squared:** squared Pearson correlation of the top-two-family
  indicators, equivalent to biallelic linkage disequilibrium r-squared.
  Only genomes in family 1 or 2 at **both** loci are included. The four
  combination counts, retained sample size, and fractions of jointly callable
  genomes and of the full 638-genome cohort are reported. This metric is
  invariant to reversing either pair of family labels. Zero marginal variation
  makes it undefined, not zero. Thus high binary association does not establish
  agreement of all families.
- **ST-balanced sensitivity:** 100 deterministic draws sample one genome per
  known ST from the complete cohort (146 known STs). The **same draws are used
  for every locus and both regions**. Pairwise missing and non-top-two calls
  are removed after sampling, not replaced by another genome. ARI, binary
  r-squared, and retained sample sizes are recomputed without reclustering.
  Tables give valid draw counts, medians, and 2.5-97.5% draw quantiles; these
  are sampling-sensitivity ranges, not confidence intervals.
- **Within-ST binary association:** retain known-ST genomes with top-two
  calls at both loci. Only STs polymorphic at **both** loci inform this
  statistic. Center both binary indicators within each such ST, then calculate
  their pooled correlation and its square. The signed correlation is retained
  in the table, although its sign depends on local family numbering.
  Report the number of informative STs and genomes. If no ST is informative,
  the statistic and P-value are missing: lineage-fixed assignments do not
  demonstrate independence.
- **Within-ST permutation check:** 999 independent fixed-margin
  hypergeometric draws per informative ST reproduce shuffling one binary
  locus within ST. Compare the absolute pooled within-ST covariance with its
  null, using the `(exceedances + 1)/(999 + 1)` correction. The minimum
  attainable P-value is 0.001. BH adjustments are provided separately for the
  3,203 informative pairs across all regional loci and the 1,185 informative
  candidate-candidate pairs. These exploratory tests assume exchangeability
  within ST, which remaining relatedness can violate; they are not phylogenetic
  tests or selection tests.

All 638 genomes are represented in each regional family matrix. Missing calls
are empty cells, never an additional family. The
[all-pair table](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/all_pairs.tsv),
[candidate-pair table](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_pairs.tsv),
and [Pbp1B comparisons](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/pbp1b_pairs.tsv)
retain the numerical results and denominators. Each regional output directory
also contains `families.tsv`, `loci.tsv`, `st_draws.tsv`,
`family_combinations.tsv` (all observed families), and `within_st_tables.tsv`
(per-ST binary combination counts).

### Main finding: the two regions have different structures

| Candidate-pair summary | 1.9-2.1 Mb | 2.4-2.5 Mb |
|---|---:|---:|
| Median all-family ARI | 0.136 | 0.837 |
| Median ST-balanced all-family ARI | 0.089 | 0.611 |
| Median binary r-squared | 0.079 | 1.000 |
| Median ST-balanced binary r-squared | 0.080 | 1.000 |
| Pairs with raw binary r-squared >=0.8 | 101 / 1,319 defined | 210 / 218 defined |
| Pairs with median ST-balanced binary r-squared >=0.8 | 78 / 1,319 defined | 210 / 218 defined |

ARI is defined for all 1,326 and 253 candidate pairs, respectively. Binary
metrics can be undefined even when both loci individually have two common
families, because restricting to their joint top-two calls can remove a
family entirely. The 0.8 value above is a descriptive summary threshold,
**not a haplotype-block calling rule**.

**The 2.4-2.5 Mb signal is highly redundant across loci.** Twenty-one of
the 23 candidates form a set in which all 210 pairwise binary r-squared
values are **0.981-1.000**. Their ST-balanced medians remain **0.824-1.000**.
Binary comparisons retain 528-637 genomes per pair (83.4-100% of their
jointly callable genomes), so this is not solely an association in a tiny
selected subset. Across this set, all-family ARI ranges from 0.575 to 1.000:
the major contrast is shared much more consistently than the finer family
subdivisions. The two exceptions, `clust_4551` and `clust_20425`, have different
family structures; undefined binary comparisons involving them must not be
misread as evidence of independence.

For example, the **rank-1 SNF2-like locus (`clust_1357`) and rank-2 EcsB-like
locus (`clust_6580`)** have:

- all-family ARI **0.992** across 633 jointly callable genomes;
- binary r-squared **1.000** across 626 genomes: **547 in combination 1/1,
  79 in 2/2, and zero in either off-diagonal combination**;
- median ST-balanced binary r-squared **1.000**;
- six STs polymorphic at both loci, containing 249 eligible genomes, with
  within-ST r-squared **1.000**.

The other top-20 loci in this interval (PepF-like, the unresolved
methyltransferase/nuclease candidate, and P450) belong to the same strongly
co-segregating set. In total, all 210 pairs in the 21-locus set have
within-ST r-squared approximately 1 among their 5-6 informative STs.
This argues against explaining the pattern solely by oversampling individual
STs, but **does not distinguish a local inherited/recombined block from a
broader ancestry signal unresolved by MLST**. No outside-region/genome-wide
linkage comparison or phylogeny is included in this restricted analysis.

![Coordinate-ordered candidate associations in the 2.4-2.5 Mb region: all-family ARI, top-two-family r-squared, and their ST-balanced medians.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/2400_2500kb/candidates_association_heatmaps.png)

![Genome-level candidate profiles in the 2.4-2.5 Mb region.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/2400_2500kb/candidates_genome_profiles.png)

**The 1.9-2.1 Mb region is not one uniformly co-segregating block.**
It has multiple contrasting profiles and mostly much weaker pairwise
associations. Pbp1B nevertheless has tightly associated immediate neighbors:
`clust_15302`, `clust_10424`, and noncandidate `clust_4497`, at approximately
1.966-1.969 Mb, each have raw and median ST-balanced binary r-squared
**1.000**, on 480, 481, and 496 joint top-two calls, respectively.
Their all-family ARIs are lower (0.609, 0.696, and 0.621), reflecting
additional subdivisions outside that binary contrast.

![Coordinate-ordered candidate associations in the Pbp1B region.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/1900_2100kb/candidates_association_heatmaps.png)

![Genome-level candidate profiles in the Pbp1B region.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/1900_2100kb/candidates_genome_profiles.png)

In the profile plots, rows are clustered by categorical mismatch fraction
across **all** jointly called regional loci (average linkage), with an ST
color strip. Columns follow reference-coordinate order, not equal physical
spacing. Blue/orange show the two largest families; their orientation is
flipped per locus solely for display to maximize agreement with Pbp1B
(first region) or the rank-1 SNF2-like locus (second region). Grey pools
other families for display only, and white means uncalled. These colors
do not assign homologous allele identities across different genes.
Original family IDs and display flips are exported separately.

### The nutrient-related candidates versus Pbp1B

| Comparison | All-family ARI | Joint top-two / jointly callable genomes | Binary r-squared | ST-balanced median r-squared | Informative within-ST genomes (STs) | Within-ST r-squared |
|---|---:|---:|---:|---:|---:|---:|
| BCAA transporter `clust_203` vs Pbp1B | 0.213 | 457 / 632 | 0.453 | 0.375 | 169 (5) | 0.741 |
| `fbp` (`clust_4462`) vs Pbp1B | 0.060 | 512 / 628 | 0.012 | 0.080 | 196 (4) | 0.043 |

The ST-balanced binary ranges are **0.322-0.419** for the BCAA transporter
and **0.051-0.127** for `fbp`. The binary analysis retains 71.6% and 80.3%
of the full cohort, respectively. Other families remain important, especially
the third Pbp1B family, which is deliberately not merged in this 1%-only
analysis.

The BCAA transporter has **appreciable but incomplete association** with
Pbp1B. Among joint top-two calls, the combinations are:

| Pbp1B family | BCAA family 1 | BCAA family 2 |
|---|---:|---:|
| 1 | 268 | 73 |
| 2 | 3 | 113 |

The association remains strong within informative STs (permutation P=0.001;
all-regional informative-pair BH q=0.0018). Thus the nutrient phenotype
candidate should not be treated as independent of Pbp1B merely because
its full-sample association is imperfect. Conversely, the alternative
combinations demonstrate that the two contrasts are not inseparable.

For `fbp`, both families are common within Pbp1B family 1:

| Pbp1B family | fbp family 1 | fbp family 2 |
|---|---:|---:|
| 1 | 211 | 194 |
| 2 | 70 | 37 |

This is **weak co-segregation**, not the same major-family signal as Pbp1B.
The within-ST permutation P=0.027 and q=0.043 accompany a small conditional
effect (r-squared 0.043); statistical significance must not be confused with
a shared near-perfect haplotype. This makes `fbp` a better lead for a
potentially distinct nutrient-related contrast, **not proof of an independent
causal or selected effect**. The conditional statistics use different,
restricted genome sets and are not directly interchangeable with the
full-cohort effect sizes.

![Pbp1B-centered associations with all mapped clusterable regional loci; nutrient candidates are labeled.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/pbp1b_associations.png)

![Joint top-two-family contingency tables for Pbp1B and the two nutrient-related candidates.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/pbp1b_nutrient_contingencies.png)

### Background loci, outputs, and limitations

The all-locus comparisons include the intervening noncandidate genes:

- [1.9-2.1 Mb background association maps](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/1900_2100kb/background_association_heatmaps.png)
  and [genome profiles](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/1900_2100kb/background_genome_profiles.png).
- [2.4-2.5 Mb background association maps](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/2400_2500kb/background_association_heatmaps.png)
  and [genome profiles](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/2400_2500kb/background_genome_profiles.png).

There are 152 and 1,158 all-locus pairs with raw binary r-squared >=0.8
in the two regions, respectively, including 51 and 948 pairs involving
at least one noncandidate. Thus the shared pattern is not restricted to
genes selected by the candidate screen. Invariant and undefined comparisons
are grey in association plots, rather than zero; negative ARIs are preserved
in tables but shown at the lower end of the plot color scale.

The [combination-support table](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/combination_support.tsv)
reports alternative top-two combinations under the best coupling orientation,
plus ST counts with three or four observed combinations. The
[regional metric summary](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/regional_metric_summary.tsv)
and [candidate partner support](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_partner_support.tsv)
provide descriptive summaries. Joint top-two multilocus profiles are also
exported where complete cases exist; these progressively restrictive complete
cases are not used to define blocks or to calculate pairwise association.

These are **protein-family co-segregation results**, not nucleotide
haplotypes, local ancestry inference, or direct recombination breakpoints.
Reference order may not be conserved in every genome, the reference has an
NCBI annotation-quality warning, and unmapped loci are absent from this
regional view. Recombination-block boundaries and causal targets remain
unresolved. We should not count the 21 strongly associated 2.4-2.5 Mb loci
as 21 independent discoveries; equally, the entire Pbp1B interval should not
be collapsed into one signal.

[regional_linkage.py](../scripts/selection_signatures/regional_linkage.py)
implements the analysis; [plot_regional_linkage.R](../scripts/selection_signatures/plot_regional_linkage.R)
creates the figures. SLURM array `9424492` completed both regions, and
collector `9424571` completed the tables and initial plots.
[regional_linkage_verify.py](../scripts/selection_signatures/regional_linkage_verify.py)
independently recomputed all **8,193 raw ARI/r-squared comparisons** from
the exported matrices, plus **300 ST-draw comparisons** for the two nutrient
pairs and rank-1/rank-2 pair, and confirmed identical sampling draws between
regions (job `9424896`). Seven synthetic tests cover label invariance,
missing/third-family exclusions, invariant partitions, within-ST
uninformativeness, linkage versus decoupling, unknown STs, and an exact
small-sample permutation null. Provenance includes assignment-file,
mapping, cohort, and script checksums. No new software environment was needed.
Final plot rendering (`9425606`) also completed successfully; figures were
retrieved locally and inspected.

<details>
<summary>Superseded analysis: mandatory all-locus subsegments in 1.9-2.1 Mb</summary>

**Archived, not the current module definition.** Requiring intervening
background loci to join a segment fragmented the candidate associations.
The candidate-first analysis below supersedes these group definitions and
their boundary interpretations. The original outputs remain available for
provenance and comparison; the underlying regional pairwise results remain valid.

## Archived putative subsegments within the 1.9-2.1 Mb region

The regional association matrices suggest multiple smaller groups rather
than a single block. This analysis uses **all 106 mapped clusterable loci**
in this interval, including noncandidate background loci. Protein-family
assignments remain fixed at **1% complete linkage** throughout.

### Subclustering method

Two association views are analyzed **separately**:

1. **Primary: all-family ARI**, clustered using dissimilarity `1 - ARI`.
2. **Complementary: top-two-family r-squared**, using `1 - r-squared`.

For each view, complete linkage is cut at minimum pairwise association
**0.6, 0.7, 0.8, and 0.9**. These association thresholds are not new
amino-acid clustering thresholds. Complete linkage prevents chaining: every
pair within a proposed group must have a defined association at least as
large as the cutoff. Negative ARIs remain negative, not clipped in clustering.

We compare:

- **Unconstrained hierarchical clustering**, allowing nonneighboring loci
  to join if all cross-pair associations support the merge.
- **Coordinate-constrained complete linkage**, allowing only adjacent
  segments in reference order to merge. At each step, the merge with the
  highest minimum cross-pair association is selected; exact ties resolve
  leftmost. Clustering uses reference-locus order, not an assumed conserved
  physical order in every genome, and imposes no maximum span in bp.

Undefined associations prohibit a *supported* merge. For unconstrained
clustering they receive an algorithmic dissimilarity barrier above every
tested cut, not an estimated biological distance. For constrained clustering
they act as unresolved separators. **An invariant intervening gene or an
undefined top-two comparison cannot establish a recombination boundary.**
Consequently, singleton counts are not counts of independent biological
signals, and a conservative segment may stop before the full ancestry tract
ends. Greedy complete-linkage partitions are descriptive, not an optimal
statistical segmentation or a unique block reconstruction.

All pairwise scores are recomputed in the existing **100 common
one-genome-per-known-ST draws**, and both clustering approaches are repeated
at every cutoff. Outputs distinguish:

- the fraction of draws where a pair still exceeds the score cutoff;
- the fraction where it actually belongs to the same inferred group;
- the fraction where all original group members remain together;
- the fraction reproducing the **exact original membership**, without extra
  members;
- the fraction where all original within-group pairs still meet the cutoff.

The distinction matters because a pair can remain highly associated but
join different groups when other associations change. None of these internal
robustness measures constitutes independent validation or phylogenetic control.

### How many smaller groups are supported?

| Minimum association | ARI unconstrained multi-locus groups | ARI contiguous multi-locus groups | r-squared unconstrained multi-locus groups | r-squared contiguous multi-locus groups |
|---:|---:|---:|---:|---:|
| 0.6 | 18 | 14 | 17 | 16 |
| 0.7 | 16 | 12 | 18 | 17 |
| 0.8 | 12 | 9 | 18 | 17 |
| 0.9 | 9 | 5 | 20 | 17 |

Counts of *multi-locus* groups need not change monotonically: a larger group
can split into several smaller multi-locus groups as the cutoff tightens.
The [partition summary](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/partition_summary.tsv)
also reports singleton counts. At 0.8, unconstrained ARI has five noncontiguous
groups, and unconstrained r-squared has ten: physical continuity cannot be
assumed from association alone.

**A major result is sensitivity of all-family grouping to ST rebalancing.**
At the illustrative 0.8 cut, the nine contiguous ARI groups contain 26 loci,
but only **one of nine** reproduces its exact membership in all 100 draws.
The other eight do not reproduce their exact membership in any draw.
The stable pair is `clust_7512`/`clust_11182`, at **2,027,645-2,029,840 bp**,
with raw ARI 0.958. Thus the raw ARI partition must not be presented as a
sampling-robust set of nine blocks.

By comparison, the 17 contiguous binary groups contain 46 loci; **12/17**
reproduce exact membership in every draw, and 13/17 have at least 95%
co-clustering support for each internal pair. This supports a distinction between
shared major contrasts and sampling-sensitive finer family subdivisions.

![Primary ARI subpartitions across all four association thresholds, with unconstrained and coordinate-constrained clustering.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/ari/threshold_partitions.png)

![ARI co-clustering frequencies across 100 ST-balanced draws at minimum association 0.8.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/ari/st_coclustering_08.png)

![Coordinate-constrained binary co-segregating segments across the threshold grid; grey indicates singletons, not proven independent loci.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/r2/physical_segments.png)

![Binary co-clustering frequencies across the same 100 ST-balanced draws at minimum association 0.8.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/r2/st_coclustering_08.png)

### Three focal segments

The following contiguous groups use the **binary 0.8 partition as a
complementary major-contrast summary**, not as a replacement for the primary
ARI results. Spans are the first-to-last member CDS coordinates, **not
validated recombination-tract boundaries**.

| Putative group | Member CDS span (bp) | Loci | Minimum within-group r-squared | Within-group ARI range | Exact binary membership across ST draws |
|---|---:|---:|---:|---:|---:|
| BCAA transporter | 1,936,949-1,938,928 | 2 | 1.000 | 0.630 | 100/100 |
| Pbp1B | 1,961,793-1,968,958 | 4 | 1.000 | 0.410-0.696 | 100/100 |
| V-type ATPase / fbp | 2,040,928-2,047,596 | 4 | 1.000 | 0.839-0.910 | 100/100 |

**BCAA group:** `clust_203` plus `clust_16552` (reference annotation:
aspartyl-tRNA amidotransferase). The binary group is unchanged at all four
cutoffs. Their full-family ARI is only 0.630, so they join in the ARI analysis
at 0.6 but not at 0.7-0.9. Of 635 genomes callable at both, 492 are in both
top-two partitions; their combinations are **261 in 1/1 and 231 in 2/2**.
The other 143 callable genomes involve additional families. The binary
association is also perfect within ten informative STs.

**Pbp1B group:** `clust_2771`, `clust_15302` (dipeptidase),
`clust_10424` (general stress protein), and noncandidate `clust_4497`
(UTP--glucose-1-phosphate uridylyltransferase). It is unchanged across the
entire binary cutoff grid. At ARI >=0.8, Pbp1B itself remains a singleton:
the four loci share the major contrast but not their complete family
subdivisions. Across the four genes, 635 genomes have calls, but only
**360/638 (56.4%)** have top-two calls at every gene. These comprise
**280 profiles 1/1/1/1 and 80 profiles 2/2/2/2**. The all-family matrix has
19 profiles, illustrating why perfect binary association is not a two-state
description of every genome. Individual pairwise binary denominators are
385-496; within-ST binary association is perfect in the 2-7 informative STs
available for each pair.

**V-type ATPase / fbp group:** `clust_3296` (reference "ATPase V"),
`clust_13198` (`ntpI`), `clust_10434` (V-type ATP synthase subunit G),
and `clust_4462` (`fbp`). Both unconstrained and constrained ARI find exactly
these four genes at 0.7 and 0.8 in the full collection. However, **that
four-locus ARI group does not survive in any ST-balanced draw** at either
cutoff. Its pairwise ST-balanced median ARIs range from 0.584 to 0.744,
whereas the binary group is recovered exactly in all draws at 0.7-0.9.
At 0.6, the raw group also includes upstream `clust_14079`, so its left
extent is threshold-sensitive.

There are 629 genomes callable across these four genes, with **30 all-family
profiles**. Restricting to top-two calls leaves **526/638 genomes (82.4%)**:
279 have profile **1/2/1/1**, and 247 have **2/1/2/2**, in the member order
above. The reversed `ntpI` numbering is arbitrary, not antagonistic biology.
All six within-group pairs have binary r-squared 1, also within seven
informative STs. Individual binary comparisons retain 530-576 genomes.

**Interpretation:** fbp is largely decoupled from Pbp1B, but it is **not an
isolated nutrient-related signal**: its major-family contrast is inseparable
from the contrast at nearby V-type ATPase genes in the joint top-two data.
This motivates a regional hypothesis involving metabolism/ion homeostasis,
without identifying fbp, ntpI, or another linked locus as the causal target.

![Focal binary segments at association cutoff 0.8, retaining all 638 genomes and unmerged original 1% family numbering.](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/focal_segment_profiles_r208.png)

Rows in each panel are independently sorted by that segment's full categorical
profile; they are not aligned between panels and are not phylogenetic order.
Grey pools families >2 for display only; white means missing. These displays
do not discard the additional families used in ARI.

### Between-segment comparisons and boundary uncertainty

The full cross-group comparisons confirm that these groups are not merely
arbitrary splits of a uniformly associated interval:

| Binary 0.8 segment comparison | Cross-pair raw r-squared range | Median cross-pair r-squared |
|---|---:|---:|
| BCAA versus Pbp1B | 0.407-0.741 | 0.578 |
| BCAA versus ATPase/fbp | 0.00002-0.042 | 0.013 |
| Pbp1B versus ATPase/fbp | 0.00013-0.020 | 0.009 |

The BCAA and Pbp1B segments therefore remain **partially associated with
one another**, despite forming separate local groups. Local group membership
does not imply independence from other segments.

Candidate boundary intervals are retained as the coordinates/midpoints of
the adjacent analyzed reference CDSs in each partition:

- **BCAA:** immediate flanking loci have low raw binary association with
  the adjacent segment member (r-squared 0.020 upstream and 0.002 downstream).
  The downstream comparison is defined in only 50/100 ST draws, so its
  apparent stability includes uninformative draws and should be qualified.
- **Pbp1B:** the upstream `clust_2370` comparison is **undefined** for binary
  association, so stopping at Pbp1B is unresolved rather than evidence for a
  left boundary. Downstream, `clust_4497` versus `clust_278` has r-squared
  0.116, supporting a change in the observed major contrast near those loci.
- **ATPase/fbp:** upstream `clust_14079` versus `clust_3296` has raw
  r-squared **0.796**, close to the 0.8 cut; the group expands at 0.6.
  The downstream `clust_156` binary comparison is **undefined**, so this
  edge cannot be called a recombination boundary. Low all-family ARI with
  that downstream locus (<=0.0044 across the group) is complementary evidence
  of partition discordance, not a way to make the binary result defined.

At the binary 0.8 cut, **31 of 76 apparent adjacent group changes involve an
undefined adjacent comparison**. Two further changes result from a weaker
nonadjacent cross-pair despite strong nearest-neighbor association. This is
why neither a sequence of high adjacent r-squared values nor the plotted
segment endpoints should be read as rigorous ancestry blocks. Even a
well-supported partition change can occur within a CDS; the intergenic gap
reported in the table is not a breakpoint confidence interval.

Unconstrained binary clustering joins the ATPase/fbp genes with two loci
around **2.061-2.068 Mb**, skipping intervening loci. That noncontiguous
six-locus group does not reproduce its exact membership in ST-balanced draws,
whereas the four-locus coordinate-constrained group does. This supports using
the local group as the clearer descriptive unit, not asserting a single
continuous ancestry tract across the larger span.

### Reproducible outputs and validation

- [Focal groups across all configurations](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/focal_clusters.tsv).
- [Primary ARI group statistics](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/ari/clusters.tsv)
  and [binary group statistics](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/r2/clusters.tsv):
  membership, spans, within-group associations, denominator ranges,
  within-ST association summaries, and sampling stability.
- [ARI boundary evidence](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/ari/boundaries.tsv)
  and [binary boundary evidence](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/r2/boundaries.tsv).
- [Binary between-group comparisons](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/r2/between_clusters.tsv).
- [Binary multilocus profile summaries](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/r2/profile_summary.tsv)
  and [complete profile counts](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/subclusters_1900_2100kb/r2/profiles.tsv).
- Both metric directories also retain `memberships.tsv`, `coclustering.tsv`,
  `draw_summary.tsv`, and input/script provenance. The clustering is
  descriptive on the same data used to choose groups, not independent
  confirmation of linkage, selection, or mechanism.

[regional_subclusters.py](../scripts/selection_signatures/regional_subclusters.py)
implements the analysis; [plot_regional_subclusters.R](../scripts/selection_signatures/plot_regional_subclusters.R)
renders the figures. Final array `9439094` ran ARI and binary analyses;
report/validation job `9439559` completed successfully. Final annotated
figure rendering `9442650` also completed successfully. A preliminary run
was superseded to distinguish pair-threshold support from actual
co-clustering support; a focal-plot variable-shadowing error was corrected
before the final successful run.

Five synthetic tests verify threshold equality, negative ARI handling,
nonlocal versus contiguous grouping, missing-pair barriers, resistance to
chaining, complete-linkage cohesion, and nested cuts.
[regional_subclusters_verify.py](../scripts/selection_signatures/regional_subclusters_verify.py)
checks every exported raw group against the independently verified regional
pair table, every multilocus profile against the genome matrix, and every
boundary against reference order: **1,206 group summaries, 470 profile
summaries, and 1,310 boundary rows** passed. Recomputed ST-balanced pairwise
medians also match the earlier regional analysis. No new software or
phylogeny was introduced.

</details>

## Revised analysis: candidate-first modules and intervening-locus probes

This replaces mandatory all-locus segmentation as the primary regional
analysis. The question is now whether **candidate loci associate with one
another**, followed separately by whether **the intervening background loci
carry the same protein-family contrast**. Both the **1.9-2.1 Mb** and
**2.4-2.5 Mb** intervals are included. Protein-family assignments remain
unchanged at **1% complete linkage**; no 2% sensitivity analysis was performed.

### Method and interpretation

1. Discover modules using **only the 52 and 23 passing candidates** in the
   respective intervals. Background loci cannot enter discovery or prevent a
   merge. Nonadjacent candidates can join.
2. Analyze all-family **ARI** and top-two-family **r-squared separately**.
   Use average linkage for broader modules and complete linkage for tighter
   cores, at association cuts **0.6, 0.7, 0.8, and 0.9**. A cut is not a
   significance threshold or a new amino-acid clustering threshold.
   Average linkage admits weaker individual pairs; report their full range,
   not just the median. An undefined cross-pair prevents a merge, rather than
   being filled with zero or omitted from its mean.
3. Repeat discovery in the same **100 one-genome-per-known-ST draws** used
   previously. Report exact membership, whether all raw module members remain
   together, and pairwise co-clustering frequency. These are descriptive
   sampling-stability checks, not phylogenetic control.
4. For each module, examine **every mapped clusterable nonmember between its
   first and last members**. Separate noncandidate background probes from
   candidates assigned elsewhere. Report ARI/r-squared against every member,
   raw and ST-rebalanced summaries, defined comparisons, and genome
   denominators. Also summarize probe associations separately against each
   complete-linkage core inside an average-linkage module.
5. Report protein-family frequencies and a further descriptive information
   check: binary comparisons with at least ten genomes and 5% frequency in
   each minor margin. A mathematically defined association based on a single
   alternate protein is not strong evidence about local ancestry. This
   information check does not alter candidate selection or module discovery.

The following summaries highlight **r-squared modules**, which directly
address the visual structure motivating this revision. ARI remains a
separate check on whether association extends to the entire family
partition. No single cut is claimed to estimate biological tract boundaries.

### 1.9-2.1 Mb: broader candidate modules, weak background concordance

| Focal module | Average-linkage cut | Candidates | Reference span | Raw pair r-squared, minimum / median | Median of pairwise ST-median r-squared |
|---|---:|---:|---|---|---:|
| Upstream/Pbp1B | 0.7 | 7 | 1,926,938-1,967,895 | 0.564 / 0.854 | 0.678 |
| BCAA transporter | 0.8 | 7 | 1,936,949-1,956,720 | 0.657 / 0.890 | 0.922 |
| ATPase/fbp | 0.7 or 0.8 | 10 | 2,040,928-2,075,172 | 0.566 / 0.946 | 0.817 |

**Upstream/Pbp1B:** the revised 0.7 module does recover the expected upstream
association, with
`clust_797;clust_6040;clust_3508;clust_255;clust_2771;clust_15302;clust_10424`.
At the same cut, complete linkage within this module separates an upstream
four-locus core from the three-locus Pbp1B core. At cuts 0.8 and 0.9,
Pbp1B stays with `clust_15302` and `clust_10424` only, all pairwise r-squared
equal to 1. The earlier four-locus all-background core also included
`clust_4497`, which is not a passing candidate and therefore cannot be a
member under this revised candidate-only definition.

Across the seven **noncandidate** probes in the broad Pbp1B span,
median r-squared against the module ranges from **0.00034 to 0.090**;
none reaches 0.7. Several are poor ancestry probes because their alternative
protein families are rare: Era has **635/636** callable genomes in family 1,
and ribosomal S21 has **633/638**. The Fur-family regulator has a more
substantial **86/637** family-2 count but still has median r-squared
**0.044**. These results show a discontinuous *protein-family association*
pattern, not a demonstrated absence of shared nucleotide ancestry.

The broad seven-member group does **not** stay together in any ST-balanced
draw at cut 0.7; its median pairwise ST co-clustering frequency is zero.
Its raw ARI median is only **0.433**, and Pbp1B is an ARI singleton at cuts
0.7-0.9. Its binary pair denominators range from **197 to 552 genomes**;
the most restricted comparison retains only **31% of joint callable
genomes**. Thus, the broader Pbp1B association is real in the selected binary
contrast but weaker, sampling-sensitive, and not an all-family block.
The three-member core is much more stable: all three remain together in
**100/100** draws at cuts 0.8 and 0.9.

For the broad seven-locus module, only **175/638 genomes** have top-two
calls at every member. Two multilocus patterns account for **98.9% of those
175**, but the all-family complete-case dataset has **118 profiles across
633 genomes**. The clean binary patterns must not be extrapolated to the
entire cohort. Four of the seven background probes have a second family
at >=5% and >=10 genomes; none has module-median r-squared >=0.7.

**ATPase/fbp:** the broader module contains
`clust_3296;clust_13198;clust_10434;clust_4462;clust_8009;clust_507;clust_768;clust_9617;clust_14883;clust_3657`.
It spans about **34 kb** and separates into six- and four-locus
complete-linkage cores at cut 0.7. All eight intervening noncandidate probes
have median r-squared below the module cut, ranging from **0.0020 to
0.217**. Seven are below 0.03; the strongest is CvpA-like `clust_19715`,
with family-2 count **105/636**, median raw r-squared **0.217** and
ST-median summary **0.086**. There is no uniformly concordant background
protein-family tract across the span. None of these background probes has
median r-squared above **0.223** against either tight core separately;
the weak module-wide result is not just an average over different cores.

The entire ten-member group does not stay together in any ST-balanced draw
at 0.7 or 0.8, despite the high raw median. Median pairwise co-clustering at
0.7 is only **0.02**; pairwise ST-median r-squared ranges from
**0.108 to 1**. The ARI 0.7 module contains nine of these ten loci, with
median ARI **0.817**, but also fragments under ST balancing.
Four of the eight background probes have a second family at >=5% and
>=10 genomes; none reaches the module cut. Across the ten candidates,
**457/638 genomes** have joint top-two calls; two patterns account for
**98.0%** of that subset, versus **63 all-family profiles in 577 genomes**.

The separate seven-member BCAA module also fails to remain together in any
ST-balanced draw at 0.8, despite its median pairwise ST-median r-squared of
**0.922**. Only **108/638 genomes** have joint top-two calls there. Its two
intervening background proteins are weakly associated; the module is not
evidence for a homogeneous BCAA-centered ancestry tract.

The earlier visually suggested endpoint **clust_2134** is not forced into
this module. It remains a singleton across all four cuts under both metrics.
Its r-squared against the ten members ranges from **0.405 to 0.664**;
its average association is below even the 0.6 cut. The revision therefore
recovers a broader ATPase/fbp module, but does not support the whole
`clust_3296`-to-`clust_2134` interval as one module at these thresholds.

### 2.4-2.5 Mb: association extends through much of the background

The same **21-candidate binary module** is recovered at **all four cuts**.
It spans **2,412,977-2,498,348**, about **85 kb**:

- All **210 candidate-pair** r-squared values are **0.981-1**, median **1**.
- Every ST-balanced draw reproduces its exact membership at every cut.
  Pairwise ST-median r-squared ranges from **0.824 to 1**.
- The raw all-family ARI range is broader, **0.575-1**, median **0.883**;
  ARI-based module membership is consequently threshold-sensitive.
- The span contains **40 noncandidate background loci**. Of these, **35**
  have at least one defined binary comparison to a member; **24** have
  median raw r-squared **at least 0.8** against the module. The same **24**
  have a median of memberwise ST-median r-squared at least 0.8.
  All 24 meet the raw cut against **every** member; **22** meet it against
  every member after taking each pair's ST median.
- Undefined background comparisons are retained as undefined, not counted
  as discordant. Other candidates within the span are reported separately.

Joint top-two calls across all 21 candidates retain **492/638 genomes**,
with two patterns accounting for **99.8%** of that subset. The all-family
complete-case dataset has **32 profiles in 609 genomes**. This reinforces
the distinction between the near-perfect major contrast and additional
minor-family variation.

This is substantially more consistent with **region-wide shared ancestry
or linked transmission** than are the discontinuous protein-family
associations in the 1.9-2.1 Mb interval. It is not evidence that all genes
are independent selected targets, nor proof of one continuous imported
tract or a recombination breakpoint.

### Biological conclusion and limitations

The revised analysis separates two useful patterns: a **broad,
sampling-stable candidate/background association in 2.4-2.5 Mb**, versus
**several heterogeneous, sampling-sensitive candidate modules in
1.9-2.1 Mb**. It corrects the earlier overfragmentation caused by making
every intervening locus a mandatory module member.

However, low protein-family association is not a recombination test:
purifying selection can preserve the same protein across different
nucleotide ancestries, rare alternate families have little discriminatory
power, and binary comparisons exclude third-family genomes. Genome-wide
population structure can also generate regional concordance. Candidate
ascertainment and probe analysis use the same cohort, so these are
exploratory descriptions, not independent validation or tests for
functional linkage, epistasis, or positive selection. Synonymous/nucleotide
haplotypes and local ancestry, with genome-wide controls, are the next
necessary evidence before attributing the patterns to recombination or
co-selection. Reference ordering has not established conserved synteny in
every genome, and unmapped/unclusterable genes are not probed.

### Current outputs, figures, and validation

All current outputs are under
[candidate_modules_1pct/](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/):

- [Module configuration summary](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/summary.tsv)
  and [focal module statistics](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/focal_modules.tsv).
  Per-region/metric `memberships.tsv` also includes singleton candidates.
- [Background concordance summary](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/background_summary.tsv),
  [core-specific probe association](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/core_probe_summary.tsv),
  and [probe frequencies and information checks](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/probe_information.tsv).
- [Multilocus profile summaries](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/profile_summary.tsv)
  and complete `profiles.tsv`. Profile counts use complete-case genomes,
  separately for all families and the top-two subset.
- Per-region/metric `modules.tsv`, `cores.tsv`, `probes.tsv`,
  `probe_pairs.tsv`, and `coclustering.tsv` preserve individual comparisons,
  denominators, core membership, and sampling stability.

Figures show raw and ST-balanced median/range of association to all module
members; triangles mark candidate-member positions, not measured scores.
Other candidates and noncandidate probes have different colors; undefined
probes appear below zero. Threshold tracks show how candidate-only
membership changes across cuts.
Labeled dotted vertical markers identify Pbp1B, fbp, and the BCAA
transporter wherever they lie within the plotted interval; these markers
indicate reference positions, not association scores.

![Pbp1B module and intervening probes, cut 0.7](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/1900_2100kb/r2/1900_2100kb_r2_average_0.7_001_probes.png)

![ATPase/fbp module and intervening probes, cut 0.7](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/1900_2100kb/r2/1900_2100kb_r2_average_0.7_015_probes.png)

![2.4-2.5 Mb module and intervening probes, cut 0.8](../../analyses/selection_signatures/family_discovery/regional_linkage_1pct/candidate_modules_1pct/2400_2500kb/r2/2400_2500kb_r2_average_0.8_001_probes.png)

[regional_candidate_modules.py](../scripts/selection_signatures/regional_candidate_modules.py)
implements discovery and ST resampling;
[regional_candidate_modules_verify.py](../scripts/selection_signatures/regional_candidate_modules_verify.py)
independently checks candidate-only membership, every intervening probe,
raw/ST summary values against the verified regional pair tables, complete
profiles, and tight-core cohesion.
[plot_regional_candidate_modules.R](../scripts/selection_signatures/plot_regional_candidate_modules.R)
renders the figures. Four synthetic tests verify average versus complete
linkage, agreement with SciPy on fully defined matrices, missing-pair
barriers, and noncontiguous candidate grouping.

Array **9663956** completed all four region/metric tasks. Collector,
verification, and plot job **9671806** passed: **185 multi-locus modules,
1,440 probe summaries, and 16,100 probe-member pairs** checked. Core-specific
summaries were added in **9683813**; final frequency-aware validation and
figure rendering completed in **9695474**. Results were retrieved locally
and figures inspected. The earlier all-locus segmentation is retained only
as a collapsed, superseded analysis above.

## Cultured-isolate protein comparison across the two patient pairs

### Question and frozen isolate labels

Ask whether proteins outside Pbp1B contain amino-acid states that separate
the fast and slow isolates in **both** patient pairs, and whether those
proteins overlap the phenotype-blind public-genome discovery candidates.
The user confirmed these cultured-isolate inputs:

| Patient | Fast isolate | Slow isolate |
|---|---|---|
| 1179 | CP18, ST18 | CP30, ST736 |
| 1044 | cp4.2, novel ST | cp10.2, ST789 |

These are **cultured-isolate assemblies**, not the metagenome-assembled
chromosomes used as representatives in earlier four-strain Pbp1B figures.
The fast/slow names are supplied phenotype labels, not inferred from a
protein sequence or an antibiotic-resistance annotation.

### Proteome-wide comparison, independent of discovery eligibility

Extract every translated CDS from the four existing Prokka GenBank files,
including annotated plasmid CDSs. Retain the source locus tags, products,
coordinates, protein lengths, and sequence checksums. These are existing
annotations; this analysis does not rerun gene calling or assume that a
missing/fragmented translation establishes biological gene absence.

Search the pooled isolate proteins with DIAMOND sensitive mode, E-value
<=1e-10, without a target-count cap. Eligible homology hits require >=80%
identity and >=80% aligned coordinate coverage of **both** proteins.
Within each other isolate, select a unique highest-bit-score hit; tied
best hits are unresolved. Retain CP18-anchored four-protein sets only when
**all six isolate pairs are reciprocal unique best hits**. This conservative
single-copy orthology proxy avoids forcing paralogs together; it is not a
full phylogenetic orthology inference. Divergent, fragmented, absent, or
ambiguous matches remain in explicit audits rather than being called
invariant or phenotype-discordant. Proteins not assigned to a quartet are
retained for all four isolates.

Align each accepted quartet with MAFFT `--auto`, then distinguish:

1. **Exact phenotype-partitioned alleles:** the two fast proteins are
   identical, the two slow proteins are identical, and fast differs from
   slow. This strict criterion is not required for Pbp1B-like patterns.
2. **Shared phenotype-partitioned substitutions:** at an alignment column
   containing four standard amino acids, both fast isolates have residue
   X, both slow isolates have residue Y, and X differs from Y. Private
   substitutions elsewhere are allowed. Export each diagnostic column and
   its CP18 residue coordinate.
3. **Shared gap columns:** the same fast/slow pattern with a residue versus
   a gap, reported separately from substitutions. Counts are aligned
   columns, **not numbers of independent indel events**.
4. **Both pairs differ without a shared pattern:** a broad contrast that
   does not itself establish matching fast/slow alleles.

All six pairwise mismatch counts, comparable lengths, and mismatch
fractions are retained. The descriptive **phenotype distance separation**
is the minimum of the four fast-versus-slow mismatch fractions minus the
maximum of the two same-phenotype mismatch fractions. A positive value
means both same-phenotype pairs are closer than every cross-phenotype pair
on their respective comparable residues. It is not a population selection
statistic or an association significance test. Gap-only variation is not
included in these mismatch fractions.
A companion `common_site_phenotype_distance_separation` uses the identical
set of four-way comparable alignment columns for all six distances, avoiding
differences in the pairwise comparison denominators.

### Cross-reference to the public discovery screen

Search **every unique canonical protein from all 1,600 discovery-eligible
orthogroups**, not just the 223 passing candidates, against the four-isolate
database using the same homology thresholds. Aggregate bit scores across
public alleles at the group level. Require a reciprocal unique best
group/isolate-protein relationship within each isolate, then require all
four quartet proteins to map to the **same** public group for a confident
quartet-level cross-reference.

Report original discovery rank, reference location, and curated top-locus
annotation where available. A missing cross-reference means unresolved or
outside the 1,600-group eligible mapping universe; it does not mean that
the gene is absent from the public pangenome. An audit includes **all 223
discovery candidates**, including those without an accepted quartet.

Existing 1% public-family IDs are reported only when an isolate protein
**exactly matches a public sequence already assigned to that family**.
Novel sequences are left unassigned; no nearest-family classification or
reclustering is silently introduced. Family IDs are compared only within
an orthogroup, never numerically between genes.

### Results: a genome-wide replicated-pattern shortlist

The four annotations contain **2,974 CP18, 3,167 CP30, 3,052 cp4.2, and
2,801 cp10.2 proteins**. The strict all-pairs reciprocal filter retains
**2,097 ortholog quartets**:

- **1,405** have exactly the same full protein sequence in all four isolates.
- **133** differ within both patient pairs.
- **64** contain at least one shared fast/slow amino-acid substitution.
  Two additional loci have only shared gap columns, giving **66** loci
  under the permissive substitution-or-gap screen.
- **26** have exact fast/fast and slow/slow full-protein identities.
- **43/66** have positive phenotype distance separation on four-way common
  amino-acid columns. This is a more coherent sequence grouping than the
  presence of one matching substitution alone, but is still descriptive.
- **216/223** public discovery candidates have accepted quartets;
  **37** contain shared phenotype substitutions, and **29** of these
  have positive common-site distance separation. Among the shared-pattern
  discovery loci, **18** have exact phenotype-partitioned whole proteins.

The counts do not represent independent biological signals or independent
replications. Several proteins share the same chromosomal neighborhood,
and phenotype is confounded with lineage in these four isolates.

### Pbp1B remains a leading candidate, but not the only clear alternative

**Pbp1B has 21 shared fast/slow substitutions, the highest count among all
2,097 accepted quartets**, not merely the genes preselected from the public
screen. Its original phenotype-blind discovery rank remains **4**.
The isolate comparison gives **23 substitutions in CP18 versus CP30** and
**22 in cp4.2 versus cp10.2** on pairwise comparable amino acids. The fast
proteins differ by one residue and the slow proteins by two. Protein
lengths are **781, 873, 781, and 781 aa**, respectively: the extra CP30
sequence is not shared by both slow isolates, and is not counted as a
replicated fast/slow indel.

The strongest alternative hypotheses are not eliminated by this result:

| Locus | Public discovery rank | Shared phenotype substitutions | Differences within patient 1179 / 1044 | Interpretation |
|---|---:|---:|---|---|
| **Pbp1B, clust_2771** | 4 | **21** | 23 / 22 | Direct peptidoglycan-synthesis hypothesis for beta-lactam-dependent effects |
| **clust_255**, HD-domain/phosphohydrolase candidate | 6 | **18** | 21 / 20 | Strong sequence pattern; physiological substrate and signaling role unresolved |
| **BCAA transporter, clust_203** | 10 | **16** | 16 / 16 | Exact fast/fast and slow/slow proteins; strong nutrient-dependent fitness alternative |
| **GT2 glycosyltransferase, clust_4968** | 12 | **14**, plus 2 gap columns | 14 / 14 | Exact phenotype-partitioned proteins; plausible envelope/carbohydrate alternative, glycan substrate unknown |
| **RNA methyltransferase**, EFMCP18_01768 | No eligible-group mapping | **14** | 15 / 16 | Strong pattern outside the eligible-group mapping universe; RNA target unresolved, not evidence of resistance methylation |
| **pgm2-like, clust_15108** | 22 | **10** | 11 / 11 | Putative phosphoglucomutase/phosphomannomutase; carbohydrate/envelope-precursor hypothesis |
| **MdlB-like**, EFMCP18_01830 | No eligible-group mapping | **7** | 9 / 8 | ABC transport candidate adjacent to MdlA-like protein; transported substrate unproven |
| **MdlA-like, clust_667** | 35 | **6** | 9 / 6 | Antibiotic transport or envelope-physiology hypothesis; annotation alone does not demonstrate drug efflux |
| **galU, clust_4497** | Not a passing discovery candidate | **2** | 2 / 2 | Exact phenotype-partitioned proteins; UDP-glucose/envelope-biosynthesis hypothesis missed by the final discovery filter |

These are functional hypotheses, not a causal ranking established by the
four-isolate comparison. In particular, "multidrug transporter" does not
establish ampicillin transport, and an RNA methyltransferase annotation
does not identify an antibiotic-resistance enzyme. Some other isolate
annotations conflict with reference annotations; use the curated
functional review where available rather than treating every transferred
product name as resolved.

Pbp1B is **not first by every reasonable sequence metric**. Its 21
diagnostic substitutions occupy **2.69%** of four-way comparable residues,
ranking fifth among the shared-pattern loci by this proportion and fourth
among the passing discovery candidates. BCAA and GT2 have cleaner exact
two-allele patterns; GT2 has **14/315 = 4.44%** diagnostic substitutions
and BCAA **16/459 = 3.49%**. Thus, Pbp1B combines a strong genomic pattern
with a particularly direct beta-lactam mechanism, rather than uniquely
outperforming every alternative.

### The two public-genome hotspots behave very differently in these isolates

All **52 candidates in 1.9-2.1 Mb** have accepted quartets; **25** contain
shared fast/slow substitutions. All **23 candidates in 2.4-2.5 Mb** also
have accepted quartets, but **none** contains a shared fast/slow
substitution; **19/23 are exactly identical across all four isolates**.
The remaining four contain private substitution differences rather than a
replicated phenotype contrast.

In particular:

- **fbp, clust_4462:** identical protein sequence in all four isolates.
- **SNF2-like clust_1357**, public rank 1, and **EcsB-like clust_6580**,
  rank 2: identical proteins in all four isolates.
- **PepF-like clust_19905:** identical in all four.
- **ntpI, clust_13198:** one substitution in patient 1179, none in 1044;
  no shared phenotype substitution. The neighboring `clust_3296` and
  `clust_10434` proteins are identical across all four.
- **Pbp5:** no substitutions in CP18/CP30 and one in cp4.2/cp10.2;
  no shared phenotype substitution. This is a cultured-isolate result,
  not a replacement of the earlier MAG-representative counts.
- **LtaS1-like clust_1093:** no substitutions in 1179 and 23 in 1044;
  no replicated substitution pattern.

The GT2 alternative maps to approximately **0.240 Mb**, outside the two
intervals emphasized in regional clustering. The full-proteome comparison
therefore contributes useful candidates that a two-window-only search
would miss. Conversely, strong population-level structure in the
2.4-2.5 Mb region does not make its alleles informative for these particular
patient pairs.

Identical proteins deprioritize an **amino-acid allele explanation** at
these loci; they do not exclude regulatory, expression, or copy-number
effects involving the same genes.

### Audit of the seven initially unresolved discovery candidates

The strict quartet analysis does not silently discard the seven missing
discovery candidates. A separate
[unresolved-candidate review](../../analyses/selection_signatures/family_discovery/paired_isolates/unresolved_candidate_review.tsv)
examines them:

- **Five** have tied CP30 hits representing **identical protein copies**.
  A sequence-level sensitivity comparison retains all tied locus tags,
  checks reciprocal best relationships at the sequence level, and compares
  one identical sequence without claiming unique single-copy orthology.
  These five produce **no shared phenotype substitution or gap columns**.
  They include the glucokinase and TsaB-like candidates.
- **RelA2-like clust_501** and **YicC-like clust_15976** remain without an
  acceptable full-coverage CP30 hit. Both have identical cp4.2 and cp10.2
  proteins, so neither provides the replicated fast/slow whole-protein
  difference sought here. This does not exclude patient-specific effects.
- CP30 annotates the RelA2-like counterpart as adjacent **285-aa and
  450-aa translations**, whereas the other three isolates have **737-aa**
  proteins. This is a fragmentation/possible disruption warning requiring
  nucleotide/read validation, not a proven loss-of-function allele.
  It is worth retaining for antibiotic-stress follow-up even though it
  does not explain the replicated protein-substitution pattern.

The supplement is explicitly separate from the **2,097 strict quartets**
and does not change those main denominators.

### Interpretation limits

This is a **four-isolate prioritization screen**, not an association study.
The pairs represent different lineage backgrounds rather than isogenic
mutants or independent acquisitions of the same mutations. Many shared
residues can reflect shared ancestry; several genes may be linked.
One matching substitution is a permissive screen, not proof of a
phenotypic effect. Raw counts also favor long proteins. Concordance with
the public discovery screen supplies an additional descriptive filter,
not independent causal validation. Regulatory, expression, gene-content,
copy-number, and unresolvable paralog effects remain outside the
four-protein substitution comparison.

### Reproducible outputs

The analysis is implemented in
[paired_isolate_proteins.py](../scripts/selection_signatures/paired_isolate_proteins.py)
and submitted using
[paired_isolate_proteins.sh](../scripts/selection_signatures/paired_isolate_proteins.sh).
[paired_isolate_proteins_verify.py](../scripts/selection_signatures/paired_isolate_proteins_verify.py)
independently checks the alignment-derived counts, shared-site coordinates,
whole-protein patterns, complete proteome accounting, and coverage of all
223 discovery candidates.

Outputs are under
[paired_isolates/](../../analyses/selection_signatures/family_discovery/paired_isolates/):

- `all_quartets.tsv`: every accepted quartet, including invariant genes.
- `shared_pattern.tsv` and `shared_sites.tsv`: phenotype-partitioned
  substitutions and gap columns across the full four-way comparable proteome.
- `prioritization.tsv`: shared-pattern loci with distance separation,
  exact-public-family concordance, and ambiguity/callability information.
- [shortlist.tsv](../../analyses/selection_signatures/family_discovery/paired_isolates/shortlist.tsv):
  compact view of all 66 shared-pattern loci, ordered by shared substitution
  count, with public rank, pairwise differences, and phenotype separation.
- `prioritization_discovery.tsv`: the same view restricted to passing
  public discovery candidates.
- `all_discovery_candidates.tsv`: accounting for all 223 candidates.
- `unresolved_candidate_review.tsv` and
  `unresolved_candidate_alignments/`: identical-copy sensitivity checks and
  remaining full-coverage failures for the seven excluded candidates.
- `orthology_audit.tsv`, `unassigned_proteins.tsv`, `public_mapping.tsv`:
  exclusions, unresolved mappings, and proteins outside accepted quartets.
- `alignments/`: individual input proteins, MAFFT alignments, and logs.
- `input_provenance.json`, `summary.json`, `verification.json`: input/source
  checksums, program versions, output counts, and verification.

Five synthetic tests cover exact phenotype alleles, private substitutions,
patient rather than phenotype partitions, gap/unknown exclusions, and
tied-hit handling. SLURM job **10685074** completed the full comparison;
**10685422** independently verified **2,097 quartets, 372 shared
substitution/gap-column records, and all 11,994 input proteins**.
Job **10688702** repeated verification and completed the seven-candidate
audit implemented in
[paired_isolate_candidate_audit.py](../scripts/selection_signatures/paired_isolate_candidate_audit.py).
Final verification and compact-shortlist export completed in **10689641**.
All jobs exited successfully. Tables and sequences were retrieved locally;
the [complete output archive](../../analyses/selection_signatures/family_discovery/paired_isolates_outputs.tar.gz)
also contains every alignment, MAFFT log, and raw DIAMOND hit table
(excluding only the rebuildable DIAMOND database). No new software
environment was installed.

### Focused comparison of the BCAA candidate with characterized BrnQ paralogs

To test whether the `brnQ2` annotation of `clust_203` specifically connects
it to the BrnQ2 studied by
[Kaiser et al. (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4333469/),
both modal public-family representatives (459 aa each) were compared with
the three USA300 FPR3757 reference loci identified in that paper.
The downloaded UniProt proteins were BrnQ1, SAUSA300_0188
(A0A0H2XHJ7; 451 aa); BrnQ2, SAUSA300_0306 (A0A0H2XJ87; 425 aa);
and BrnQ3, SAUSA300_1300 (Q2FH31; 447 aa).
These are reference-locus comparisons, not sequence verification of the
laboratory strains or constructs used in the experiments. The current
BrnQ2 record is 425 aa, whereas the paper reports 435 aa; that discrepancy
was not resolved here.

Global pairwise alignments used BLOSUM62, gap opening -10, and extension
-0.5 in Biopython 1.78. Identity and positive-score similarity use all
alignment columns, including gaps, as denominator. Coverage below is the
fraction of our 459-aa protein paired with a reference residue.

| Kaiser reference | Family 1 identity | Family 2 identity | Coverage of our proteins | Positive-score similarity |
|---|---:|---:|---:|---:|
| BrnQ1 | 41.0% | 39.9% | 97.8% / 97.8% | 66.8% / 65.7% |
| BrnQ2 | 30.1% | 29.7% | 91.3% / 90.6% | 53.1% / 52.4% |
| BrnQ3 | 29.6% | 29.5% | 93.0% / 93.9% | 53.4% / 53.1% |

Local alignments gave the same best match: BrnQ1, with 41.7% / 41.2%
identity versus 31.6% / 32.1% for BrnQ2 and 30.6% / 30.8% for BrnQ3.
The two public representatives differ at 16 of 459 residues.

**Interpretation:** this supports full-length BrnQ-family homology,
with greater similarity to the experimentally characterized broad
Ile/Leu/Val transporter BrnQ1 than to the Ile-preferring BrnQ2. It does
not support interpreting the Prokka name `brnQ2` as evidence for
BrnQ2-specific orthology or isoleucine specificity. Broad BCAA transport
is a better working hypothesis than an exclusively isoleucine-focused
one, but sequence similarity alone does not establish substrate
specificity, transport kinetics, or functional differences between our
alleles. No phylogeny or broader orthology analysis was performed.

The [comparison table](../../analyses/selection_signatures/family_discovery/brnq_comparison/comparison.tsv),
[alignments](../../analyses/selection_signatures/family_discovery/brnq_comparison/alignments.txt),
and [provenance](../../analyses/selection_signatures/family_discovery/brnq_comparison/provenance.json)
retain global/local metrics, downloaded accessions, and sequence checksums.
Only public reference accessions were sent to UniProt; all sequence
comparisons ran locally.

The comparison is implemented in
[compare_brnq.py](../scripts/selection_signatures/compare_brnq.py).

#### Structural comparison with the three BrnQ reference models

The AlphaFold DB model for
[Q3XYT8](https://alphafold.ebi.ac.uk/entry/Q3XYT8), from *E. faecium*
TX0016/DO, has an **exact sequence match to our 459-aa family-1 modal
representative** (SHA256
`51fa4d41066dcc8b38dfc1e0a5fd9367977f52a810916c41fe6571d18bb9e453`).
Thus no surrogate sequence or newly predicted structure was needed for
family 1. Family 2 was not structurally modeled.

Downloaded AlphaFold structures for that sequence and all three USA300
reference proteins were aligned locally with USalign (executable version
20241108), using sequence-independent monomer alignment. Each model's
complete PDB sequence was checked against its expected protein sequence.
All four models had mean pLDDT of 85.8--90.3; our exact-match model had
mean pLDDT 90.3, with 94.1% of residues at pLDDT >=70.

| Reference model | Aligned residues | C-alpha RMSD (angstrom) | TM-score normalized to our 459-aa model |
|---|---:|---:|---:|
| BrnQ1 | 449 | 1.15 | 0.959 |
| BrnQ2 | 417 | 1.79 | 0.870 |
| BrnQ3 | 428 | 2.22 | 0.874 |

TM-score measures global structural agreement, with 1 indicating a perfect
match; it is not a probability of functional equivalence. After independently
excluding residues with pLDDT <70 from each model, BrnQ1 remained the
closest match: 428 aligned residues, RMSD 0.95 angstrom, and TM-score
0.976, versus 0.875 for BrnQ2 and 0.899 for BrnQ3 (normalized to the
remaining candidate residues).

**Conclusion:** the predicted overall fold is highly similar to all
three BrnQ proteins and most similar to BrnQ1, agreeing with the sequence
comparison. This reinforces a BrnQ-like transporter interpretation, but
does not identify the transported substrate. In particular, even BrnQ3,
which did not show BCAA transport under Kaiser's conditions, has a highly
similar predicted fold. Global structural similarity therefore cannot
separate broad BCAA transport from isoleucine preference or another
substrate. These are predicted, ligand-free structures rather than
experimentally determined substrate complexes; sequence and AlphaFold
evidence are also not independent. Local pocket geometry, conformational
state, oligomerization, transport activity, and differences between our
alleles remain unresolved. The 425-versus-435-aa BrnQ2 reference discrepancy
noted above also applies to this comparison.

For clarity, the earlier 66.8% positive-score similarity to BrnQ1 consists
of 189 identical columns and 119 additional BLOSUM62-positive substitutions
among 461 alignment columns. Such substitutions are favored in the
empirical substitution matrix; they are not guaranteed to preserve
function at a particular residue.

The [structural results](../../analyses/selection_signatures/family_discovery/brnq_comparison/structures/comparison.tsv)
and [model provenance](../../analyses/selection_signatures/family_discovery/brnq_comparison/structures/provenance.json)
retain confidence summaries, model URLs, checksums, and alignment metrics.
Full models, confidence-filtered models, and USalign outputs are retained
in the same directory. Downloads used public accessions only; no project
sequences were uploaded.

The structural comparison is implemented in
[compare_brnq_structures.py](../scripts/selection_signatures/compare_brnq_structures.py).
Run the sequence comparison first, then the structural comparison, in
the existing local `biopython` environment. The structural script uses
the local `us-align` environment's USalign executable.

### BCAA transport redundancy, biosynthesis, and linkage to Pbp1B

This follow-up audits the four **cultured isolates**, not their earlier
MAG representatives: CP18 and CP30 from patient 1179, and cp4.2 and cp10.2
from patient 1044. The first member of each pair is the fast isolate.
It combines the existing 11,994-protein inventory and accepted ortholog
quartets with targeted searches of both predicted proteins and six-frame
genomic translations.

#### Alternative putative BCAA transporters

All four isolates encode the following homologous loci:

| Locus/system | Public group | CP18 locus tag | Length | Four-isolate AA comparison |
|---|---|---|---:|---|
| Discovery candidate, Prokka `brnQ2` | `clust_203` | EFMCP18_01815 | 459 | 16 shared fast/slow substitutions; exact matching fast proteins and exact matching slow proteins |
| Second LIVCS-family transporter, Prokka `brnQ` | `clust_11311` | EFMCP18_00172 | 450 | Identical in all four |
| **BcaP-like APC-family permease** | `clust_5773` | EFMCP18_00513 | 458 | Identical in all four |
| More distant BcaP-related APC permease | `clust_4087` | EFMCP18_01286 | 449 | Identical in all four |
| More distant BcaP-related APC permease | `clust_1446` | EFMCP18_02168 | 440 | One difference only in the 1179 pair; none in 1044 |
| AzlC/AzlD-family system | `clust_2234` / `clust_11619` | EFMCP18_01363 / EFMCP18_01362 | 259 / 105 | AzlC identical; AzlD has one difference only in 1179 |
| Second AzlC/AzlD-family system | No consistent eligible-group mapping | EFMCP18_02577 / EFMCP18_02578 | 235 / 107 | Both identical in all four |

The second LIVCS protein is a paralog of our candidate at the
transporter-family level. BcaP-like APC permeases represent a **different
transporter family**, not additional BrnQ paralogs.

The strongest BcaP match is EFMCP18_00513 and its three isolate orthologs:
**46.237% identity over 99.35% of the 465-aa reference's coordinate span**,
BLASTP E=7.92e-126, against the reviewed, experimentally characterized
*B. subtilis* BcaP (O07576). The weaker APC matches are 26.4--28.0%
identical across 88--95% of that reference and should not be assigned
BCAA specificity from this evidence. Even the strongest match is
appropriately described as **BcaP-like**, not a functionally validated
enterococcal BCAA transporter. The reference BcaP is experimentally
associated with Ile/Val uptake and broader amino-acid transport:
[Belitsky (2015)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4372739/) and
[reviewed UniProt O07576](https://www.uniprot.org/uniprotkb/O07576/entry).

Both LIVCS proteins have substantial full-length matches to reviewed
*B. subtilis* BrnQ/BraB proteins. Those reference names do not establish
which enterococcal paralog has the same substrate preference or
regulation. The prior focused comparison shows that our discovery
candidate is more similar to Kaiser's *S. aureus* BrnQ1 than BrnQ2.

The AzlCD systems belong to the LIV-E family, generally associated with
amino-acid **export**; their presence must not be counted as evidence for
two extra uptake systems. The first system's Prokka product uses the
generic word "transporter," and neither its direction nor exact substrate
has been experimentally tested in these isolates.

No significant hits were found for the reviewed *E. coli* LIV-system
substrate-binding proteins LivJ/LivK or permeases LivH/LivM, in proteins
or genomic translations. Numerous LivF/LivG ATPase matches instead hit
generic ABC ATPases, including glutamine, methionine, phosphate, peptide,
and other transporter annotations. These are **not evidence for a
substrate-specific LIV ABC system** without the corresponding components.
This targeted negative result does not exclude other, more divergent
ABC uptake systems. Oligopeptide/dipeptide transport annotations are also
present and could provide amino acids through peptides.

Thus our candidate is **not the only plausible BCAA uptake route**.
The additional BrnQ-family protein and strongest BcaP-like protein do
not themselves reproduce the fast/slow AA pattern. Their invariant
sequences do not exclude expression differences, redundancy, or
condition-dependent contributions to uptake.

#### BCAA biosynthetic capacity and predicted auxotrophy

The four isolates share the same principal pattern:

| Pathway function | Evidence in all four isolates | Interpretation |
|---|---|---|
| IlvA, threonine dehydratase | No qualifying protein homolog; no genomic hit at E<=1e-5 | No support for the canonical Ile-entry enzyme; short CysK-related protein matches are not IlvA assignments |
| IlvB/IlvH(N), biosynthetic acetohydroxyacid synthase | No IlvH/N match; IlvB queries match PoxB and AlsS | Shared enzyme-family homology is not proof of a biosynthetic IlvB system |
| **IlvC**, ketol-acid reductoisomerase | No protein or genomic hit at E<=1e-5 | Missing support for a common upstream BCAA step |
| **IlvD**, dihydroxy-acid dehydratase | No protein or genomic hit at E<=1e-5 | Missing support for another common upstream step |
| **LeuA/LeuB/LeuC/LeuD**, leucine-specific branch | No protein or genomic hit at E<=1e-5 | No support for the canonical leucine branch |
| **IlvE**, terminal branched-chain transaminase | Full-length homolog present; 337-aa proteins identical in all four | Retained terminal transamination does not restore the missing upstream pathway |
| AlsS/AlsD | Adjacent annotated acetolactate synthase/decarboxylase genes present | Consistent with acetoin-associated metabolism; not a complete BCAA biosynthetic route |

The negative IlvC, IlvD, and LeuA-D findings hold against reviewed
references from **both *B. subtilis* and *E. coli*** and in searches
against the assembled DNA, not only gene names or predicted ORFs.
IlvH and IlvN are alternative names for the regulatory small subunit
in the two reference organisms, not two separately required enzymes.

**Inference:** all four isolates are predicted to lack complete canonical
de novo biosynthetic routes for Ile, Leu, and Val. This supports
**predicted BCAA auxotrophy/exogenous BCAA dependence**, not an
experimentally established phenotype. Divergent enzymes, alternative
routes, assembly defects, precursor salvage, and peptide-derived BCAAs
remain caveats. IlvE could support metabolism of supplied keto-acid
precursors; growth in rich or peptide-containing medium therefore would
not establish de novo BCAA synthesis.

Importantly, this is a **shared predicted requirement**, not evidence
that only the slow isolates are auxotrophic. It makes variation in uptake
biologically plausible but does not demonstrate that the two `clust_203`
alleles differ in transport or explain growth differences.

As independent species-level context, the experimentally validated
TX0016/DO metabolic study,
[DOI 10.3389/fmicb.2026.1941652](https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2026.1941652/full),
reports that omission of **each of Leu, Ile, and Val** markedly reduced
growth, classifying all three as required under its conditions. Those
experiments support the plausibility of our prediction but are not
measurements of our four isolates.

#### BCAA-Pbp1B co-segregation in the 638-genome discovery cohort

Using the original 1%-complete-linkage family assignments, 632 of 638
genomes have callable families at both loci. Of these, **457** have
family 1 or 2 at **both** loci:

| BCAA `clust_203` family | Pbp1B family 1 | Pbp1B family 2 | Total |
|---|---:|---:|---:|
| Family 1, matching our fast isolates | 268 | 3 | 271 |
| Family 2, matching our slow isolates | 73 | 113 | 186 |
| Total | 341 | 116 | 457 |

Family numbers are local labels, not equivalent molecular alleles across
genes. They are associated with fast/slow only through our four cultured
isolates; no fast/slow phenotype was measured for this public cohort.

- Binary **r2=0.45334**, independently recomputed from raw family calls.
- **381/457 (83.37%)** occupy the family-1/1 or family-2/2 combinations
  seen in our isolate pairs; **76/457** occupy the other combinations.
- BCAA family 1 occurs with Pbp1B family 1 in **268/271 (98.89%)** cases.
  BCAA family 2 occurs with Pbp1B family 2 in only **113/186 (60.75%)**:
  the association is distinctly asymmetric.
- Across the same 100 one-genome-per-known-ST draws used previously,
  median binary r2 is **0.37470**, with 2.5th--97.5th draw percentiles
  **0.32219--0.41925**. These are resampling summaries, not a
  phylogenetic correction.
- All-family **ARI=0.21276** over the 632 jointly callable genomes;
  this includes the additional protein families omitted from binary r2.
- The within-ST conditional r2 is **0.74060**, but it uses only **five
  STs / 169 genomes** with variation at both loci. Its fixed-margin
  permutation P=0.001 and regional-pair BH q=0.00180 do not make it
  a whole-cohort or full population-structure-adjusted estimate.
- Reference midpoint separation is **25,327 bp**.

There are 511 genomes with top-two BCAA calls and 582 with top-two Pbp1B
calls separately. Thus the 181 genomes outside the joint binary subset
are not 181 missing genes: 175 are jointly callable but carry an
additional family at one locus, and six lack a callable assignment at
one or both loci.

**Conclusion:** the loci are associated but are not an inseparable
allelic block. Their perfect fast/slow correspondence in our two pairs
cannot by itself distinguish their respective phenotypic contributions.

#### Implementation, outputs, and verification

[bcaa_genome_audit.py](../scripts/selection_signatures/bcaa_genome_audit.py)
downloads 31 reviewed public reference proteins from *B. subtilis* 168
and *E. coli* K-12 and generates the audit.
[bcaa_genome_audit.sh](../scripts/selection_signatures/bcaa_genome_audit.sh)
runs BLASTP against all 11,994 predicted proteins and TBLASTN against
each full isolate assembly, including its additional contigs.
SLURM job **11287592** completed the initial search using BLAST+ 2.16.0;
final job **11288948** repeated the searches, passed all five tests, and
completed raw-family-call linkage verification successfully.
Only public accession queries were sent externally; isolate sequences
were searched on the HPC.

Raw hits are retained at E<=1e-5. A screening flag for substantial
homology requires E<=1e-10, identity >=25%, and query-coordinate
coverage >=70% in one HSP. That flag **does not assert substrate-specific
function**: PoxB/AlsS and generic ABC ATPases explicitly illustrate why.
Unmerged fragments and distant homologs remain an absence caveat.

Main outputs in
[bcaa_genome_audit/](../../analyses/selection_signatures/family_discovery/bcaa_genome_audit/):

- `focal_loci.tsv`: compact four-isolate loci, tags, lengths, and AA contrasts.
- `reference_presence.tsv`: all 124 reference/isolate comparisons,
  with best protein/genomic hits and explicit empty results.
- `annotation_inventory.tsv`, `protein_hits_annotated.tsv`,
  `genome_hits.tsv`, `transporter_homologs.tsv`: supporting and raw-hit
  audit views; the latter includes nonspecific ABC homologs, not just
  candidate BCAA transporters.
- `bcaa_pbp1b_linkage.tsv`, `linkage_verification.json`: saved association
  statistics and independent recomputation from raw family calls.
- Public reference sequences, raw searches, genome checksums, software
  version, and input/report provenance.

[Five focused tests](../scripts/selection_signatures/test_bcaa_genome_audit.py)
passed locally and on the HPC, covering coordinate-based coverage, reverse genomic
coordinates, significance/identity boundaries, empty searches, and
explicitly rejected empty reports. Raw-call recomputation independently
confirmed the contingency, binary r2, all-family ARI, and within-ST r2
and denominators. The ST-resampling and permutation summaries are reused
from the previously verified regional analysis, not rerun here.

### Protein-coordinate map of the two BrnQ1-like candidate forms

The [annotated variant map](../../analyses/selection_signatures/family_discovery/brnq_comparison/variant_map/brnq_variant_map.png)
shows the 16 observed differences between the two common `clust_203`
forms; this is the discovery candidate annotated `brnQ2` by Prokka,
**not** the additional 450-aa `brnQ` paralog. Both forms are 459 aa.
Their sequences were checked against the cultured-isolate proteins:
family 1 exactly matches CP18 and cp4.2 (fast), and family 2 exactly
matches CP30 and cp10.2 (slow).

![BrnQ1-like candidate: sequence differences, Pfam family match, predicted membrane helices, and model confidence](../../analyses/selection_signatures/family_discovery/brnq_comparison/variant_map/brnq_variant_map.png)

- **Panel A:** full-length sequence coordinates, the Pfam
  `Branch_AA_trans` family match **PF05525, residues 10--437**, and
  **12 predicted transmembrane helices**. This broad family match is
  not a set of independently resolved catalytic domains. The
  transmembrane intervals come from UniProt Q3XYT8 RuleBase predictions
  (ECO:0000256), not experimentally established membrane topology.
  Blue markers fall within those intervals; orange markers fall outside.
- **Panel B:** AlphaFold pLDDT for the exact family-1 sequence, with the
  differences marked. Confidence is not functional importance, and no
  family-2 structural model is implied.
- **Panel C:** all 16 positions with the actual amino acids in each form.
  Columns here are equally spaced for legibility, **not proportional
  to physical sequence distance**. Family-1-to-family-2 notation specifies
  the comparison direction, not ancestral-to-derived substitutions.
- **Panel D:** a compact protein-distance overview retaining the
  physical spacing of the variants.

**Descriptive pattern:** 11/16 differences occur at residues 373--454,
toward the C terminus; the other five occur at 41, 44, 123, 174, and 186.
Six differences fall inside predicted helices (TM2, TM11, or TM12), and
ten outside. Several lie close to predicted helix boundaries, so those
categories should not be overinterpreted. Fifteen variant positions have
family-1 pLDDT >=70; residue 454 has pLDDT 38.78. No enrichment test,
functional-effect ranking, or binding-pocket assignment was performed.

**Active/binding-site limitation:** neither the exact-match Q3XYT8
UniProt record nor the Kaiser BrnQ1 reference A0A0H2XHJ7 contains curated
active-site, binding-site, or generic site features in the retrieved
annotations. The plot explicitly states this instead of inventing
substrate contacts. A transporter need not have an enzyme-like catalytic
active site, and the absence of an annotation does not imply absence of
a substrate-binding region. The ligand-free AlphaFold model and global
fold comparison do not establish which residues contact BCAAs or cations.

Implemented by
[brnq_variant_map.py](../scripts/selection_signatures/brnq_variant_map.py)
and [plot_brnq_variant_map.R](../scripts/selection_signatures/plot_brnq_variant_map.R).
Preparation uses Python's standard library; plotting uses base R in
the existing local `r-4.4.2` environment. Only public accession queries
were sent to UniProt/InterPro. No project sequence was uploaded.

The [output directory](../../analyses/selection_signatures/family_discovery/brnq_comparison/variant_map/)
contains PNG, [PDF](../../analyses/selection_signatures/family_discovery/brnq_comparison/variant_map/brnq_variant_map.pdf),
and [SVG](../../analyses/selection_signatures/family_discovery/brnq_comparison/variant_map/brnq_variant_map.svg)
versions, a [per-residue variant table](../../analyses/selection_signatures/family_discovery/brnq_comparison/variant_map/variants.tsv),
feature/confidence tables, downloaded annotation records, and sequence/source
checksums. Four [focused tests](../scripts/selection_signatures/test_brnq_variant_map.py)
cover 1-based coordinates and inclusive interval boundaries, identical
sequences, indels, and nonstandard residues.

## References

- [PGAP2 repository and publication](https://github.com/bucongfan/PGAP2)
- [Input formats](https://github.com/bucongfan/PGAP2/wiki/Quick-start)
- [Algorithm](https://github.com/bucongfan/PGAP2/wiki/Algorithm)
- [Partition parameters and outputs](https://github.com/bucongfan/PGAP2/wiki/Partition)
