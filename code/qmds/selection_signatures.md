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

## References

- [PGAP2 repository and publication](https://github.com/bucongfan/PGAP2)
- [Input formats](https://github.com/bucongfan/PGAP2/wiki/Quick-start)
- [Algorithm](https://github.com/bucongfan/PGAP2/wiki/Algorithm)
- [Partition parameters and outputs](https://github.com/bucongfan/PGAP2/wiki/Partition)
