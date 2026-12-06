# Tool versions: what is pinned, what was updated, what is deliberately frozen

Every conda environment runs from an exact lockfile (`conda_envs/lock/<env>.linux-64.txt`,
`conda list --explicit --md5`). The `.yml` files are the human-readable source the lockfiles are solved from.

## Updated 2026-12-06 (reviews D12, D13): R 4.5 stack

| Env | Tool | Before | Now | Why / what can change |
|---|---|---|---|---|
| batch_correction_env | R | 4.3.3 | 4.5.3 | Same R as the MetaPhlAn/HUMAnN environments. All ConQuR dependencies moved to their R 4.5 conda-forge builds (dplyr 1.2.1, glmnet 5.0, zCompositions 1.6.2, Matrix 1.7-6, ade4 1.7-24, gplots 3.3.0, ROCR 1.0-12, fastDummies 1.7.6, Rcpp 1.1.2, RcppArmadillo 15.6.2-1). |
| batch_correction_env | vegan (D12) | 2.6-10 | 2.7-5 | Latest; conda-forge builds 2.7-5 for R 4.4/4.5 only. ConQuR's scorer still calls `adonis2(..., by="terms")` through the unchanged `adonis2-terms-v1` patch. |
| batch_correction_env | ConQuR, cqrReg (local builds) | r43_1, r43_0 | r45_2, r45_1 | Rebuilt for R 4.5.3 from the same sources (ivartb/ConQuR_par@ff233085, cqrReg 1.2.1) and the same patch; the module's RemoteSha and patch checks are unchanged. |
| decontam_env | R, Bioconductor (D13) | R 4.3.3, decontam 1.22.0, phyloseq 1.46.0 | R 4.5.3, decontam 1.30.0, phyloseq 1.54.2 | 1.30.0 still has the internal `isContaminantPrevalence()` the script uses for zero-total batches, and the run-time self-check passes. |
| decontam_env | vegan (D12) | 2.7-1 (unpinned) | 2.7-5 | Now pinned. phyloseq dependency; decontamination.R does not call vegan. |

Checked on the synthetic fixtures of `tests/integration/make_fixtures.py` (run B, C, E inputs), decontamination
then batch correction, old versus new environments: the decontam tables are byte-identical apart from a
last-digit (1 ulp) change in `fisher_p` / `bh_q` of one row (same flags, same per-batch p-values), and every
batch-correction table, corrected and normalised matrix, PERMANOVA summary and PCoA plot is byte-identical
(only the recorded vegan version changes). Real-cohort before/after comparison has not been run.

## Updated 2026-12-05 (reviews D08, D09, D14)

| Tool | Before | Now | Release environments |
|---|---|---|---|
| skani | 0.3.1 | 0.4.0 | validation_env (identical ANI on 91 genome pairs) |
| FastQC | 0.12.1 | 0.13.0 | fastqc_env (after the T11 per-sample naming fix) |
| MultiQC | 1.26 | 1.35 | multiqc_env |
| Nextflow (recommended) | 26.04.6 | 26.10.7 | runner; minimum stays >= 24.10.0. The integration suite passes on 26.10.7 (189/189) |

QC reports only: no taxonomic or abundance output depends on FastQC or MultiQC.

## Updated 2026-11-29 (PR-E)

| Tool | Before | Now | Release environments |
|---|---|---|---|
| fastp | 1.3.7 | 1.4.0 | fastp_env |
| SAMtools and HTSlib | 1.24 | 1.25 | samtools_env, minimap2_env, metaphlan4_env, metaphlan42_env, humann3_env |

PR-E uses the Bioconda Linux builds and keeps minimap2, MetaPhlAn, and HUMAnN at
their existing versions. The Linux locks include compatible compression, HTTP, and
R-related dependency builds where the HTSlib requirements affect the existing environment.
The regression covers FASTQ filtering, BAM and CRAM extraction, `samtools fastq -N`
read names, and low-alignment-score rescue.

## Updated 2026-10-26 (branch `feat/tool-bump`)

| Env | Tool | Before | Now | Why / what can change |
|---|---|---|---|---|
| minimap2_env | minimap2 | 2.28 | 2.31 | Latest. Same flags. Host depletion. |
| minimap2_env, samtools_env, metaphlan4_env | samtools | 1.21 / 1.22 | 1.24 | Latest. Same subcommands. |
| validation_env | minimap2 | 2.28 | 2.31 | Same as host depletion, so both alignments use one version. |
| fastp_env | fastp | 0.24.0 | 1.3.7 | Version pksProfiler validated at the time. **Can move read counts:** fastp 1.x enables poly-G trimming for more read-name prefixes and allows one indel in adapter matching. The JSON layout read by `filter_reads.nf` is unchanged. |
| krakenUniq_bracken_env | bracken | 2.9 | 3.1p1 | Same flags (`-d -i -o -w -r -l -t`). Prints `Bracken v3.0.1` (upstream did not update VERSION). In pksProfiler, the abundance and mpa tables were identical; the per-node column of the `-w` report changed. The env was also reduced from a 134-package export to what the task runs (python 3.12, krakenuniq, bracken, gawk, gzip, coreutils). |
| metaphlan4_env | bowtie2 | 2.5.4 | 2.5.5 | Patch release; reads the same mpa_vJun23 index. |

These match the versions pksProfiler adopted on 12 Oct 2026, after a 10-sample TCGA regression with 0 tier changes.
**MiCoScope needs its own before/after regression on CRC50 before tagging**; it is review item #8 and runs before the release is tagged.

## Deliberately frozen

| Env | Tool(s) | Pinned | Why frozen |
|---|---|---|---|
| batch_correction_env | ConQuR (local build, ivartb/ConQuR_par@ff233085 + `adonis2-terms-v1` patch), cqrReg 1.2.1; R 4.5.3, vegan 2.7-5 since 2026-12-06 | ConQuR commit and patch as is | Upstream ConQuR calls `vegan::adonis`, which later vegan releases removed; the local build replaces it with `vegan::adonis2` (`conda_envs/recipes/r-conqur/adonis2-compat.patch`, #26) and the module checks the patch is present. ConQuR and cqrReg are built locally for the pinned R (`conda_envs/local_channel`, `params.conqur_sha`). Changing R or vegan needs the local packages rebuilt and the batch-correction tests rerun. |
| decontam_env | R 4.5.3, decontam 1.30.0, phyloseq 1.54.2 (since 2026-12-06) | as is | Bioconductor versions are tied to the R version. Kept on the same R as batch correction, and validated by the decontam tests. The script uses decontam's internal `isContaminantPrevalence()`; check it still exists before moving decontam. |
| metaphlan42_env (default), metaphlan4_env, humann3_env | MetaPhlAn 4.2.6 + mpa_vJan26 for all taxonomy; MetaPhlAn 4.1.1 + mpa_vJun23_CHOCOPhlAnSGB_202403 (from 1 Dec 2026, review D04; was 202307) for the separate HUMAnN-only profile | changed 23 Nov 2026 | Adopted after a 10-sample comparison (review #15): same gate decisions, near-identical richness (median 32.5 vs 33 species), identical consensus overlap; peak memory 41.6 GB (vs 19.1). HUMAnN 3.9 refuses vJan26 profiles by an explicit version check, so `--skip_humann3 false` switches MetaPhlAn back to 4.1.1 + vJun23 (`--metaphlan_db_vjun23`, lib/Mpa.groovy). The KrakenUniq database is unchanged. |
| humann3_env + humann_aligners_env | HUMAnN 3.9 (humann3_env); bowtie2 2.5.5, DIAMOND 2.1.12 (humann_aligners_env) | bowtie2 2.5.4 → 2.5.5 (review D07). From 3 Dec 2026 they run from humann_aligners_env: the humann 3.9 package (builds _0 and _2) bundles bowtie2 2.2.3 and DIAMOND 2.0.15, which overwrote the pinned copies inside humann3_env, so earlier HUMAnN runs used 2.2.3 / 2.0.15 | HUMAnN 3.9 and its UniRef90 index pair with DIAMOND 2.1.12 (D10) |
| validation_env | skani 0.4.0 | 0.3.1 → 0.4.0 (review D06, 6 Dec 2026) | skani builds the 99.5% dedup and the ANI clusters of the validation reference. Checked before adopting: `skani triangle -E` on 20 public Escherichia/Shigella/Fusobacterium genomes gives the same 91 pairs with identical ANI (max difference 0.000) and the same decisions at 99.5/95/92%. 0.4.0 changes the saved-sketch format; the reference cache is keyed anew in this release anyway (T01). |
| metaphlan4_env, metaphlan42_env, humann3_env | skani 0.2.0 | as is, never called | Two skani versions are intentional (review #36). Only one step runs skani: the validation-reference build (`scripts/build_validation_ref.py`, process `buildValidationRef`), in validation_env with 0.3.1. The MetaPhlAn and HUMAnN environments carry 0.2.0 only because their conda solve pulls it in; no pipeline process calls skani there, and the tool-version record lists it for validation_env only. Unifying would mean re-solving the MetaPhlAn/HUMAnN environments for a binary they never use. |
| krakenUniq_bracken_env | KrakenUniq 1.0.4 | latest | Already the latest release. |
| — | KrakenUniq database 2023-08-08, MetaPhlAn mpa_vJun23 | as is | Database updates change results more than tool updates. Separate decision. |

## Rules
- Change a pin only together with its lockfile (`conda_envs/build_envs.sbatch`, or the dated build script in the audit folder).
- A tool update that can move counts needs a before/after regression on real samples before a release is tagged.
- When the run-time tool-version guard is enabled, a tool that prints a different version string than its conda
  version (Bracken 3.1p1 → `v3.0.1`) must be listed as a known alias, or the strict check stops the run.
