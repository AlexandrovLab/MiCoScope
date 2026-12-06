# Changes in this version

Not yet released; these are the changes since the last tagged state of `main`.

- **Decontamination and batch correction move to R 4.5.3 (reviews D12, D13).** decontam_env: decontam
  1.22.0 -> 1.30.0, phyloseq 1.46.0 -> 1.54.2, vegan 2.7-5 (now pinned). batch_correction_env: vegan
  2.6-10 -> 2.7-5 and every ConQuR dependency on its R 4.5 build; ConQuR (ivartb/ConQuR_par@ff233085 +
  `adonis2-terms-v1`) and cqrReg 1.2.1 rebuilt for R 4.5 (`r45_2` / `r45_1` in `conda_envs/local_channel/`).
  On the synthetic integration fixtures the outputs match the R 4.3.3 environments byte for byte, except a
  1-ulp change in one `fisher_p` / `bh_q` value; see [tool versions](tool_versions.md). Nextflow builds both
  environments again on the next run.
- **The results-folder quarantine no longer grows on every resume (review T03 follow-up).** Each resume
  moved the previous results to `.micoscope-publication/quarantine/<attempt>/` and nothing removed them.
  Only the newest `--publication_keep_attempts` attempts (default 1) are kept; older ones are removed
  when a run starts. Changing the setting never blocks a resume.
- **Every run writes `RUN_STATUS.txt` (VALID / INVALID / INCOMPLETE) next to `RUN_REPORT.txt` (review T14).**
  A failed provenance check used to leave Nextflow's exit status at 0; drivers can now require VALID
  (snippet in `docs/hpc.md`). A downstream-enforced release-validity record remains v1.1.

- **skani 0.4.0 in the validation environment (review D06).** Same 91 pairs, identical ANI and the same
  dedup / anchor / group decisions as 0.3.1 on 20 public genomes.

- **What a default call means is stated with the outputs (review S30).** `consensus_status.tsv` gains an
  `evidence` line (pass-through: Bracken estimates only; consensus: cohort-level genus agreement, species
  are Bracken estimates, no alignment check unless validation ran), and the README has a section on it.

- **Genus = sum of the corrected species (review S23).** New `<prefix>_genus_from_species/` output:
  the species run's downstream table summed to genus, with its samples. The independently corrected
  genus run stays as a labelled sensitivity analysis.

- **Batch-correction report: per-taxon effect changes, lost taxa counted (reviews S21, S22).** The
  summed "kept" figure now counts a strong taxon gone from one group after correction as 0 instead of
  dropping it; the report adds attenuated / inflated / similar / sign-flip / lost / newly two-fold
  counts, the share moving by more than 1 log2 unit and the rank correlation of the effects, and any of
  them can raise the review flag (a sum can hide opposing changes: 4, 2 -> 0.1, 5.9). The effect-size
  table gains `log2_change` and `change_class` per taxon.

- **Batch-correction covariate types are declared, and number-coded categories are no longer fitted as
  numbers (review S19); can change batch-correction results.** `--batch_corr_covariate_types`
  (default `age_diag:numeric,bmi:numeric`); an undeclared whole-number covariate with <= 10 distinct
  values is categorical. Each covariate's type and reason: `corrected/batch_covariate_types.tsv`.

- **`--decontam_min_depth` applies a library minimum to every sample (review S16).** `--decontam_min_library`
  only checks samples that are all-zero after `--decontam_min_abundance`, so of two equally shallow
  libraries the one that kept a taxon stayed in the prevalence test. The new option (default 0, off)
  excludes any sample below it as `insufficient_depth`; it needs the library-size table.

- **`--save_intermediates true` also keeps KrakenUniq's per-read assignments** (`<sample>.krakenuniq.output.txt.gz`
  under `BRACKEN/`): the classified-reads file carries no taxid. Default runs are unchanged.

- **Decontamination reports what was tested per taxon and batch, and combined p-values (reviews S14,
  S15).** New `contamination_status.tsv` (taxon x batch: flagged / evaluated_not_flagged / unevaluable /
  absent / not_evaluated, for the output taxa) and `contamination_status_summary.tsv` (share of retained
  cells and reads in each state). `contaminants_final.tsv` gains `fisher_p` and `bh_q`, reported only:
  the removal rule is unchanged and is not FDR control.

- **Validation records the competitors of each call (review S01).** New stats columns
  `relatives_in_reference` / `n_relatives_in_reference`: the same-genus species present in the reference.
  The docs state that validation is conditional on the candidate panel; panel expansion is v1.1.

- **ANI groups report their within-group ANI range and chaining (review S06).** `ani_groups.tsv`, kept
  with the validation reference: members, lowest/highest member-pair ANI, `chained=yes` when a pair is
  below `--validation_group_ani`. Grouping itself is unchanged (aligned-fraction minimum, genome quality
  checks and complete linkage are planned for v1.1).

- **Validation adds a high-confidence species table, a status summary and a group-resolved table
  (reviews S03, S04, S05).** The main validated table is unchanged. The high-confidence table keeps a
  count only where the species itself validated and is not low-support (`NA` otherwise, `0` only for no
  reads); group-level evidence never becomes a species call and is reported per group instead.
  Old #3 (10,000 estimated, ~20 aligned) is disclosed, not fixed: the main table keeps the estimate.

- **Alignment validation requires 90% query coverage (review S02); changes validation results.**
  Identity (1 - NM / aligned columns) ignored clipped bases, so a 60-base perfect local match on a
  150-base read (40% of it) scored above a full-length read with 2 mismatches. Every alignment,
  microbial or human, must now cover `--validation_min_query_cov` (0.90) of the read; secondary
  records use the primary read length. Rejected alignments are counted in
  `<sample>.validation_alignment_qc.tsv`. The 0.90 default is not yet calibrated (Ludmil's
  80/90/95% sweep); `--validation_min_query_cov 0` restores the previous behaviour.

- **FastQC 0.13.0 and MultiQC 1.35 (reviews D08, D09).** QC reports only; lockfiles re-solved
  (`fastqc_env`, `multiqc_env`).

- **Batch correction needs a valid significance gate and interpretable R² (review R03); can change
  batch-correction decisions.** A missing baseline p no longer lets correction proceed (it is
  `uncorrected_not_evaluable`); a negative candidate R² (possible with Bray-Curtis in any PERMANOVA mode)
  is ranked as 0 only when its batch term is not significant (no batch variance left), and is never selected
  otherwise; every decision passes
  the baseline p as re-evaluated in the candidates' PERMANOVA mode, so the gate is re-checked after a
  mode change; the reason in `BATCH_CORRECTION_STATUS.tsv` names the metric used.

- **One pangenome index list for mapping, the launch check and `-resume` (review T15).** Mapping used
  every `.mmi` at any depth while the resume fingerprint stopped three levels down (and the launch
  check looked only at the top folder). All three now use `Provenance.pangenomeIndexes()`; changing,
  adding, removing or renaming an index at any depth reruns host depletion.

- **Low-score rescue survival counts parse strictly (review T13).** A truncated record, missing `+`
  line or sequence/quality length mismatch now stops the task instead of being counted. Names are
  counted with multiplicity and never more often than they were rescued; repeats are reported in
  the new `low_as_duplicate_names` column.

- **Concurrent validation-reference builds cannot clobber each other's downloads (review T09).** Each
  download writes its own temporary file, is checked (gzip, and NCBI's md5checksums.txt where it lists
  the file) and is renamed into place atomically, under a per-genome lock with a re-check inside it.
  Every failed download is listed in `failed_downloads.tsv`, kept with the cached reference.

- **Sample IDs must start with a letter or digit (review T12).** `--help`, `-sample`, `.` or `.hidden`
  were accepted and become file names and command arguments. One rule (`lib/SampleId.groovy`, at most
  128 characters) now applies on both the full and the host-depleted input routes.

- **HUMAnN runs the pinned bowtie2 2.5.5 and DIAMOND 2.1.12 (reviews D07, D10); changes HUMAnN runs only.**
  The bioconda humann 3.9 package ships its own bowtie2 2.2.3 and DIAMOND 2.0.15, which overwrote
  the pinned copies inside humann3_env, so earlier HUMAnN runs used the bundled pair. Found by the
  tool-version check on a public-data run (1 Dec). The pinned pair now comes from a separate
  `humann_aligners_env`, passed to HUMAnN and MetaPhlAn by full path; the check verifies both environments.
- **Nextflow 26.10.7 recommended (review D14).** The integration suite passes under the previous pin and
  26.10.7 (189/189 each) after the FastQC per-sample folder moved to `saveAs`.

- **The HUMAnN-only MetaPhlAn profile uses vJun23_202403 (review D04); changes only HUMAnN runs.**
  `--metaphlan_db_vjun23` on TSCC moves from mpa_vJun23_CHOCOPhlAnSGB_202307 to the 202403 release,
  the same vJun23 generation (HUMAnN 3.9 accepts it) with corrected taxonomy assignments. Main
  taxonomy (vJan26) is unaffected. Fetched 1 Dec 2026, both archives md5-verified; frozen in
  `conf/databases.tsv`.

- **Follow-ups to the round-2 review PRs (#11, #13, #14, #15).** Decontamination stops with a clear
  message when no positive sample is selected, instead of dividing by zero. A broken validation cache
  now says how to recover (remove that `ref-<key>` folder or use a new cache folder). Stale comments
  are corrected (ChocoPhlAn location; an internal PR label). `docs/outputs.md` says that results
  folders from before the results-folder guard must be resumed with a new `--outdir`, and that each
  resume keeps the previous files under `.micoscope-publication/quarantine/`.

- **Bowtie2 2.5.5 in every environment (review D07).** The HUMAnN environment moves from 2.5.4 to
  2.5.5, the version the MetaPhlAn environments already use. Its lockfile was re-solved; HUMAnN 3.9,
  MetaPhlAn 4.1.1, DIAMOND 2.1.12 and samtools/HTSlib 1.25 are unchanged.

- **Each launch keeps its own execution records (review T04).** `trace.txt`, `report.html`,
  `timeline.html`, the DAG, `RUN_REPORT.txt` and the provenance record went to fixed names under
  `pipeline_info/`, so two runs launched from one directory overwrote each other and a finaliser
  could read the other run's trace. They now go to `pipeline_info/<launch_id>/`;
  `pipeline_info/latest` links to the newest launch. Results are unchanged; scripts that read
  `pipeline_info/trace.txt` should read `pipeline_info/latest/trace.txt`.

- **Consensus reports genera that only one profiler named (reviews S29, S07).** Genus consensus
  matches KrakenUniq and MetaPhlAn by exact name, so a renamed or reclassified genus looked like
  disagreement. `CONSENSUS_TAXA/consensus_unmatched_genera.tsv` lists every genus detected under a
  name the other profiler never used, with both prevalences, Bracken reads and share, mean MetaPhlAn
  abundance and a `high_abundance` flag (>= 1% of reads or abundance); `consensus_status.tsv` counts
  them. Two lineages ending in the same genus name no longer overwrite each other's prevalence (the
  union is used). No synonym crosswalk yet; that is for a later version. The route label and the
  integer threshold (ceil(1% of shared samples)) were already in `consensus_status.tsv`; they are now
  tested at 0, 1, 2, 50, 100 and 101 shared samples. Stale "root count" wording corrected.

- **One sequencing file can no longer be listed under two sample IDs (review T02).** Unique IDs were
  enforced, but two IDs pointing at the same file gave two identical profiles (pseudoreplicates).
  Files are compared by identity (real path and inode), so relative/absolute paths, symlinks, R1/R2
  swapped across samples and one file given as both mates are caught; distinct libraries of one
  patient still pass, and a shared CRAM reference is never compared. Both entry routes stop at
  launch; `--allow_shared_inputs true` warns instead, for deliberate technical replicates.

- **Rebuilding a validation reference from its manifest now checks the human genome too (review
  T08).** `--from_manifest` verified every microbial genome's md5 but skipped the human T2T record,
  so a replaced T2T file went unnoticed. The manifest must hold exactly one human record, with the
  accession and source this build uses, and the cached T2T must match its md5, or the rebuild stops
  naming GCF_009914755.1.

- **Samples that enter already host-depleted get the same read-count floor (review T05).** With
  `--skip_host_depletion true` the supplied FASTQs went straight to classification, uncounted, so a
  sample the full route would exclude under `--min_reads_after_depletion` was profiled instead. A new
  task, `countHostDepleted`, counts each FASTQ strictly (complete 4-line records; a truncated or
  malformed file stops the task) and the same floor function now serves both routes. Upstream counts
  are not invented: they stay NA in the QC summary. Results change only for that route with a floor set.

- **Every task runs under `bash -euo pipefail` (review T06).** Nextflow's default (`bash -ue`) stops
  on a failing command but not on a failure inside a pipe, and ten processes did not set pipefail
  themselves. `nextflow.config` now sets the shell for all of them; the places where a nonzero exit
  is legitimate (Bracken's no-call path, `grep -c ... || true`) keep their local handling. HUMAnN
  also checks that its three tables exist and start with a header before the task can succeed.

- **The Bracken table merge rejects duplicated taxa instead of overwriting them (review T10).**
  `scripts/combine_mpa.py` (from KrakenTools) kept only the last count when a taxon appeared twice
  in one report and could print a taxon twice when a file's hierarchy was incomplete. Each input is
  now validated (two columns, a non-negative count, each taxon once) and the output is a flat,
  zero-filled union sorted by lineage, the same whatever the sample or row order. Valid inputs give
  the same counts as before; only the row order of the raw merged table changes.

- **FastQC reports are named and published per sample and stage (review T11).** FastQC named
  each report after its input file, so two samples whose FASTQ files share a name (both
  `R1.fastq.gz`) overwrote each other in `FASTQC/` and could merge in MultiQC. Inputs are now
  linked as `<sample>.<stage>.<R1|R2|reads>.fastq.gz` (stages raw, filtered, after_hg38,
  after_t2t, host_depleted) and published under `FASTQC/<sample>/`. Reports only; no counts change.

- **HUMAnN no longer changes the taxonomy (reviews D05, S28); results change only for HUMAnN runs.**
  `--skip_humann3 false` used to switch the whole run's MetaPhlAn step to the vJun23 database, so
  asking for functional profiles also changed the genus whitelist and every taxonomic table. Now
  the primary profile (vJan26) always feeds consensus and the tables, and a separate MetaPhlAn 4.1.1
  run on `--metaphlan_db_vjun23` makes the profile HUMAnN reads (`METAPHLAN4/humann_profile/`).
  Cost: one extra MetaPhlAn run per gated sample, only with HUMAnN. The MetaPhlAn help-text check
  now captures the full text before matching and stops on an unknown CLI (review T07).

- **The tool is renamed MiCoScope, and the repository moves to `AlexandrovLab/MiCoScope` (review #33).**
  Names only; no run changes. Kept on purpose: the `CMPipelinePatch` field built into the patched ConQuR
  package (renaming it means rebuilding that package), database directories on disk
  (`.../CMPipeline_nextflow/dbs`), the `CMP_*` environment variables and the `cmp_cohort_report.html`
  file name, so existing setups and scripts keep working.

- **Code clean-up for release (reviews #30-#32); no run changes.** Internal audit, decision and plan
  tags are gone from the pipeline code, modules, scripts and lib comments (the rationale stays; the history
  is in this changelog). Personal paths and usernames are gone from scripts and tests: the one-time setup
  jobs take `CMP_OUT_DIR` / `CMP_RUN_DIR`, the env build takes `CONDA_BASE` / `CMP_ENV_STAGE`, and
  `main.sbatch` finds conda itself. `conf/tscc.config` stays the TSCC site profile. Comments that pointed
  at documents outside the repository now point at `docs/`. The September checkpoint run scripts
  (`tests/integration/run_checkpoint*.sbatch`), their fixture, change lists and notes are removed:
  `tests/integration/run_integration.sh` replaced them. Comments inside process scripts changed, so a
  `-resume` across this commit re-runs those tasks.

- **MAG and antiSMASH modules removed (review #35).** `Modules/antismash.nf`, `Modules/run_antismash.nf`,
  `conf/mag.config`, `conf/antismash.config`, `conda_envs/antismash_env.yml`, the nf-core/mag helper jobs
  (`run_mag`, `download_gtdb_checkm2`, `repair_pairs`, `repair_pairs_large`, `run_antismash`) and
  `scripts/repair_pairs.py`, with the unused `--antismash_dir` / `--antismash_env` parameters. `main.nf`
  never called any of them, so no run changes. They remain in git history for a future, tested version.

**Correctness fixes that change results** — read these before comparing against older output.

- **Host depletion now removes PhiX (reviews #47, #37). Results change for libraries with a PhiX
  spike-in.** The T2T index never held PhiX: `scripts/download_references.sh` concatenated a phiX file
  it never downloaded. PhiX reads then reached KrakenUniq as synthetic construct: in CRC50 they were 91%
  of the reads matching UniVec (whole reads, identity 1.000), concentrated in one sequencing centre
  where synthetic construct was ~98.5% of classified reads. The new index `human-T2T-phiX-db.mmi`
  (T2T-CHM13v2.0 + phiX174 NC_001422.1, 26 sequences; self-test 105/105 PhiX tiles map to PhiX) is the
  TSCC `--t2t_phix_db` and is frozen in `conf/databases.tsv`; the download script now fetches PhiX and
  stops if it cannot. The cohort report labels the pass "T2T-CHM13 + PhiX". See
  `docs/host_depletion_references.md`.

- **MetaPhlAn requests 64 GB, doubling on retry, instead of 256 GB (review #29).** Measured peaks:
  19.1 GB with MetaPhlAn 4.1.1 + vJun23, 41.6 GB with 4.2.6 + vJan26 (a 32 GB request was
  out-of-memory). Other high-memory tasks keep 256 GB. Scheduling only; results do not change.

- **Validation flags large Bracken calls with little alignment support (review #3).** New
  `low_support_flag` in the validation stats: "yes" when the Bracken estimate is at least 1,000 reads and
  supporting reads are under 1% of it. A flag only: statuses, masks and counts are unchanged.

- **MetaPhlAn now defaults to the vJan26 database with MetaPhlAn 4.2.6; HUMAnN runs switch to
  vJun23 (review #15). MetaPhlAn profiles change.** On the 10-sample comparison the newer database
  gave the same gate decisions, near-identical richness (median 32.5 vs 33 species) and the same
  consensus overlap with Bracken, at 41.6 GB peak memory (19.1 GB before). HUMAnN 3.9 refuses
  vJan26 profiles, so `--skip_humann3 false` moves MetaPhlAn to `--metaphlan_db_vjun23` and
  MetaPhlAn 4.1.1 automatically (logged at launch). `--metaphlan_index` and `--metaphlan4_env`
  default to `auto`: the index is the single `mpa_*.pkl` in the database directory, and the
  environment follows the database generation, so a run given an older database keeps its
  old behaviour. Explicit values win. New: `--metaphlan_db_vjun23`, `--metaphlan41_env`;
  `conf/databases.tsv` freezes both databases. Resolution lives in `lib/Mpa.groovy`.

- **`--fastp_extra` (default empty, a no-op).** Passes extra fastp flags through for the review #13
  poly-G / low-complexity experiment arms; nothing becomes a default without the comparison.

- **HUMAnN is skipped, with a launch warning, when the MetaPhlAn database is too new for it
  (review #15).** HUMAnN 3.9 only accepts profiles from the v3/vJun23-era MetaPhlAn databases
  (verified: it refuses a vJan26 profile by an explicit version check). Requesting
  `--skip_humann3 false` with a newer `--metaphlan_index` now warns and skips functional
  profiling instead of failing at the HUMAnN stage; the warning names the vJun23 database as
  the way to get functional profiles. With the default `--metaphlan_index auto` this guard does
  not fire: the run switches to vJun23 instead (entry above).

- **Validation reports support-to-estimate ratios (review #3/#16/#17).** `validation_stats.all.tsv` gains
  `support_to_bracken_ratio` and `unique_to_bracken_ratio` (supporting / unique reads over the row's
  Bracken estimate; NA at estimate 0). Reporting only — no status changes. minimap2's alternative-alignment
  cap becomes `--validation_minimap_n` (default 100, unchanged) so the agreed 100/200/500 sweep and the
  95/98/99% identity sweep can run as parameters inside the CRC50 regression.

- **"Microbial" now means bacteria + archaea + fungi + protozoa (review #14/#21; 16 Nov 2026).** The
  MetaPhlAn gate and the QC summary's `bracken_microbial_reads` sum the KrakenUniq clade counts of the
  taxids in `conf/microbial_scope_taxids.tsv` (`--microbial_scope`): mutually non-nested clades matching the
  validation reference's scope, protozoa as a fixed list of protist lineages. The previous rule (root minus
  human minus synthetic construct) still counted other animal and plant reads. And human and synthetic
  construct are now excluded from every analysis table on both entry routes (`prepare_bracken_tables.py`),
  with the per-sample library totals computed after the exclusion; the raw per-sample Bracken reports stay
  published, unfiltered. **Gate decisions, analysis tables and decontam library sizes change**, most for
  cohorts rich in vector or host reads.

- **QC counts duplicate-flagged and QC-failed reads entering the analysis (review #12).** The inclusion
  policy is unchanged — a QC-fail flag on a TCGA read often means only "aligned poorly to the human
  genome", which for a microbial read is expected — but nobody knew the numbers. extractReads now tallies,
  in the same single decode pass (flagstat on the already-teed streams), duplicate (0x400), QC-failed
  (0x200) and both, over the library's primary records and over the extracted reads; the QC summary gains
  six counts and six percentages (85 fields at that point). FASTQ input reads NA. The counts support a later decision
  on exclusion experiments; nothing is excluded now.

- **QC separates Bracken's directly assigned reads from redistributed counts (review #18).** The merged
  tables keep only Bracken's final estimate, which invites reading it as reads that directly matched the
  taxon. New `QC_SUMMARY/bracken_count_components.tsv` reports, per sample and taxon, the directly assigned
  count, the redistributed (added) count, the estimate and the added fraction; the QC summary gains
  `bracken_added_fraction` (species rank, whole sample; column count then: 73). Reporting only: downstream
  analysis still uses the estimates, and nothing is excluded for a high added fraction.

- **FASTQ input also uses the 5-sequence adapter list (`--adapter_trim auto`, 6 Nov 2026).** `auto` scanned
  FASTQ against the 234-sequence list, which made fastp take 6-7 h per sample on a large FASTQ cohort (some
  tasks hit the 2-day limit). The short list found every planted adapter in the synthetic test at 1/38 of the
  time; the full list's extra hits were spurious. `--adapter_trim always` keeps the 234-sequence list.
  **Read counts after fastp can change slightly for FASTQ input.**

- **The MetaPhlAn gate counts microbial reads (decision 1, 27 Oct 2026).** `--consensus_min_reads` was
  compared with the KrakenUniq `root` count, which includes human and *synthetic construct*; in CRC50 the
  latter was 94-99% of it, so vector reads decided which samples reached MetaPhlAn (and HUMAnN). The gate
  now uses root minus human (9606) minus synthetic construct (32630), the QC summary's
  `bracken_microbial_reads`. **Fewer samples may clear the gate**; with fewer than 2 MetaPhlAn samples,
  consensus passes the Bracken tables through.

- **June-Young's known-contaminant list is back, as a flag (`--known_contaminants`, `ref/known_contaminants.tsv`).**
  His decontam script carried 95 species (`blacklist_species`; mostly reagent genera such as *Acinetobacter*,
  *Methylobacterium*, *Sphingomonas*, *Ralstonia*) and used them to label plots. The 24 Sep rewrite of
  `decontamination.R` dropped it. It is restored verbatim and, at species rank, flags listed taxa
  (`known_contaminant`) and reports each sample's share of reads on the list (`pct_known_contaminant`,
  Ludmil's reagent check). It removes nothing; decontam's calls are unchanged.
- **Human and PhiX are removed before decontam again (`--decontam_remove_taxa`).** June-Young's script removed
  *Homo sapiens* and PhiX first (`hardcoded_removal_list`); the 24 Sep rewrite dropped that. Default
  `Homo sapiens;Sinsheimervirus phiX174;synthetic construct` (KrakenUniq's names; genera `Homo` /
  `Sinsheimervirus` at genus rank). *Synthetic construct* was added (Ammal, 26 Oct 2026): consensus already
  drops it, but a Bracken pass-through table carried it into decontam. Exact-name match instead of his
  substring match. **Decontam input, and so its calls, can change.**

- **Validation reference is ANI-curated; new `validated_group` status (decision 36).** Genomes RefSeq filed
  under the wrong species move to the species they belong to (4 *Fusobacterium* "nucleatum" genomes are
  *animalis*/*vincentii*; 4 *Bacteroides* and 4 *Escherichia* `sp.` genomes are named species). Species
  whose anchors meet at 92% ANI form a fallback group (*F. nucleatum* group: *nucleatum*, *animalis*,
  *polymorphum*, *vincentii*, *hwasookii*, *canifelinum*). A cell that is `insufficient` only because its
  reads are shared, and whose group validates, is `validated_group` (count kept). The unnamed 18-genome
  cluster inside *F. nucleatum* stays there. **A new reference is built (cache key v5)**, and validation
  statuses change, mostly for *Fusobacterium*. New stats columns `ani_group`, `group_status`,
  `group_fail_reason`; `validation_mask_report.tsv` gains `n_validated_group`.

- **Reads extracted from BAM/CRAM are adapter-trimmed again (`--adapter_trim auto`).** Since 16 Sep 2026
  `auto` passed no adapter FASTA for them, assuming aligned reads were trimmed. GDC did not trim TCGA, and
  bwa soft-clips adapter read-through, so the extracted reads carried it. `auto` now uses a
  5-sequence Illumina list (`--adapters_core`, `ref/illumina_core_adapters.fna`) for them; FASTQ keeps the
  234-sequence list. Synthetic test: all planted adapters found at 17 s vs 645 s for the full list.
  10-sample CRC50 regression: adapter trimmed from a median 33% of reads (27% by auto-detection alone),
  ~1.6% fewer reads after fastp, ~5 fewer low-level species per sample. The *synthetic construct* share
  did not change (98.5%): it is not adapter read-through. **Read counts after fastp change for BAM/CRAM input.**

- **QC summary: human and synthetic construct reported apart from microbial reads.** New
  `kraken_classified_reads` (the root count the MetaPhlAn gate uses, unchanged), `kraken_human_reads`,
  `kraken_synthetic_reads`, and Bracken species-level `bracken_human_reads`, `bracken_synthetic_reads`,
  `pct_bracken_human`, `pct_bracken_synthetic`. **`bracken_microbial_reads` now excludes human and
  synthetic construct**; before, it was the root count. `low_as_share_of_bracken` now divides by
  `kraken_classified_reads` (same value as before). New `adapter_list`; `adapter_scan_applied` is read from
  fastp's command line, because fastp writes `adapter_cutting` whenever it trims, auto-detection included (0.24 too). The old
  column was therefore wrong for BAM/CRAM input: `true` meant "auto-detection trimmed something".

- **Tool update (2026-10-26):** minimap2 2.28 → 2.31, samtools → 1.24, fastp 0.24.0 → 1.3.7, Bracken 2.9 →
  3.1p1, bowtie2 (MetaPhlAn env) → 2.5.5; the Kraken/Bracken env is reduced to the tools the task runs.
  These are the versions pksProfiler validated. **fastp 1.x can change read counts** (poly-G trimming and
  adapter matching). The R/ConQuR/decontam stack, MetaPhlAn 4.1.1 + its database, HUMAnN, skani and the
  KrakenUniq database stay frozen, with reasons in `docs/tool_versions.md`.

- **Bracken now uses each sample's read length (`--bracken_read_length auto`, new default).** Bracken
  re-estimates species abundance with a k-mer distribution built for one read length. The default was a
  fixed 50, applied to ~150 bp TCGA WGS reads although the database ships 50–300 bp distributions. `auto`
  takes the median read length of the classified reads and the closest available distribution, and writes
  the choice to `<sample>.bracken_read_length.tsv`. **Species-level Bracken results change**; an integer
  restores a fixed length.

- **Bracken failed for every sample since `--bracken_read_length auto` (`1cf242b`).** The
  `kmer_distrib` sed in `Modules/Bracken.nf` had single backslashes before `(`, `)`, `.` and `1`
  inside the Groovy script string. Nextflow's v1 parser (24.10/25.x default) refused to compile
  `main.nf`; the v2 parser (26.04) compiled it but shifted every later interpolation of the Bracken
  script onto the wrong value, so `kreport2mpa.py` was called from the sample name and every task
  failed. The backslashes are doubled; `tests/test_bracken_read_length.py` now scans every module
  script for invalid Groovy escapes. No run produced results with the broken line.

- **Alignment validation is also run with `--frag=no`.** `alignForValidation` streamed interleaved mates
  into `minimap2 -ax sr` in fragment mode, the same input-route dependence fixed for host depletion.
  Validation calls may change; re-score.

- **Batch correction no longer stops a whole rank when one prevalence bin sits in a single batch
  (audit K04).** `Tune_ConQuR` scored each bin's uncorrected table with `adonis(tab ~ batch)` without
  the single-batch guard it uses for corrected tables, so one batch-confined rare taxon failed the rank
  with "contrasts can be applied only to factors with 2 or more levels" (CRC50 Test 3, genus). The
  pipeline now calls a guarded copy (`guarded_tune_conqur`, `scripts/batch_contract.R`). Such a bin is
  scored on its corrected candidates only. If none can be scored, its taxa stay uncorrected and
  `batch_correction_methods.tsv` records `original_selected`. Runs that completed before are
  unchanged: the six synthetic fixtures that failed now complete, and a passing fixture gives
  byte-identical output. The packaged ConQuR is not modified; the patch stops if the pinned code differs.

- **Host depletion no longer depends on input route or record order (`--host_depletion_frag no`, default).**
  minimap2's `-ax sr` preset pairs adjacent mate-named reads (fragment mode). Reads extracted from a BAM/CRAM
  have mates adjacent, paired FASTQ has all R1 then all R2, so the same reads were depleted differently by
  route. Every host-depletion call now runs with `--frag=no`. Tested on the real GRCh38/T2T indexes: only
  human-like reads changed (BAM-order runs had removed more of them); microbial reads were identical. BAM/CRAM
  cohorts processed before this change should be re-run from host depletion. `--host_depletion_frag auto`
  restores the old behaviour.

- **BAM/CRAM extraction missed low-score mapped reads in `bwa mem -T 0` alignments (Ludmil 1 Oct,
  L8; ported from pksProfiler E1).** GDC aligned TCGA with `bwa mem -T 0`, so microbial reads with a
  chance short human hit were reported mapped (AS < 30) and FLAG 4 extraction never saw them.
  `--extract_low_score_mapped auto|on|off` (new, default `auto`) also extracts primary mapped records
  with `AS:i` < 30; `auto` is on only when the input's `@PG` runs `bwa mem`/`bwa-mem2 mem` with
  `-T` < 30, and off for STAR, minimap2, `bwa aln`, default-`-T` bwa mem and inputs without `@PG`.
  Secondary/supplementary records and records without `AS` are never added. **Results change for
  TCGA GDC BAMs** (more reads reach classification); other inputs, and `off`, extract exactly as
  before. Ten new QC summary columns (48 in all) record the upstream aligner, version and `-T`, the
  mode and why, and the rescued reads extracted / after host depletion / classified; a new
  `lowAsSurvival` task counts the last two by read name. `RUN_REPORT.txt` gains a counts-only
  *LOW-SCORE RESCUE* section. Per-taxon attribution through Bracken is not measured (see
  docs/running/classification.md).

- **Alignment validation judged spread on reads shared with relatives (audit 2026-09-30, V01/V02).**
  The bins test counted every supporting read, including reads tied with another species. For a
  species present at low abundance next to an abundant relative, those shared reads pile into the
  regions the two genomes have in common, so the species failed `bins_ratio` although it was there
  (22 of 42 such cases in a synthetic benchmark on public genomes), while absent relatives could
  validate (18 of 58). Bins and the reads-on-genome gate are now computed on reads unique to the
  species (`--validation_bins_reads unique`, new, default), and `--validation_min_unique_frac` is 0.05
  (was 0.02). Benchmark: minors 29 validated / 4 failed, decoys 1 of 58 validated, uniform species
  129 of 131. `--validation_bins_reads all --validation_min_unique_frac 0.02` restores the old rule.
  New stats columns `bins_reads`, `reads_for_bins`. Identity 0.98 is unchanged: on CRC50 the identity
  failures sat at 4–10 mismatches per 151 bp, validated cells at 0–3.

- **Read extraction was dropping reads and writing sequences into task logs.**
  `extract_reads.nf` called `samtools fastq -N -o FILE`. With `-o`, samtools writes only
  READ1/READ2 to the file and sends **category-0 records** — reads flagged neither READ1 nor
  READ2 — to stdout, which in a Nextflow task is `.command.out`. Those reads were missing
  from the extracted FASTQ, and read sequences were written into every task log. Every
  BAM/CRAM input was affected; pre-extracted FASTQ was not. All categories are now streamed
  into `bgzip`. **Extracted counts can only go up, so any earlier result is a lower bound,
  and existing `work/` directories may contain read sequences.**
- **Duplicate sample IDs passed straight through ingestion.** Two rows with the same
  `patient` value — or IDs differing only by surrounding whitespace, which is stripped —
  collided in `publishDir` and in every merged table, one sample silently overwriting the
  other. Both are now rejected by name, as is a sample sheet with no data rows.
- **`--decontam_min_prevalence` is now 0.05**, matching the published method. It was 0.02.
- **Decontamination is a new implementation** (`scripts/decontamination.R`): blood-derived
  vs solid-tissue normals are distinguished through `--control_role`, contaminants found in
  ≥ `--decontam_min_batches` batches are removed globally rather than zeroed per batch, and
  a taxon that is present but statistically unevaluable is recorded as `unevaluable`, not
  silently as clean. By default (`--decontam_unevaluable_policy skip`) the run continues and the
  across-batch rule decides from the batches that could test it; `error` stops the run instead.
  All-zero samples are kept as evidence of absence (`--decontam_zero_total_policy keep`) unless
  their library was empty.
- **Decontamination from a consensus table could never have run.**
  `consensus_taxa(...).set{}` captured all three process outputs as a multi-channel object,
  so every downstream operator failed. Fixed, and the table is now taken from the channel
  rather than re-read from `publishDir`, which was also a race.

**Boolean flags** — on Nextflow 26, `--flag false` arrives as the String `"false"`, which is
truthy in Groovy, so every boolean passed as `false` would silently have been **on**,
including `--run_decontam false`. Each flag is now resolved once through a single coercion
and rejected outright if it is not a boolean.

**phiX: the "T2T + PhiX" labels were wrong; the index holds no phiX** (port review #19). The second
host-depletion index, `human-GCA-phix-db.mmi` (`--t2t_phix_db`), is T2T-CHM13v2.0 alone: 25 sequences,
the published CHM13v2.0 total to the base (read from the index by pksProfiler, 2026-10-22). In the code,
`scripts/download_references.sh` concatenates `ref/NC_001422.fna` into the index FASTA but never downloads
it, and has no `set -e`. The cohort report said "Removed: T2T + PhiX" and the README "T2T-CHM13+PhiX".
- Labels now say T2T-CHM13; `docs/host_depletion_references.md` documents both indexes, the mechanism, and
  what it means: **phiX spike-in reads are not removed and count in KrakenUniq/Bracken totals and library
  sizes**; viruses are dropped at consensus, so consensus and downstream tables carry no phiX taxon (with
  `--skip_consensus`, the Bracken tables that go on to decontamination do).
- Unchanged on purpose: the index, `--t2t_phix_db`, and the columns `reads_after_t2t_phix` /
  `pct_removed_t2t_phix` (rebuilding mid-cohort would change depletion for samples already run). No
  result changes.

**QC floor: a sample that cannot be assessed is `not_assessable`, never a microbial negative**
(pksProfiler COHORT_CHECKS A3, a proposal there; port review #34). A BAM/CRAM pre-filtered to mapped
reads gives an empty profile that decontam and ConQuR would read as "no microbes" and that would sit in
the low-biomass tail.
- `extractReads` records `input_qc_floor` in `<sample>.extract_counts.tsv`: `unmapped_filtered_upstream`
  when the input's `@PG` chain shows its unmapped reads were removed upstream (`input_unmapped_filter`:
  `samtools view -F 4`, `-f 2`, `-q` > 0, a region; a sambamba filter), `no_unmapped_records` when the
  BAM/CRAM has no FLAG 4 record (the low-score rescue does not lift this), else `pass`.
- `--min_reads_after_depletion` (new, default `0` = off): fewer host-depleted reads than this is
  `below_min_reads_after_depletion`. No calibrated value exists yet, so it is off.
- `--qc_floor_action exclude|flag` (new, default `exclude`): `exclude` stops a not-assessable sample at
  extraction (or before classification, for the depth floor), so it is in no cohort table; `flag` profiles
  it and only marks it.
- QC summary: `terminal_state` `not_assessable_<reason>`, `sample_status` `not_assessable`, new column
  `qc_floor` (column count then: 64). `RUN_REPORT.txt` *SAMPLE OUTCOMES* states the count and that they are not
  negatives; the cohort report adds a *Not assessable* tile.
- **Changes which samples are reported, not any count**: a BAM/CRAM with zero unmapped records, or with
  an upstream unmapped filter in its `@PG`, no longer reaches the cohort tables by default (zero-record
  inputs were already dropped at fastp; filtered inputs with rescued low-AS reads were profiled before).
- The channel helpers live in `lib/QcFloor.groovy`: with them inline, `main.nf`'s entry workflow
  exceeded the 65,535-character string Nextflow 24.10's parser allows. `tests/test_repo_hygiene.py` now
  checks that limit (review #38); the block is at ~64,700 characters, so new workflow logic belongs in `lib/`.

**Input provenance for BAM/CRAM: reference fingerprint and aligner chain** (audit X13, Ludmil E3;
pksProfiler `70cb629`). Nothing recorded which human build each BAM/CRAM was aligned to, or how, so a
results tree mixing TCGA (GDC GRCh38.d1.vd1: hs38d1 decoys, chrEBV, ~200 viral contigs), Mutographs and
Hartwig inputs could not say that their unmapped reads were defined against different contig sets.
- `extractReads` writes `<sample>.input_provenance.tsv` from the header it already reads for the
  low-score rescue decision (`low_score_rescue.py decide --provenance`, `scripts/header_provenance.py`):
  the header is read once per sample.
- Twelve QC summary columns (63 in all): `input_ref_fingerprint` (md5 of ordered `@SQ` SN:LN),
  `input_ref_m5_fingerprint`, `input_ref_contigs`, `input_ref_build`, ALT / decoy / HLA / viral contig
  counts, `input_ref_has_ebv`, `input_pg_chain` (program:version), `input_bwa_options` (letters and
  numbers only, e.g. `-T 0`) and `input_unmapped_filter` (an upstream `samtools view -F 4`-type step).
- `RUN_REPORT.txt` gains a counts-only *INPUT ALIGNMENTS* section (`outputs.input_alignments` in the
  JSON): e.g. "50 input(s): 1 reference fingerprint(s); 1 aligner configuration(s)" and
  "50  bwa 0.7.15-r1140 -T 0".
- Never recorded: the `@PG` CL itself, `@RG` text, read-group/sample barcodes, paths. No result changes;
  `extractReads` re-runs on `-resume` (its script and helper digests changed).

**Database manifest: every run records which database releases it read** (audit X14; pksProfiler
`c08098d`). A path is not a version: the KrakenUniq, MetaPhlAn, HUMAnN and host-index directories could
be rebuilt in place and every run would print the same line.
- `conf/databases.tsv` freezes `hg38_db`, `t2t_phix_db`, `pangenome_db`, `kraken_db`,
  `bracken_kmer_distrib`, `metaphlan_db` and both HUMAnN databases: release label, path, size, file
  count, newest mtime, a `sha256:listing` fingerprint (relative path + size of every file; identical to
  pksProfiler's method and values for the shared KrakenUniq and host-index files) and a key check
  (`sha256:files` of small release-defining files, or `mmi:dictionary` for minimap2 indexes).
- `scripts/database_versions.py` recomputes them at the end of each run for the databases the requested
  stages used; `RUN_REPORT.txt` gains *DATABASE VERSIONS* (release, fingerprint, `frozen` /
  `CHANGED: listing` / `CHANGED: key` / `not_in_manifest` / `unused`) and the JSON record `databases`.
  Reads metadata, a few small key files (largest: the 98 MB MetaPhlAn `.pkl`, 125 MB KrakenUniq
  `taxDB`) and the first kB of each `.mmi`; a few seconds per run. A record, not a gate. No result changes.
- The `t2t_phix_db` row states that the index contains no phiX (see the phiX entry above).

**Per-sample failure policy: every sample ends in one reported state** (audit X05/X06; pksProfiler
`dc5d703`, `e126439`).
- Alignment validation batches only samples that are columns of the species table. Under
  `--sample_failure_strategy ignore`, a sample whose Bracken task failed was batched anyway, the scorer
  exited 1 on it, and the strict validation step ended the run; such a sample is now logged and skipped.
- The QC summary gains `metaphlan_status`, `humann_status` and `terminal_state` (51 in all at that point):
  `completed_profiled` / `completed_no_call` / `completed`, `failed_at_<stage>` or `excluded_<reason>`.
  MetaPhlAn and HUMAnN failures, silent before, are named per sample. `main.nf` passes the requested
  stages (`--stages`), each sample's input type, and which HUMAnN profiles finished.
- `RUN_REPORT.txt` gains a counts-only *SAMPLE OUTCOMES* section (`outputs.sample_outcomes` in the JSON).
- `tests/test_sample_failure_policy.py` discovers every per-sample process from the source (first input
  `tuple val(sampleID)`) and fails if one lacks label `per_sample`, or a cohort step carries it.
- **The default stays `finish`** (conservative; the audit asked for X05 to be fixed before deciding).
  `ignore` is now safe and recommended for cohort-scale runs. No result changes: per-sample outputs and
  cohort tables are unchanged for runs where every sample succeeds; validation batch composition is
  unchanged unless a sample is missing from the species table.

**Tool environment guard and runtime tool versions** (audit K06/K07/X04; ported from pksProfiler
F16, `26e196d`, `2bc7ca9`, `2c0f8c8`). CRC50 attempt 1 (Job 12380606) ran `~/.bashrc`'s
`tools/minimap2` 2.24 in all 50 `mapReads` tasks against a pinned 2.28, and nothing in the run record
said so: `RUN_REPORT.txt` listed what the lockfiles specify.
- `process.beforeScript` puts the conda base `bin` first before activation, so each task's env `bin`
  is first after it, and unsets `LD_LIBRARY_PATH`, `LIBRARY_PATH`, `CPATH`, `PYTHONHOME`, `PERL5LIB`
  and `R_LIBS*` leaked from the launching shell (`PYTHONNOUSERSITE`/`PYTHONPATH` were already set).
- Every process that runs a tool records each tool's version and resolved path from inside the task,
  after activation (`scripts/record_tool_versions.sh`, `lib/ToolVersions.groovy`), into
  `<work dir>/.tool_versions.tsv`, and checks it against the task's own lockfile.
  **`--tool_version_check strict` (new, default)** stops the run (exit 78 -> `terminate`, also under
  `--sample_failure_strategy ignore`) when a tool resolves outside the env, is missing, or is off its
  pin; `warn` records and carries on. A version read is retried (stdout + stderr, timeout, backoff).
- `RUN_REPORT.txt` gains *TOOL VERSIONS (as run)* and *TOOL VERSION MISMATCH*; the JSON record gains
  `environment.tool_versions`. The finaliser also flags tasks that left no record (`MISSING`) and
  binaries that disagree with their env's conda-meta (`INSTALLED_MISMATCH`), and exits 1 on any
  problem in strict mode.
- The finaliser now runs with `LD_LIBRARY_PATH`/`PYTHONPATH`/`PYTHONHOME` dropped (the login
  `LD_LIBRARY_PATH` broke its `import hashlib`), and its exit status is reported instead of ignored.
- `trace.txt` adds `attempt`, `cpus`, `memory` and `workdir`.
- MetaPhlAn's `[DEBUG]` PATH/`which`/`--version` echo is replaced by the record.
- Results are unchanged for a run that already used the pinned tools. **Every task's script changed
  (one added line), so `-resume` across this change re-runs every task**; switching
  `--tool_version_check` also changes the scripts and so re-runs them.

**Reproducibility**
- Runs on Nextflow 24.10.0 **and** 26.04.6; no `NXF_VER` pin. `manifest.nextflowVersion` is
  `>=24.10.0`.
- Every run writes a provenance record and `RUN_REPORT.txt`, stating the commit and whether
  the working tree was dirty.
- `trace`, `report`, `timeline` and `dag` are on by default, under the launch directory.
- Conda environment paths are `${projectDir}`-relative; previously they resolved against the
  launch directory, so any run started outside the repository failed to find every
  environment.

**Reporting**
- MultiQC report, a per-sample QC summary (then 38 fields), and a self-contained cohort report.
  `mapReads` now records read retention at each depletion stage, and `filterReads` keeps the
  fastp JSON it previously produced and discarded.

**Input handling**
- BAM, CRAM and FASTQ input through one sample sheet, with `--input_data_type auto`
  detecting each row independently, so one sheet may mix types.
- CRAM sequence names, lengths and MD5s are checked against the reference FASTA before
  decoding, so a mismatched reference is reported instead of producing garbage reads.
- Single-end and paired-end FASTQ; `fastq_1`/`fastq_2` or `r1`/`r2`, second mate optional.
- `--pangenome_db` is optional, and accepts one `.mmi` or a directory of them.

**Failing early instead of late**
- Every path parameter is resolved and checked before the first task is submitted. A flag
  passed without a value (`--pangenome_db` on its own, which Groovy turns into the Boolean
  `true`) is named as such rather than reaching minimap2 hours later.
- Required databases are checked per stage: GRCh38 and T2T-CHM13 (`--t2t_phix_db`) for host depletion,
  KrakenUniq and MetaPhlAn for classification, both HUMAnN3 databases when it is enabled.

**Speed and cost**
- `--adapter_trim auto|always|never`. `auto` skips the 234-sequence adapter FASTA scan for
  reads extracted from an alignment, which are already trimmed: 2 h 50 m versus 3 m 15 s
  on one aligned CRAM, for zero reads trimmed.
- `-profile tscc` no longer enables pangenome depletion by default.
- Conda environments are cached outside the work directory, so a run no longer rebuilds
  them because it was given a different name.

**Robustness**
- A sample with no reads after filtering is logged and dropped; the run continues. fastp
  exits 0 on empty input while leaving an invalid 0-byte file, which previously failed the
  next step and took the whole run with it.
- HUMAnN3 receives each sample's MetaPhlAn profile as an input instead of reading the
  published output directory while MetaPhlAn was still writing to it.
- `--metaphlan_index` replaces the index name that was hardcoded in two modules.
- The batch-correction environment is built by Nextflow from its lockfile like the others.
  ConQuR (the pinned `ivartb/ConQuR_par` fork) and cqrReg 1.2.1, which no conda channel provides,
  are built from `conda_envs/recipes/` and shipped in `conda_envs/local_channel/`; no pre-built
  prefix is needed. The workflow checks the installed commit against `--conqur_sha` before it starts.
  Their upstream sources and license texts are committed alongside
  (`conda_envs/local_channel/NOTICE.md`). The checkout path may contain only letters, digits and
  `. _ / + -`, since it is written into the lockfile as a `file://` URL.

**Infrastructure**
- Resource ceilings use `process.resourceLimits` rather than a helper function in
  `nextflow.config`, so every configuration file parses under Nextflow 24.10 and 25+.
- `scripts/batch_scripts/main.sbatch` and `resume_main.sbatch` carry Slurm directives
  again, run in the directory they are submitted from, and take the sample sheet as an
  argument. The remaining scripts in that directory are documented in
  `scripts/batch_scripts/README.md`; they are not submittable as they stand.

---
[Back to the README](../README.md)
