# Alignment validation (opt-in)

`--run_alignment_validation true` adds a step between consensus and decontamination that asks
whether each taxon's reads actually come from its genome. It catches misassignment that two
agreeing classifiers can share: reads piled on rRNA operons or a plasmid, reads of an absent
relative, and "shadow" species that only share reads with a real one.

**When to turn it on.** For a cohort whose species-level calls you will report or build on,
once the cohort has run through consensus at least once and you know which taxa matter. It is off
by default because it is the most expensive step after host depletion: it downloads and indexes
RefSeq genomes for every species in the table and re-aligns every sample's host-depleted reads.
It needs the full run (`--start_from beginning`, host depletion and classification on), the
Kraken `taxDB` (from `--kraken_db`, or `--validation_taxdb`), and internet on the compute node
unless `--validation_ref` supplies a pre-built reference.

**What changes downstream.** Bracken counts remain the quantity. Validation only sets a count to
0 where the taxon *failed* in that sample, and decontamination then runs twice, on the validated
species table and on its genus roll-up.

1. **Species list.** Species in the table going downstream (consensus, or Bracken when consensus
   passed through) with >= `--validation_min_support` reads in at least one sample, matched to NCBI
   taxids through the Kraken database's own `taxDB`.
2. **Reference**, built once per species list and cached under `--validation_cache_dir`:
   - up to `--validation_max_genomes` (50) RefSeq genomes per species (Complete Genome if any), de-duplicated at
     `--validation_dedup_ani` (99.5%) with skani
   - **ANI-curated per genus** (see *Mislabelled genomes and ANI groups* below): genomes filed under the
     wrong species move to the species they belong to, and close species form fallback groups
   - **human T2T in the same index**, so leftover human reads compete
   - one single-part minimap2 index (the run stops if it would split)
   - every accession and checksum in `validation_reference_manifest.tsv`
   - needs internet on the compute node
3. **Alignment.** Each sample's host-depleted reads, `--validation_batch_size` samples per task in one
   minimap2 stream, so the index loads once per batch.
4. **Status** per sample x species, with every statistic in `06_VALIDATION/validation_stats.all.tsv`.
   `support_to_bracken_ratio` and `unique_to_bracken_ratio` report the supporting and unique reads
   relative to the row's Bracken estimate (review #3/#16/#17): a ratio far below 1 means the estimate
   rests mostly on statistical redistribution rather than aligned reads. Reporting only, never a pass
   criterion, and NA when the estimate is 0; because one read can support several taxa, summed
   per-taxon support must not be read as distinct reads. `low_support_flag` (review #3) is `yes` when
   the Bracken estimate is at least 1,000 reads and `support_to_bracken_ratio` is below 0.01, so a
   10,000-read call backed by about 20 alignments stands out from a well-supported one; `no` otherwise,
   `NA` at estimate 0. It is a **flag, not a filter**: it never changes a status, the mask or any count,
   because what a low ratio means (redistribution, a missing reference genome, or a spurious call) still
   needs reading per case. The thresholds are `validation_score.py` options (`--low_support_min_estimate`,
   `--low_support_ratio`), not pipeline parameters. Statuses:
   - tested in this order: `unsupported` if Bracken gave it at least 25 reads but fewer than 10 align to
     it (`--validation_min_confirmed`; the cutoff PRISM uses; the reads are not this species');
     `insufficient` if fewer than 25 supporting reads over all its genomes;
     `failed` if the unique fraction is `< 0.02` (its reads all belong to another species too);
     `insufficient` if fewer than 25 reads land on its best genome (spread thin over many strains);
     `validated` if the 10 kb spread `bins_ratio >= 0.5` and median identity `>= 0.98`; otherwise `failed`,
     with `fail_reason` naming each test
   - `not_in_reference`: no genome in the reference, or Homo_sapiens (never scored)
   - `validated_group`: see below; kept, confirmed at ANI-group level only

**Mislabelled genomes and ANI groups** (decision 36; check of 6 Oct 2026, decided 26 Oct 2026). RefSeq
labels are not always right: 4 of the *Fusobacterium* genomes filed as *F. nucleatum* in the CRC50
reference are *F. animalis* or *F. vincentii* (97-98% median ANI to those species, ~91% to *nucleatum*).
Each real *animalis* read then ties between two labels, so it is not unique, and the species cannot be
validated. In a public-genome simulation (25 held-out genomes) the share of unique reads was 39% for
*F. animalis* and 42% for *F. vincentii* with the filed labels, 85% and 77% after relabelling.

- **Relabel.** Per genus, skani compares every kept genome. A species' *anchor* is the >= 95%
  (`--validation_anchor_ani`) cluster of its own genomes that holds its first (RefSeq reference) genome. A
  genome moves to another named species when its median ANI to that anchor is >= 95% and beats its filed
  species by >= 1.0 (`--validation_relabel_margin`). Within 1.0 of two species it is dropped. Unnamed
  `sp.` species give genomes but never receive them, and an anchor's first genome never moves. Genomes that
  match no anchor (`divergent`) stay under their filed species: the 18-genome unnamed genomospecies inside
  RefSeq's *F. nucleatum* stays there, because KrakenUniq/Bracken can only call its reads *F. nucleatum*.
  Every decision is in `validation_reference_manifest.tsv` (`filed_label`, `ani_action`, scores).
- **Groups.** Species whose anchors meet at >= 92% (`--validation_group_ani`; 0 turns groups off) form one
  ANI group, named after the member with the lowest NCBI taxid. For *Fusobacterium* that is
  `Fusobacterium_nucleatum_group`: *nucleatum*, *animalis*, *polymorphum*, *vincentii*, *hwasookii* and
  *canifelinum* (93% would leave *polymorphum* out). In the simulation >= 97% of reads were unique at
  group level for every species.
- **Group-level fallback.** A cell whose species-level score is `insufficient` only because too few of its
  reads are unique (`unique_reads_for_bins`), and whose group, scored as one taxon on the same reads, is
  `validated`, becomes `validated_group`: the count is kept and the stats name the group (`ani_group`,
  `group_status`). Identity, spread and depth failures are never rescued. A `failed` cell whose reads are
  all shared (`unique_fraction`, a "shadow" of a relative) is rescued only with
  `--validation_group_rescue_shared true`: by default a shadow stays failed, because the group's reads may
  all belong to the relative.

PRISM, by comparison, takes the NCBI label of each hit as it is and has no group level.
   - pooled over all of a species' genomes: supporting/unique/multi reads, unique fraction, identity;
     best genome only: breadth, bins, `reads_on_best`. `minimap2_count` equals `unique_reads`.
   - E. coli + Shigella are scored as one taxon (`ref/validation_groups.tsv`).
5. **Mask.** Bracken counts stay the quantity. A count is set to 0 **only where the taxon failed or was
   unsupported** in that sample. The masked species table goes to decontamination; genus counts are then
   summed from the surviving species, without a second genus test, and batch correction runs on both ranks.
   (The earlier separate genus decontamination and its `decontam_species_vs_genus.tsv` comparison are not
   run in this version.)

The thresholds come from a simulation benchmark on public genomes (21 CRC-relevant species; reliable from
about 100 read pairs per taxon, zero false calls). **Identity 0.98 is the least certain for real reads**
(about 1% error); check `validation_stats.all.tsv` after the first real run. `--validation_export_reads true`
also writes the reads supporting each validated taxon. Those are sample-derived reads: protected data.

| Parameter | Default | Meaning |
|---|---|---|
| `--run_alignment_validation` | `false` | turn the lane on |
| `--validation_min_support` | `25` | reads on the best genome for a species to be listed, and for a sample x species to be scored at all |
| `--validation_min_bins_ratio` | `0.5` | 10 kb windows hit / windows expected for that many read pairs |
| `--validation_min_identity` | `0.98` | median alignment identity |
| `--validation_min_query_cov` | `0.90` | an alignment counts only if it covers this fraction of the read (aligned M/I/=/X bases over the full read, soft and hard clips included), for microbial and human hits alike. Rejected partial alignments are counted per sample in `per_sample/<sample>.validation_alignment_qc.tsv` (review S02) |
| `--validation_min_unique_frac` | `0.05` | reads unique to the species / all its reads (0.02 until 2026-09-30) |
| `--validation_minimap_n` | `100` | minimap2 `-N`: alternative alignments kept per read. The #16/#17 sweep varies 100/200/500; a cap that is too low can hide that a read also matches another species |
| `--validation_bins_reads` | `unique` | reads the bins test is computed on: `unique` (reads not shared with another species) or `all` (the 2026-09-23 rule). Shared reads pile into regions conserved with an abundant relative and failed truly present minor species (audit 2026-09-30, V01) |
| `--validation_max_genomes` | `50` | RefSeq genomes per species, before de-duplication |
| `--validation_dedup_ani` | `99.5` | skani ANI at which two genomes of a species count as one |
| `--validation_anchor_ani` | `95` | ANI of a species' anchor cluster, and the bar a mislabelled genome must clear to move |
| `--validation_relabel_margin` | `1.0` | how much higher a genome's ANI to its new species must be than to its filed one |
| `--validation_group_ani` | `92` | species whose anchors meet at this ANI form one fallback group; `0` turns groups off |
| `--validation_group_rescue_shared` | `false` | also rescue `unique_fraction` failures (shadows) at group level |
| `--validation_max_missing_frac` | `0.10` | the build fails if more than this fraction of species get no genome |
| `--validation_batch_size` | `20` | samples per alignment task |
| `--validation_groups` | `ref/validation_groups.tsv` | species scored together as one taxon (E. coli + Shigella) |
| `--validation_taxdb` | `<kraken_db>/taxDB` | the NCBI taxonomy used to match names to taxids |
| `--validation_cache_dir` | `.validation_cache/` in the repo, or `$CMP_VALIDATION_CACHE` | where built references are kept and reused |
| `--validation_ref` | none | a pre-built `ref-<key>/` folder from the cache: after checking candidate support, uses the pinned reference without a build |
| `--validation_min_confirmed` | 10 | a species with at least `--validation_min_support` Bracken reads but fewer supporting alignments than this is `unsupported`, and its count is zeroed (decision 29; PRISM's cutoff) |
| `--validation_max_ref_gb` | 40 | refuse a planned reference larger than this many Gb of sequence, checked from RefSeq genome sizes **before** anything is downloaded or indexed |
| `--validation_refseq_snapshot` | the month the run starts | RefSeq snapshot month (`YYYY-MM`), part of the reference's cache key. Within a month the cached reference is reused; a new month builds a fresh, correctly labelled one. A past month is reused only if still cached; otherwise the build stops (pin it with `--validation_ref`) |
| `--validation_export_reads` | `false` | also write each validated taxon's supporting reads (protected data) |

Fractions must be in [0, 1] and counts positive integers; both are checked at launch.

**Outputs**, under `06_VALIDATION/` (`--validation_dir`): `validation_species.tsv` (the species
list), `validation_stats.all.tsv` (every statistic per sample x species), `validation_matrix.tsv`
(the status grid), `validated.species.tsv` and `validated.genus.tsv` (the masked tables that go to
decontamination), `validation_mask_report.tsv` (per species: samples validated, failed and insufficient,
and reads removed; also shown in the cohort report), `decontam_species_vs_genus.tsv`, and `per_sample/` with each batch's statistics
(and `<sample>.validation_alignment_qc.tsv`: alignments rejected for low query coverage).

**Validation is conditional on the candidate panel (review S01).** The reference holds the species
the classifier called (at least `--validation_min_support` Bracken reads in some sample), their genomes
and the human genome. A true source that Bracken did not call, or that is absent from RefSeq, cannot
compete, so its reads can align uniquely to a close relative that is present. Every row of
`validation_stats.all.tsv` lists the same-genus species that were in the reference
(`relatives_in_reference`); a validated species with none had no close competitor in the panel.
Expanding the panel with relatives and decoys independent of Bracken is planned for v1.1.

**What the counts mean (reviews S03-S05).** `validated.species.tsv` keeps Bracken's estimate for every
status except `failed` and `unsupported`: an estimate is provisional, and alignment support does not
validate abundance (a 10,000-read estimate backed by ~20 alignments keeps its 10,000 and is flagged
`low_support_flag=yes`). Three tables sit beside it:
- `validated.high_confidence.species.tsv`: the count only where the species itself validated and is not
  low-support; `NA` where it had reads but no such evidence (group-level only, a predefined group,
  insufficient, not in the reference, failed); `0` only where it had no reads. Treat `NA` as unknown,
  never as absence.
- `validation_status_summary.tsv`: how many sample x species cells, and how many Bracken reads, carry
  each status.
- `validated.group_resolved.tsv`: one row per group (predefined, e.g. E. coli + Shigella, and ANI
  groups), the members' counts summed once where the group validated. Group evidence establishes the
  group, not which member is present; `spans_genera` marks groups such as E. coli + Shigella.
 The
reference itself, with `validation_reference_manifest.tsv`, `missing_species.tsv`, `failed_downloads.tsv`
and `ani_groups.tsv`, is in the cache folder. `ani_groups.tsv` gives, per ANI group, the lowest and highest
ANI between member species and `chained=yes` when two members are joined only through a third (single
linkage: A-B 93%, B-C 94%, A-C 89% is one group at 92%). ANI groups are resolution classes for reads that
species cannot separate; 92% and 95% are working cutoffs, not species boundaries. Before alignment, the pipeline checks that the genome manifest, contig labels and
index dictionary agree. Automatic cache hits require `validation_reference_receipt.json` with
the expected build key, metadata checksums, index size and dictionary checksum. Keep older
references and use `--validation_ref` to select one explicitly. If it predates the receipt, the
pipeline checks its manifests and dictionary and records that the build receipt is unavailable.
The check reads the index dictionary and size. A full payload checksum is a separate integrity check.

If no species reaches the minimum support, reference building and alignment
are skipped. The species counts and sample columns are preserved, and the published
`alignment_validation_status.tsv` and cohort report record the reason.

---
[Back to the README](../../README.md)
