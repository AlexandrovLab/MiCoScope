# Functional profiling (HUMAnN 3)

HUMAnN3 is off by default (`--skip_humann3 true`). When enabled it needs
`--humann3_nucleotide_db` and `--humann3_protein_db`, both checked before the run starts:

**Database compatibility: HUMAnN gets its own MetaPhlAn profile; the taxonomy does not change.**
HUMAnN 3.9 accepts MetaPhlAn profiles only from the v3/vJun23-era databases; it refuses newer ones
outright ("not generated with the database version v3 or vJun23" — verified against a vJan26
profile, Nov 2026). The default MetaPhlAn database is vJan26, so `--skip_humann3 false` adds a
**second, separate MetaPhlAn run on `--metaphlan_db_vjun23` with MetaPhlAn 4.1.1**, on the same
reads, whose profile goes to HUMAnN only (`METAPHLAN4/humann_profile/`). The primary vJan26
profile still feeds consensus, the merged tables and every taxonomic output, so requesting
functional profiles leaves the taxonomy exactly as it is without them (review D05/S28, Dec 2026;
until then the whole run switched to vJun23). The launch log names both
(`MetaPhlAn: mpa_vJan26_… ; HUMAnN profile (separate run, functional profiling only): mpa_vJun23_…`).
The cost is one extra MetaPhlAn run per sample that clears the gate (peak about 19 GB), only when
HUMAnN is on; when `--metaphlan_db` is itself vJun23-era, HUMAnN reuses the primary profile.
`--metaphlan_index` and `--metaphlan4_env` set the primary profile only. Without
`--metaphlan_db_vjun23` (TSCC sets it), or with a database there that HUMAnN cannot read, a HUMAnN
run stops at launch with an error naming the parameter.

```bash
nextflow run main.nf --skip_humann3 false \
  --humann3_nucleotide_db /db/chocophlan --humann3_protein_db /db/uniref
```

**HUMAnN3 runs only on samples that cleared `--consensus_min_reads`**, the same samples
MetaPhlAn ran on, and each is handed its own MetaPhlAn profile, so HUMAnN3 does not recompute
one. Samples below the gate are skipped for functional profiling: HUMAnN3 would find almost no
species for its nucleotide search there and fall back to a translated search of every read, its
slowest mode and the one most exposed to residual human reads. Which samples ran is visible in
the QC summary (`metaphlan_genera` is `NA` for a skipped sample). If no sample cleared the gate,
the run logs a warning and produces no functional profiles. The profile is passed as a
process input rather than read from `RESULTS/METAPHLAN4/`, so the result does not depend
on which task finished first.

---
[Back to the README](../../README.md)
