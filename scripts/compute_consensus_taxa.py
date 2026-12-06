import pandas as pd
import argparse
import matplotlib.pyplot as plt
import seaborn as sns
from adjustText import adjust_text
import sys
from count_tables import read_counts

# Argument parser
parser = argparse.ArgumentParser(
    description="Compute consensus microbial taxa from MetaPhlAn and Bracken outputs, learning from the "
                "samples MetaPhlAn ran on (those that cleared the microbial-read "
                "gate upstream), and generate a visualization."
)

parser.add_argument("--metaphlan", default=None,
                    help="Path to the MetaPhlAn merged abundance table (genus level). Omit when no "
                         "sample cleared --min_reads: MetaPhlAn then never ran, and Bracken passes through.")
parser.add_argument("--bracken_genus", required=True, help="Path to the Bracken genus MPA report.")
parser.add_argument("--bracken_species", required=True, help="Path to the Bracken species MPA report.")
parser.add_argument("--min_reads", type=float, default=100000,
                    help="Reported only (samples_above_min_reads in consensus_status.tsv): the gate itself is "
                         "applied upstream on the KrakenUniq microbial-scope count, and consensus uses every "
                         "sample MetaPhlAn ran on (default: 100000).")
parser.add_argument("--output", required=True, help="Path to save the output visualization (PDF).")
parser.add_argument("--output_common_genus",required=True, help="Path to save filtered common genus report (TXT).")
parser.add_argument("--output_common_species", required=True, help="Path to save filtered common species report (TXT).")
parser.add_argument("--output_library_sizes", default="bracken_library_sizes.tsv",
                    help="Path to save each sample's total Bracken reads (genus and species tables, "
                         "before any consensus filtering). Decontamination uses it to tell a sample "
                         "that is all-zero after filtering from an empty library.")
parser.add_argument("--output_unmatched", default="consensus_unmatched_genera.tsv",
                    help="Genera named by only one profiler among the consensus samples, with prevalence "
                         "and abundance, so a naming difference is not read as disagreement (review S29).")
parser.add_argument("--high_abundance_share", type=float, default=0.01,
                    help="An unmatched genus is flagged high_abundance when it holds at least this share of "
                         "the Bracken genus reads, or this share (x100, %%) of mean MetaPhlAn abundance, in "
                         "the consensus samples (default: 0.01).")
parser.add_argument("--output_status", default="consensus_status.tsv",
                    help="Path to save which path ran (consensus or bracken_passthrough) and why, as counts only.")

args = parser.parse_args()


# Load MetaPhlAn data, if MetaPhlAn ran on any sample at all
if args.metaphlan:
    metaphlan_df = pd.read_csv(args.metaphlan, sep="\t", header=1)
    # Extract genus name from MetaPhlAn clade_name (format: g__GenusName)
    metaphlan_df['genus_name'] = metaphlan_df['clade_name'].astype("string").str.replace(r'^g__', '', regex=True)
    metaphlan_df = metaphlan_df.loc[~metaphlan_df['genus_name'].str.contains('GGB|_unclassified', na=False)]
    metaphlan_df = metaphlan_df.dropna(subset=['genus_name'])
    metaphlan_sample_cols = [c for c in metaphlan_df.columns if c not in ('clade_name', 'genus_name')]
    print(f"MetaPhlAn: {len(metaphlan_df)} genera, {len(metaphlan_sample_cols)} samples")
else:
    metaphlan_df = None
    metaphlan_sample_cols = []
    print("MetaPhlAn: no table (no sample cleared the read threshold)")


# Load Bracken genus data
genus_samples, genus_rows = read_counts(args.bracken_genus, "g")
bracken_genus_df = pd.DataFrame.from_dict(genus_rows, orient="index", columns=genus_samples).rename_axis("clade_name").reset_index()
bracken_genus_df.rename(columns={'#Classification': 'clade_name'}, inplace=True)
bracken_genus_df['clade_name'] = bracken_genus_df['clade_name'].astype("string")
bracken_genus_df = bracken_genus_df[~bracken_genus_df['clade_name'].str.contains(r'Viruses|\|s__', na=False)]
# Exact sample IDs were validated at the count-table boundary.
bracken_sample_cols = [c for c in bracken_genus_df.columns if c != 'clade_name']
bracken_genus_df = bracken_genus_df.dropna(subset=['clade_name'])
# Extract genus name from full taxonomy (d__...|g__GenusName)
bracken_genus_df['genus_name'] = bracken_genus_df['clade_name'].str.extract(r'(?:^|\|)g__([^|]+)$', expand=False)
bracken_genus_df = bracken_genus_df.dropna(subset=['genus_name'])
print(f"Bracken genus: {len(bracken_genus_df)} genera, {len(bracken_sample_cols)} samples")

# Cohort-level eligibility: calculate totals across the merged Bracken genus table,
# then use the same eligible sample set for both Bracken and MetaPhlAn prevalence.
sample_sums = bracken_genus_df[bracken_sample_cols].sum()
samples_above_threshold = sample_sums[sample_sums >= args.min_reads].index.tolist()
print(f"Samples above {args.min_reads:g}-read threshold: {len(samples_above_threshold)}")


# Load Bracken species data
species_samples, species_rows = read_counts(args.bracken_species, "s")
if set(species_samples) != set(genus_samples):
    raise ValueError("Bracken genus/species sample IDs differ")
bracken_species_df = pd.DataFrame.from_dict(species_rows, orient="index", columns=genus_samples).rename_axis("clade_name").reset_index()
bracken_species_df.rename(columns={'#Classification': 'clade_name'}, inplace=True)
bracken_species_df['clade_name'] = bracken_species_df['clade_name'].astype("string")
bracken_species_df = bracken_species_df[~bracken_species_df['clade_name'].str.contains('Viruses', na=False)]
# Do not strip a filename-like suffix from an already canonical sample ID.
bracken_species_df = bracken_species_df.dropna(subset=['clade_name'])
bracken_species_df[['genus_name', 'species_name']] = bracken_species_df['clade_name'].str.extract(
    r'(?:^|\|)g__([^|]+)\|s__([^|]+)$')
# A species with no genus in its lineage cannot join a genus whitelist; it is dropped, and counted.
species_without_genus = int(bracken_species_df['species_name'].isna().sum())
bracken_species_df = bracken_species_df.dropna(subset=['species_name'])

# Per-sample library sizes, from the cleaned Bracken tables BEFORE any consensus filtering.
species_sample_cols = [c for c in bracken_species_df.columns
                       if c not in ('clade_name', 'genus_name', 'species_name')]
genus_totals = bracken_genus_df[bracken_sample_cols].sum()
species_totals = bracken_species_df[species_sample_cols].sum()
pd.DataFrame({
    "sample": bracken_sample_cols,
    "bracken_genus_total": [genus_totals.get(c, 0) for c in bracken_sample_cols],
    "bracken_species_total": [species_totals.get(c, 0) for c in bracken_sample_cols],
}).to_csv(args.output_library_sizes, sep="\t", index=False)
# Calculate proportions independently for each tool using genus_name as key
# Find common samples between MetaPhlAn and Bracken for fair comparison
# Consensus learns from exactly the samples MetaPhlAn ran on. The Bracken module already gated
# them on --consensus_min_reads using the KrakenUniq ROOT count; re-thresholding here on Bracken
# genus totals (a different number) could drop a gated sample and even flip the run to
# pass-through. samples_above_threshold is reported, not used.
common_samples = sorted(set(metaphlan_sample_cols) & set(bracken_sample_cols))
print(f"Common samples for consensus: {len(common_samples)}")

# Consensus is a cohort-level genus filter learned from the samples deep enough for
# MetaPhlAn. With fewer than 2 such samples there is nothing to learn it from, so the
# Bracken tables pass through unfiltered (same cleaning, same file names) and the
# status file records that this happened. Samples below --min_reads never feed the
# consensus; their Bracken counts always go forward, filtered or not.
passthrough = len(common_samples) < 2
if passthrough:
    reason = (f"{len(metaphlan_sample_cols)} sample(s) cleared the MetaPhlAn gate "
              f"(>= {args.min_reads:g} KrakenUniq microbial reads), "
              f"{len(common_samples)} also profiled by MetaPhlAn; consensus needs >= 2")
    print(f"WARNING: consensus skipped, Bracken passed through unfiltered: {reason}")

if not passthrough:
    # Prevalence per genus NAME: the fraction of consensus samples in which any row carrying that
    # name is non-zero. Two lineages can end in the same genus name (homonyms, or one name under two
    # parents across database releases); a per-row dictionary kept only the last row's value (S29).
    def prevalence(df):
        present = df[common_samples].astype(float).gt(0).groupby(df['genus_name']).any()
        return (present.sum(axis=1) / len(common_samples)).to_dict()

    def duplicated_names(df):
        return int(df['genus_name'].duplicated(keep=False).groupby(df['genus_name']).any().sum())

    bracken_props = prevalence(bracken_genus_df)
    metaphlan_props = prevalence(metaphlan_df) if all(s in metaphlan_df.columns for s in common_samples) else {}
    duplicate_names = {"bracken": duplicated_names(bracken_genus_df), "metaphlan": duplicated_names(metaphlan_df)}

    # Build proportions DataFrame
    all_genera = sorted(set(bracken_props.keys()) | set(metaphlan_props.keys()))
    proportions = []
    for genus in all_genera:
        proportions.append([genus, bracken_props.get(genus, 0), metaphlan_props.get(genus, 0)])

    proportions_df = pd.DataFrame(proportions, columns=['genus_name', 'Bracken', 'Metaphlan'])
    common_taxa = proportions_df[(proportions_df['Bracken'] >= 0.01) & (proportions_df['Metaphlan'] >= 0.01)]
    print(f"Total genera assessed: {len(proportions_df)}")
    print(f"Common genera (>=1% prevalence in both): {len(common_taxa)}")

    # Genera named by only one profiler (S29): detected by one, and the other has no detection under
    # that name in the consensus samples. A renamed or reclassified genus shows up here as one
    # bracken_only and one metaphlan_only row instead of silently failing the intersection.
    b_reads = bracken_genus_df[common_samples].astype(float).groupby(bracken_genus_df['genus_name']).sum().sum(axis=1)
    b_share = b_reads / b_reads.sum() if b_reads.sum() > 0 else b_reads * 0
    m_mean = metaphlan_df[common_samples].astype(float).groupby(metaphlan_df['genus_name']).sum().mean(axis=1) \
        if metaphlan_props else pd.Series(dtype=float)
    unmatched = []
    for genus in all_genera:
        pb, pm = bracken_props.get(genus, 0), metaphlan_props.get(genus, 0)
        if (pb > 0) == (pm > 0):
            continue
        reads, share, relab = float(b_reads.get(genus, 0)), float(b_share.get(genus, 0)), float(m_mean.get(genus, 0))
        high = share >= args.high_abundance_share or relab >= 100 * args.high_abundance_share
        unmatched.append([genus, "bracken_only" if pb > 0 else "metaphlan_only", round(pb, 6), round(pm, 6),
                          round(reads), round(share, 6), round(relab, 6), "yes" if high else "no"])
    unmatched_df = pd.DataFrame(unmatched, columns=[
        "genus", "found_in", "prevalence_bracken", "prevalence_metaphlan", "bracken_reads",
        "bracken_read_share", "metaphlan_mean_relab_pct", "high_abundance"])
    unmatched_df = unmatched_df.sort_values(["high_abundance", "bracken_reads", "metaphlan_mean_relab_pct", "genus"],
                                            ascending=[False, False, False, True])
    print(f"Genera named by one profiler only: {len(unmatched_df)} "
          f"({int((unmatched_df['high_abundance'] == 'yes').sum())} high-abundance)")


# Filter all samples based on common genera (retain all samples, not just filtered ones)
if not passthrough:
    common_genera = common_taxa['genus_name'].tolist()
    bracken_genus_df = bracken_genus_df[bracken_genus_df['genus_name'].isin(common_genera)]
    bracken_species_df = bracken_species_df[bracken_species_df['genus_name'].isin(common_genera)]
print(f"Bracken genus rows after filter: {len(bracken_genus_df)}")
print(f"Bracken species rows after filter: {len(bracken_species_df)}")

# Save count-only tables. `genus_name`/`species_name` are helper columns, not samples,
# and the decontamination script treats every column but `clade_name` as a sample.
bracken_genus_output = bracken_genus_df.drop(columns=['genus_name'])
bracken_species_output = bracken_species_df.drop(columns=['genus_name', 'species_name'])
bracken_genus_output.to_csv(args.output_common_genus, sep="\t", index=False)
bracken_species_output.to_csv(args.output_common_species, sep="\t", index=False)

if passthrough:
    unmatched_df = pd.DataFrame(columns=[
        "genus", "found_in", "prevalence_bracken", "prevalence_metaphlan", "bracken_reads",
        "bracken_read_share", "metaphlan_mean_relab_pct", "high_abundance"])
    duplicate_names = {"bracken": "not_applicable", "metaphlan": "not_applicable"}
unmatched_df.to_csv(args.output_unmatched, sep="\t", index=False)

# Counts only -- no sample identifiers, so this is safe to quote in a report.
status = [
    ("mode", "bracken_passthrough" if passthrough else "consensus"),
    ("reason", reason if passthrough else "consensus computed"),
    ("min_reads", f"{args.min_reads:g}"),
    ("samples_in_bracken", len(bracken_sample_cols)),
    ("samples_above_min_reads", len(samples_above_threshold)),
    ("samples_with_metaphlan", len(metaphlan_sample_cols)),
    ("samples_used_for_consensus", len(common_samples)),
    ("min_samples_per_profiler", "not_applicable" if passthrough else (len(common_samples) + 99) // 100),
    ("consensus_eligibility_basis", "samples with a MetaPhlAn profile (Bracken-module gate on the KrakenUniq microbial-scope count)"),
    ("genus_match", "exact genus name (no synonym crosswalk); see consensus_unmatched_genera.tsv"),
    ("unmatched_genera_bracken_only", "not_applicable" if passthrough else int((unmatched_df["found_in"] == "bracken_only").sum())),
    ("unmatched_genera_metaphlan_only", "not_applicable" if passthrough else int((unmatched_df["found_in"] == "metaphlan_only").sum())),
    ("unmatched_genera_high_abundance", "not_applicable" if passthrough else int((unmatched_df["high_abundance"] == "yes").sum())),
    ("duplicate_genus_names_bracken", duplicate_names["bracken"]),
    ("duplicate_genus_names_metaphlan", duplicate_names["metaphlan"]),
    ("genus_rows_out", len(bracken_genus_output)),
    ("species_rows_out", len(bracken_species_output)),
    ("species_result", "nonempty" if bracken_species_output[species_sample_cols].gt(0).any().any() else "valid_empty"),
    ("species_without_genus_dropped", species_without_genus),
    # Review S30: what a call in these tables does and does not establish, next to the tables.
    ("evidence", "Bracken estimates only: no cross-profiler check and no per-taxon alignment check in this table "
                 "(not independently validated)" if passthrough else
                 "genera seen by both profilers in >= min_samples_per_profiler shared profiles (cohort level, not "
                 "per sample); species are Bracken estimates within those genera; no per-taxon alignment check unless "
                 "alignment validation ran (see alignment_validation_status.tsv); not independently validated"),
]
pd.DataFrame(status, columns=["key", "value"]).to_csv(args.output_status, sep="\t", index=False)

if passthrough or proportions_df.empty:
    # Keep the declared PDF output; say plainly why there is no scatter.
    plt.figure(figsize=(6, 6))
    plt.axis('off')
    message = ("Consensus skipped - Bracken passed through unfiltered\n\n" + reason if passthrough
               else "Consensus completed - no genera to plot")
    plt.text(0.5, 0.5, message,
             ha='center', va='center', wrap=True, fontsize=10)
    plt.savefig(args.output)
    sys.exit(0)

# Plot Results
plt.figure(figsize=(6, 6))
sns.scatterplot(data=proportions_df, x='Bracken', y='Metaphlan', s=60, alpha=0.7, color='lightgray', edgecolor='k', linewidth=0.5)
sns.scatterplot(data=common_taxa, x='Bracken', y='Metaphlan', s=60, color='firebrick', edgecolor='k', linewidth=0.5)

texts = [plt.text(row['Bracken'], row['Metaphlan'], row['genus_name'], color='firebrick', fontsize=7)
         for _, row in common_taxa.iterrows()]
adjust_text(texts, arrowprops=dict(arrowstyle="->", color='k', lw=1))

plt.axvline(x=0.01, color='gray', linestyle='--', linewidth=0.7)
plt.axhline(y=0.01, color='gray', linestyle='--', linewidth=0.7)
plt.xlabel('Proportion of samples\n Bracken', fontsize=12)
plt.ylabel('Proportion of samples\n MetaPhlan', fontsize=12)
plt.grid(True, linestyle='--', alpha=0.4)
plt.tight_layout()
plt.savefig(args.output, dpi=300)
plt.show()
