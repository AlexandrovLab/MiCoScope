"""Zero-total samples in decontamination (added 2026-09-23).

decontam::isContaminant() drops every sample with zero total counts. On the balanced CRC run
that removed all three batch-1 normals (none of the 6 consensus genera was present in them)
and with them the batch's controls. These tests pin the fix: all-zero samples are kept as
evidence of absence unless their library was empty upstream.

Static checks only (no R needed); the behavioural test is test_zero_total_behaviour, which
runs the R script when a decontam environment is available and is skipped otherwise.
"""
import csv
from functools import lru_cache
import os, shutil, subprocess, tempfile, unittest, glob
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


NONMICROBIAL = {"homo sapiens", "sinsheimervirus phix174", "synthetic construct"}   # taxids 9606, 10847, 32630


class ZeroTotalWiring(unittest.TestCase):
    def test_nonmicrobial_taxa_removed_by_default(self):
        """Decontam route: a default run removes human, PhiX and synthetic construct before decontam."""
        text = (ROOT / "main.nf").read_text()
        default = text.split('params.decontam_remove_taxa = "', 1)[1].split('"', 1)[0]
        self.assertEqual({x.strip().lower() for x in default.split(";")}, NONMICROBIAL)
        self.assertIn('--remove_taxa "${params.decontam_remove_taxa}"', (ROOT / "Modules" / "decontamination.nf").read_text())

    def test_policy_parameter_defaults_to_keep_and_is_validated(self):
        text = (ROOT / "main.nf").read_text()
        self.assertIn('params.decontam_zero_total_policy = "keep"', text)
        self.assertIn('params.decontam_unevaluable_policy = "skip"', text)
        self.assertIn("--decontam_unevaluable_policy must be one of: skip, error", text)
        self.assertIn("--decontam_zero_total_policy must be one of: keep, drop", text)

    def test_consensus_emits_library_sizes_and_decontam_receives_them(self):
        module = (ROOT / "Modules" / "preprocess_taxa.nf").read_text()
        self.assertIn('path "bracken_library_sizes.tsv"', module)
        self.assertIn("--output_library_sizes bracken_library_sizes.tsv", module)
        self.assertIn("output_library_sizes", (ROOT / "scripts" / "compute_consensus_taxa.py").read_text())
        text = (ROOT / "main.nf").read_text()
        # Decontamination takes library sizes from the prepared Bracken tables.
        self.assertIn("BRACKEN_FILES.map { genus, species, library -> library }.set { DECONTAM_LIBRARY }", text)
        self.assertIn(".combine(DECONTAM_LIBRARY)", text)
        decon = (ROOT / "Modules" / "decontamination.nf").read_text()
        self.assertIn("path(library_sizes, stageAs:", decon)
        self.assertIn('--zero_total_policy "${params.decontam_zero_total_policy}"', decon)

    def test_r_script_uses_per_taxon_test_and_self_checks_it(self):
        r = (ROOT / "scripts" / "decontamination.R").read_text()
        self.assertIn('get0("isContaminantPrevalence", envir = asNamespace("decontam")', r)
        self.assertIn("self-check failed", r)
        self.assertIn("insufficient_library", r)
        self.assertIn("zero_total_input", r)


def _decontam_rscript():
    if os.environ.get("CMP_TEST_RSCRIPT"):
        return os.environ["CMP_TEST_RSCRIPT"]
    for env in glob.glob(str(ROOT / ".conda_cache" / "env-*")):
        if os.path.isdir(os.path.join(env, "lib", "R", "library", "decontam")):
            return os.path.join(env, "bin", "Rscript")
    return shutil.which("Rscript")


@lru_cache(maxsize=1)
def decontam_available():
    executable = _decontam_rscript()
    if not executable:
        return False
    try:
        result = subprocess.run([executable, "--vanilla", "-e",
            'quit(status=if(all(vapply(c("decontam","phyloseq","optparse","digest"), requireNamespace, logical(1), quietly=TRUE))) 0 else 42)'],
            capture_output=True, text=True)
    except FileNotFoundError:
        return False
    if result.returncode == 42:
        return False
    if result.returncode != 0:
        raise RuntimeError(f"R dependency probe failed (exit {result.returncode}): {result.stderr}")
    return True


@unittest.skipUnless(decontam_available(), "R/decontam/phyloseq/optparse/digest test dependencies unavailable")
class ZeroTotalBehaviour(unittest.TestCase):
    """Synthetic 2-batch cohort, 3 tumours + 3 normals each, batch-1 normals all zero."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        S = [f"S{i}" for i in range(1, 13)]
        batch = {s: "batch1" if i < 6 else "batch2" for i, s in enumerate(S)}
        typ = {s: "Tumor" if i % 6 < 3 else "Normal" for i, s in enumerate(S)}
        vals = [[(7 * i + 11 * j) % 50 + 5 for i in range(12)] for j in range(6)]
        with open(f"{self.dir}/otu.tsv", "w") as f:
            f.write("clade_name\t" + "\t".join(S) + "\n")
            for j in range(6):
                row = ["0" if batch[s] == "batch1" and typ[s] == "Normal" else str(vals[j][i])
                       for i, s in enumerate(S)]
                f.write(f"g__G{j}\t" + "\t".join(row) + "\n")
        with open(f"{self.dir}/meta.tsv", "w") as f:
            f.write("patient\tsample_type\tshipment_batch\n")
            for s in S:
                f.write(f"{s}\t{typ[s]}\t{batch[s]}\n")
        def lib(name, sizes):
            with open(f"{self.dir}/{name}", "w") as f:
                f.write("sample\tbracken_genus_total\tbracken_species_total\n")
                for s in S:
                    f.write(f"{s}\t{sizes.get(s, 5000)}\t0\n")
        lib("lib_all.tsv", {})                 # every library comfortably above --min_library
        lib("lib.tsv", {"S4": 0})              # one truly empty library
        lib("lib_shallow.tsv", {"S5": 3})      # one near-empty library (3 reads)

    def tearDown(self):
        shutil.rmtree(self.dir)

    def run_r(self, *extra, rank="genus"):
        cmd = [_decontam_rscript(), str(ROOT / "scripts" / "decontamination.R"),
               "--otu_table", "otu.tsv", "--metadata", "meta.tsv", "--prefix", "t",
               "--start_mode", "decontam", "--environment_spec", str(ROOT / "conda_envs" / "decontam_env.yml"),
               "--nextflow_version", "test", "--taxon_column", "clade_name", "--taxonomic_rank", rank,
               "--sample_id_column", "patient", "--batch_column", "shipment_batch",
               "--type_column", "sample_type", "--control_role", "surrogate_biological",
               "--positive_values", "Tumor", "--control_values", "Normal",
               "--unselected_type_policy", "error", "--threshold", "0.1", "--min_prevalence", "0.05",
               "--min_abundance", "5", "--min_batches", "2", "--min_total_per_batch", "5",
               "--min_positive_per_batch", "1", "--min_control_per_batch", "1", *extra]
        if "--library_table" not in extra and "--allow_unknown_library" not in extra and "--no_lib" not in extra:
            cmd += ["--library_table", "lib_all.tsv"]
        cmd = [c for c in cmd if c != "--no_lib"]
        return subprocess.run(cmd, cwd=self.dir, capture_output=True, text=True)

    def _status(self):
        with open(f"{self.dir}/t.sample_validation.tsv") as fh:
            return {r["sample_id"]: (r["final_status"], r["reason"]) for r in csv.DictReader(fh, delimiter="\t")}

    def test_s16_min_depth_applies_to_every_sample(self):
        """Review S16: S5 (all-zero) and S7 (with detections) both have 20 Bracken reads. --min_library
        excludes only the all-zero one; --min_depth excludes both. Boundary 999/1000/1001 on S8/S9/S10."""
        with open(f"{self.dir}/lib_depth.tsv", "w") as f:
            f.write("sample\tbracken_genus_total\tbracken_species_total\n")
            sizes = {"S5": 20, "S7": 20, "S8": 999, "S9": 1000, "S10": 1001}
            for i in range(1, 13):
                f.write(f"S{i}\t{sizes.get(f'S{i}', 5000)}\t0\n")
        r = self.run_r("--library_table", "lib_depth.tsv")
        self.assertEqual(r.returncode, 0, r.stderr[-800:])
        st = self._status()
        self.assertEqual(st["S5"], ("excluded", "insufficient_library"))
        self.assertEqual(st["S7"][0], "included")                       # the old asymmetry, default off
        for f in [x for x in __import__("os").listdir(self.dir) if x.startswith("t.") or x == "decontamination_plots"]:
            __import__("shutil").rmtree(f"{self.dir}/{f}") if f == "decontamination_plots" or f.endswith("decontam_report") \
                else __import__("os").remove(f"{self.dir}/{f}")
        r = self.run_r("--library_table", "lib_depth.tsv", "--min_depth", "1000", "--min_total_per_batch", "3")
        self.assertEqual(r.returncode, 0, r.stderr[-800:])
        st = self._status()
        self.assertEqual(st["S5"], ("excluded", "insufficient_library"))  # all-zero keeps its reason
        self.assertEqual(st["S7"], ("excluded", "insufficient_depth"))
        self.assertEqual(st["S8"], ("excluded", "insufficient_depth"))     # 999 < 1000
        self.assertEqual(st["S9"][0], "included")                          # 1000 is enough
        self.assertEqual(st["S10"][0], "included")
        self.assertIn("min_depth", open(f"{self.dir}/t.run_manifest.tsv").read())

    def test_s16_min_depth_needs_library_sizes(self):
        r = self.run_r("--no_lib", "--allow_unknown_library", "--min_depth", "1000")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("--min_depth 1000 needs --library_table", r.stderr)

    def test_s14_status_grid_and_s15_fisher_bh(self):
        """Reviews S14/S15: per output taxon x batch test status and the untestable share; Fisher-combined p
        and BH q per taxon, reported only (the call is unchanged)."""
        r = self.run_r()
        self.assertEqual(r.returncode, 0, r.stderr[-800:])
        with open(f"{self.dir}/t.contamination_status.tsv") as fh:
            grid = list(csv.DictReader(fh, delimiter="\t"))
        with open(f"{self.dir}/t.decontam_pkg_decontaminated.csv") as fh:
            kept = [row[0] for row in csv.reader(fh)][1:]
        self.assertEqual([g["clade_name"] for g in grid], kept)          # aligned with the output taxa
        allowed = {"flagged", "evaluated_not_flagged", "unevaluable", "absent", "not_evaluated"}
        self.assertEqual(set(grid[0]) - {"clade_name"}, {"batch1", "batch2"})
        self.assertTrue(all(g[b] in allowed for g in grid for b in ("batch1", "batch2")))
        with open(f"{self.dir}/t.contamination_status_summary.tsv") as fh:
            summ = {row["status"]: row for row in csv.DictReader(fh, delimiter="\t")}
        self.assertEqual(set(summ), allowed)
        self.assertAlmostEqual(sum(float(v["pct_retained_cells"]) for v in summ.values()), 100.0, places=1)
        with open(f"{self.dir}/t.contaminants_final.tsv") as fh:
            fin = list(csv.DictReader(fh, delimiter="\t"))
        for row in fin:
            if row["fisher_p"] not in ("", "NA"):
                self.assertTrue(0 <= float(row["fisher_p"]) <= 1 and float(row["fisher_p"]) <= float(row["bh_q"]) <= 1)
        with open(f"{self.dir}/t.contaminants_by_batch.tsv") as fh:
            by = [x for x in csv.DictReader(fh, delimiter="\t") if x["evaluation_status"] == "evaluated"]
        # Fisher by hand for one taxon tested in every batch
        import math
        t0 = next(t for t in {x["taxon_id"] for x in by} if sum(1 for x in by if x["taxon_id"] == t) == 2)
        ps = [float(x["p"]) for x in by if x["taxon_id"] == t0]
        stat = -2 * sum(math.log(p) for p in ps)
        expected = math.exp(-stat / 2) * (1 + stat / 2)            # chi-square survival, df = 4
        got = float(next(r for r in fin if r["taxon_id"] == t0)["fisher_p"])
        self.assertAlmostEqual(got, expected, places=6)

    def test_taxon_label_with_quotes_survives_decontam(self):
        """CRC50 Test 3 (2026-10-05): phyloseq/decontam returned s__Clostridium_sp._'deep_sea' without its
        quotes and the taxon-set check stopped the run. Batch 2 has no zero sample, so it goes through
        decontam::isContaminant on a phyloseq object."""
        label = "g__G0_sp._'deep_sea'"
        text = open(f"{self.dir}/otu.tsv").read().replace("g__G0\t", label + "\t")
        with open(f"{self.dir}/otu.tsv", "w") as f:
            f.write(text)
        r = self.run_r()
        self.assertEqual(r.returncode, 0, r.stderr[-800:])
        rows = [l.rstrip("\n").split("\t") for l in open(f"{self.dir}/t.contaminants_by_batch.tsv")]
        self.assertIn(label, {row[0] for row in rows[1:]})

    def test_known_contaminant_list_flags_only(self):
        """June-Young's list (ref/known_contaminants.tsv): flagged and shared out per sample, never removed."""
        names = ["Pseudomonas_putida", "Fusobacterium_nucleatum", "Ralstonia pickettii", "Bacteroides_fragilis",
                 "Escherichia_coli", "Shigella_flexneri"]
        text = open(f"{self.dir}/otu.tsv").read()
        for j, n in enumerate(names):
            text = text.replace(f"g__G{j}\t", f"d__Bacteria|g__{n.split()[0].split('_')[0]}|s__{n}\t")
        with open(f"{self.dir}/otu.tsv", "w") as f:
            f.write(text)
        kc = str(ROOT / "ref" / "known_contaminants.tsv")
        r = self.run_r("--known_contaminants", kc, rank="species")
        self.assertEqual(r.returncode, 0, r.stderr[-800:])
        rep = {row["taxon_id"].rsplit("s__", 1)[-1]: row for row in
               csv.DictReader(open(f"{self.dir}/t.filter_report.tsv"), delimiter="\t")}
        flagged = {n for n, row in rep.items() if row["known_contaminant"] == "TRUE"}
        self.assertEqual(flagged, {"Pseudomonas_putida", "Ralstonia pickettii", "Shigella_flexneri"})
        before = {row["taxon_id"] for row in csv.DictReader(open(f"{self.dir}/t.filter_report.tsv"), delimiter="\t")
                  if row["final_action"] != "remove"}
        with open(f"{self.dir}/t.decontam_pkg_decontaminated.csv") as f:
            kept = {row[0] for row in csv.reader(f)} - {"clade_name"}
        self.assertEqual(kept, before)                     # the flag removed nothing on its own
        sv = list(csv.DictReader(open(f"{self.dir}/t.sample_validation.tsv"), delimiter="\t"))
        s7 = next(x for x in sv if x["sample_id"] == "S7")
        self.assertNotEqual(s7["pct_known_contaminant"], "")
        self.assertIn("Known-contaminant list: 95 species; 3 in the input table",
                      open(f"{self.dir}/t.decontamination_summary.txt").read())

    def test_human_and_phix_removed_before_decontam(self):
        """June-Young's hardcoded_removal_list: not microbes, so not evidence either way."""
        names = ["Homo_sapiens", "Sinsheimervirus phiX174", "synthetic_construct", "Bacteroides_fragilis",
                 "Escherichia_coli", "Ralstonia pickettii"]
        with open(f"{self.dir}/otu.tsv") as f:
            text = f.read()
        for j, n in enumerate(names):
            text = text.replace(f"g__G{j}\t", f"d__X|g__{n.replace(' ', '_').split('_')[0]}|s__{n}\t")
        with open(f"{self.dir}/otu.tsv", "w") as f:
            f.write(text)
        r = self.run_r("--remove_taxa", "Homo sapiens;Sinsheimervirus phiX174;synthetic construct", rank="species")
        self.assertEqual(r.returncode, 0, r.stderr[-800:])
        with open(f"{self.dir}/t.filter_report.tsv") as f:
            taxa = {row["taxon_id"] for row in csv.DictReader(f, delimiter="\t")}
        self.assertFalse(any("Homo" in x or "phiX" in x or "synthetic" in x for x in taxa))
        self.assertEqual(len(taxa), 3)
        with open(f"{self.dir}/t.sample_validation.tsv") as f:
            sv = {row["sample_id"]: row for row in csv.DictReader(f, delimiter="\t")}
        self.assertGreater(float(sv["S7"]["reads_removed_pre_decontam"]), 0)
        with open(f"{self.dir}/t.decontamination_summary.txt") as f:
            summary = f.read()
        self.assertIn("Removed before decontam (--remove_taxa): d__X|g__Homo|s__Homo_sapiens", summary)

    def test_nonmicrobial_taxa_absent_from_decontaminated_table(self):
        """With the main.nf default list, the decontaminated table (the scientific matrix) has none of them."""
        names = ["Homo_sapiens", "Sinsheimervirus phiX174", "synthetic_construct", "Bacteroides_fragilis",
                 "Escherichia_coli", "Ralstonia pickettii"]
        with open(f"{self.dir}/otu.tsv") as f:
            text = f.read()
        for j, n in enumerate(names):
            text = text.replace(f"g__G{j}\t", f"d__X|g__{n.replace(' ', '_').split('_')[0]}|s__{n}\t")
        with open(f"{self.dir}/otu.tsv", "w") as f:
            f.write(text)
        default = (ROOT / "main.nf").read_text().split('params.decontam_remove_taxa = "', 1)[1].split('"', 1)[0]
        r = self.run_r("--remove_taxa", default, rank="species")
        self.assertEqual(r.returncode, 0, r.stderr[-800:])
        with open(f"{self.dir}/t.decontam_pkg_decontaminated.csv") as f:
            kept = {row[0] for row in csv.reader(f)} - {"clade_name"}
        last = lambda t: t.rsplit("s__", 1)[-1].replace("_", " ").lower()
        self.assertTrue(kept)
        self.assertFalse({last(t) for t in kept} & NONMICROBIAL, kept)

    def test_human_genus_removed_at_genus_rank(self):
        with open(f"{self.dir}/otu.tsv") as f:
            text = f.read().replace("g__G0\t", "d__X|g__Homo\t")
        with open(f"{self.dir}/otu.tsv", "w") as f:
            f.write(text)
        r = self.run_r("--remove_taxa", "Homo sapiens;Sinsheimervirus phiX174")
        self.assertEqual(r.returncode, 0, r.stderr[-800:])
        with open(f"{self.dir}/t.filter_report.tsv") as f:
            self.assertNotIn("d__X|g__Homo", {row["taxon_id"] for row in csv.DictReader(f, delimiter="\t")})

    def test_known_contaminant_list_not_applied_at_genus_rank(self):
        r = self.run_r("--known_contaminants", str(ROOT / "ref" / "known_contaminants.tsv"))
        self.assertEqual(r.returncode, 0, r.stderr[-800:])
        self.assertIn("Known-contaminant list: not applied (genus rank)",
                      open(f"{self.dir}/t.decontamination_summary.txt").read())

    def test_keep_retains_zero_controls(self):
        r = self.run_r()
        self.assertEqual(r.returncode, 0, r.stderr[-500:])
        summary = open(f"{self.dir}/t.decontamination_summary.txt").read()
        self.assertIn("Selected controls: 6", summary)
        self.assertIn("Eligible batches: 2", summary)

    def test_near_empty_library_is_not_evidence_of_absence(self):
        """A 3-read library can't show presence; below --min_library it's excluded."""
        r = self.run_r("--library_table", "lib_shallow.tsv")
        self.assertEqual(r.returncode, 0, r.stderr[-500:])
        rows = [l.rstrip("\n").split("\t") for l in open(f"{self.dir}/t.sample_validation.tsv")]
        s5 = next(x for x in rows[1:] if x[0] == "S5")
        self.assertEqual(s5[rows[0].index("reason")], "insufficient_library")

    def test_all_zero_after_abundance_filter_gets_the_library_check(self):
        """A tiny library whose reads all fall below --min_abundance is all-zero
        in what the prevalence test sees, so it must face --min_library too."""
        rows = [l.rstrip("\n").split("\t") for l in open(f"{self.dir}/otu.tsv")]
        col = rows[0].index("S10")                           # a batch-2 control
        for r in rows[1:]:
            r[col] = "2"                                     # every count below --min_abundance 5
        with open(f"{self.dir}/otu.tsv", "w") as f:
            f.write("\n".join("\t".join(r) for r in rows) + "\n")
        with open(f"{self.dir}/lib_tiny.tsv", "w") as f:
            f.write("sample\tbracken_genus_total\tbracken_species_total\n")
            for s in [f"S{i}" for i in range(1, 13)]:
                f.write(f"{s}\t{12 if s == 'S10' else 5000}\t0\n")
        r = self.run_r("--library_table", "lib_tiny.tsv")
        self.assertEqual(r.returncode, 0, r.stderr[-500:])
        out = [l.rstrip("\n").split("\t") for l in open(f"{self.dir}/t.sample_validation.tsv")]
        s10 = next(x for x in out[1:] if x[0] == "S10")
        self.assertEqual(s10[out[0].index("reason")], "insufficient_library")

    def test_unknown_library_stops_unless_allowed(self):
        """A zero-total sample with no library size must not be silently kept."""
        r = self.run_r("--no_lib")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("have no library size", r.stderr)
        r = self.run_r("--allow_unknown_library")
        self.assertEqual(r.returncode, 0, r.stderr[-500:])

    def test_raw_taxon_table_is_not_a_library_size_artifact(self):
        r = self.run_r("--library_table", "otu.tsv")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("raw taxon tables are not library sizes", r.stderr)

    def test_contaminants_final_says_whether_a_taxon_was_callable(self):
        """n_evaluable_batches and callable columns."""
        r = self.run_r()
        self.assertEqual(r.returncode, 0, r.stderr[-500:])
        head = open(f"{self.dir}/t.contaminants_final.tsv").readline().rstrip("\n").split("\t")
        self.assertIn("n_evaluable_batches", head)
        self.assertIn("callable", head)

    def test_drop_reproduces_the_old_failure_with_counts(self):
        r = self.run_r("--zero_total_policy", "drop")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("Eligible batches 1 below required 2", r.stderr)
        self.assertIn("3 zero-total sample(s) excluded", r.stderr)

    def add_singleton_taxon(self):
        """A taxon present in exactly one sample of batch 2 (S7): untestable there."""
        with open(f"{self.dir}/otu.tsv", "a") as f:
            f.write("g__Single\t" + "\t".join("40" if i == 6 else "0" for i in range(12)) + "\n")

    def test_unevaluable_taxon_is_recorded_not_fatal(self):
        self.add_singleton_taxon()
        r = self.run_r()
        self.assertEqual(r.returncode, 0, r.stderr[-500:])
        self.assertIn("unevaluable", r.stdout)
        summary = open(f"{self.dir}/t.decontamination_summary.txt").read()
        self.assertRegex(summary, r"Unevaluable taxon/batch pairs \(policy skip\): [1-9]")

    def test_unevaluable_policy_error_keeps_the_strict_behaviour(self):
        self.add_singleton_taxon()
        r = self.run_r("--unevaluable_policy", "error")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("Unevaluable decontam results", r.stderr)

    def test_empty_library_is_the_only_exclusion(self):
        r = self.run_r("--library_table", "lib.tsv")
        self.assertEqual(r.returncode, 0, r.stderr[-500:])
        rows = [l.rstrip("\n").split("\t") for l in open(f"{self.dir}/t.sample_validation.tsv")]
        head = rows[0]
        s4 = next(r for r in rows[1:] if r[0] == "S4")
        s5 = next(r for r in rows[1:] if r[0] == "S5")
        self.assertEqual(s4[head.index("reason")], "insufficient_library")
        self.assertEqual(s5[head.index("final_status")], "included")


if __name__ == "__main__":
    unittest.main()
