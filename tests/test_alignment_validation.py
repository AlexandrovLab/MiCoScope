"""Alignment validation scripts, on tiny synthetic alignments built in code (no real data).

Each scenario is one the 2026-09-23 simulation benchmark showed the scorer must get right.
"""
import csv, gzip, os, shutil, subprocess, sys, tempfile, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S = ROOT / "scripts"
G = 100_000          # synthetic genome length


def sam_line(q, flag, ref, pos, AS=200, NM=0, seq="A" * 100):
    return "\t".join([q, str(flag), ref, str(pos + 1), "60", "100M", "*", "0", "0",
                      seq if not flag & 256 else "*", "*", f"AS:i:{AS}", f"NM:i:{NM}"]) + "\n"


class Scorer(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        with open(f"{self.d}/contigs.tsv", "w") as f:
            f.write("contig\tlabel\taccession\tlength\n")
            for lab in ("Gen_a", "Gen_b", "Gen_c", "Gen_d", "Gen_e", "Esc_coli", "Shi_flex"):
                f.write(f"{lab}|acc_{lab}|c1\t{lab}\tacc_{lab}\t{G}\n")
            f.write(f"Homo_sapiens|hs|chr1\tHomo_sapiens\ths\t1000000\n")
        with open(f"{self.d}/table.tsv", "w") as f:
            f.write("clade_name\tX\n")
            for sp in ("Gen a", "Gen b", "Gen c", "Gen d", "Gen e", "Esc coli", "Shi flex", "Not inref"):
                f.write(f"d__Bacteria|g__{sp.split()[0]}|s__{sp}\t100\n")
        with open(f"{self.d}/groups.tsv", "w") as f:
            f.write("group\tmember\nEscShi\tEsc coli\nEscShi\tShi flex\n")
        lines, n = [], 0
        def read(alns, seq="A" * 100):
            nonlocal n
            n += 1
            for i, (ref, pos, AS, NM) in enumerate(alns):
                lines.append(sam_line(f"r{n}/1", 0 if i == 0 else 256, ref, pos, AS, NM, seq))
        for i in range(60):   # present: spread across Gen_a
            read([("Gen_a|acc_Gen_a|c1", i * 1600, 200, 0)])
        for i in range(60):   # pile-up: all within 300 bp of Gen_b
            read([("Gen_b|acc_Gen_b|c1", 5000 + i * 5, 200, 0)])
        for i in range(60):   # relative: spread, 4% mismatches
            read([("Gen_c|acc_Gen_c|c1", i * 1600, 180, 4)])
        for i in range(60):   # shadow: every read equal-best on Gen_a and Gen_d
            read([("Gen_a|acc_Gen_a|c1", 800 + i * 1600, 200, 0), ("Gen_d|acc_Gen_d|c1", i * 1600, 200, 0)])
        for i in range(10):   # insufficient
            read([("Gen_e|acc_Gen_e|c1", i * 9000, 200, 0)])
        for i in range(60):   # E. coli / Shigella: shared, spread
            read([("Esc_coli|acc_Esc_coli|c1", i * 1600, 200, 0), ("Shi_flex|acc_Shi_flex|c1", i * 1600, 200, 0)])
        lines.append("\t".join(["unm", "4", "*", "0", "0", "*", "*", "0", "0", "A" * 100, "*"]) + "\n")
        with open(f"{self.d}/x.sam", "w") as f:
            f.write("@HD\tVN:1.6\n"); f.writelines(lines)

    def run_score(self, *extra):
        r = subprocess.run([sys.executable, str(S / "validation_score.py"), "--sam", f"{self.d}/x.sam",
                            "--sample", "X", "--contigs", f"{self.d}/contigs.tsv",
                            "--species_table", f"{self.d}/table.tsv", "--out_dir", self.d, *extra],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        return {row["taxon"]: row for row in csv.DictReader(open(f"{self.d}/X.validation_stats.tsv"), delimiter="\t")}

    def test_each_scenario_gets_the_right_status(self):
        rows = self.run_score()
        self.assertEqual(rows["Gen_a"]["status"], "validated")
        self.assertEqual(rows["Gen_b"]["status"], "failed"); self.assertIn("bins_ratio", rows["Gen_b"]["fail_reason"])
        self.assertEqual(rows["Gen_c"]["status"], "failed"); self.assertIn("identity", rows["Gen_c"]["fail_reason"])
        self.assertEqual(rows["Gen_d"]["status"], "failed"); self.assertIn("unique_fraction", rows["Gen_d"]["fail_reason"])
        self.assertEqual(rows["Gen_e"]["status"], "insufficient")
        self.assertEqual(rows["Not_inref"]["status"], "not_in_reference")
        # without grouping, E. coli and Shigella share every read: both fail as shadows
        self.assertEqual(rows["Esc_coli"]["status"], "failed")

    def test_support_ratios_are_reported_never_gating(self):
        """Review #3/#16/#17: supporting and unique reads relative to the Bracken estimate (100 per
        taxon in this fixture). Columns only -- the statuses are asserted unchanged elsewhere."""
        rows = self.run_score()
        # 60 reads of Gen_a's own + 60 tied with the Gen_d shadow = 120 supporting / 100 estimated:
        # the ratio exceeds 1 exactly because a tied read supports both taxa (the plan's warning
        # that summed per-taxon support is not a count of distinct reads).
        self.assertEqual(rows["Gen_a"]["support_to_bracken_ratio"], "1.2000")
        self.assertEqual(rows["Gen_a"]["unique_to_bracken_ratio"], "0.6000")
        self.assertEqual(rows["Gen_d"]["support_to_bracken_ratio"], "0.6000")   # the shadow: all shared
        self.assertEqual(rows["Gen_d"]["unique_to_bracken_ratio"], "0.0000")
        grouped = self.run_score("--groups", f"{self.d}/groups.tsv")
        self.assertEqual(grouped["EscShi"]["support_to_bracken_ratio"], "0.3000")   # 60 / (100 + 100)

    def test_low_support_flag_marks_but_never_changes_a_status(self):
        """Review #3: a big Bracken estimate with few alignments is FLAGGED, and nothing else changes.
        This fixture's estimates are 100 per taxon (below the 1,000 default), so nothing is flagged by
        default; a threshold that flags everything must leave every status and count identical."""
        base = self.run_score()
        self.assertTrue(all(r["low_support_flag"] == "no" for r in base.values()))
        flagged = self.run_score("--low_support_min_estimate", "1", "--low_support_ratio", "1000")
        self.assertTrue(all(r["low_support_flag"] == "yes" for r in flagged.values()))
        for taxon, row in base.items():
            for col in ("status", "fail_reason", "supporting_reads", "unique_reads", "bracken_reads"):
                self.assertEqual(flagged[taxon][col], row[col], f"{taxon} {col} changed by the flag")

    def test_group_scores_members_as_one_taxon(self):
        rows = self.run_score("--groups", f"{self.d}/groups.tsv")
        self.assertIn("EscShi", rows)
        self.assertEqual(rows["EscShi"]["status"], "validated")
        self.assertEqual(rows["EscShi"]["members"], "Esc_coli,Shi_flex")
        self.assertNotIn("Esc_coli", rows)

    def test_export_holds_only_validated_taxa(self):
        self.run_score("--export_reads")
        with gzip.open(f"{self.d}/X.validated_reads.fasta.gz", "rt") as fh:
            taxa = {l.strip().split("taxon=")[1] for l in fh if l.startswith(">")}
        self.assertEqual(taxa, {"Gen_a"})

    def test_batch_stream_matches_single_sample(self):
        single = self.run_score()
        body = [l for l in open(f"{self.d}/x.sam") if not l.startswith("@")]
        with open(f"{self.d}/multi.sam", "w") as f:
            for smp in ("P", "Q"):
                f.writelines(f"{smp}::{l}" for l in body)
        with open(f"{self.d}/table2.tsv", "w") as f:
            rows = open(f"{self.d}/table.tsv").read().splitlines()
            f.write("clade_name\tP\tQ\tZ\n")
            f.writelines(f"{r.split(chr(9))[0]}\t100\t100\t0\n" for r in rows[1:])
        r = subprocess.run([sys.executable, str(S / "validation_score.py"), "--sam", f"{self.d}/multi.sam",
                            "--samples", "P,Q,Z", "--contigs", f"{self.d}/contigs.tsv",
                            "--species_table", f"{self.d}/table2.tsv", "--out_dir", self.d],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        for smp in ("P", "Q"):
            got = {row["taxon"]: row["status"] for row in
                   csv.DictReader(open(f"{self.d}/{smp}.validation_stats.tsv"), delimiter="\t")}
            self.assertEqual(got, {t: v["status"] for t, v in single.items()})
        self.assertTrue(os.path.exists(f"{self.d}/Z.validation_stats.tsv"))   # no reads, still a file

    def test_non_contiguous_samples_are_refused(self):
        body = [l for l in open(f"{self.d}/x.sam") if not l.startswith("@")]
        with open(f"{self.d}/bad.sam", "w") as f:
            f.writelines(f"P::{l}" for l in body[:5]); f.writelines(f"Q::{l}" for l in body[:5])
            f.writelines(f"P::{l}" for l in body[5:10])
        with open(f"{self.d}/table2.tsv", "w") as f:
            f.write("clade_name\tP\tQ\nd__Bacteria|g__Gen|s__Gen a\t1\t1\n")
        r = subprocess.run([sys.executable, str(S / "validation_score.py"), "--sam", f"{self.d}/bad.sam",
                            "--samples", "P,Q", "--contigs", f"{self.d}/contigs.tsv",
                            "--species_table", f"{self.d}/table2.tsv", "--out_dir", self.d],
                           capture_output=True, text=True)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("not contiguous", r.stderr)


class AuditFixes(unittest.TestCase):
    """Audit 2026-09-23: B01 (underscore names), B02 (all-zero sample), B03 (spread shadows)."""

    def test_b01_bracken_underscore_names_match_taxdb(self):
        d = tempfile.mkdtemp()
        with open(f"{d}/taxDB", "w") as f:
            f.write("562\t561\tEscherichia coli\tspecies\n")
        with open(f"{d}/t.tsv", "w") as f:       # kreport2mpa writes s__Escherichia_coli
            f.write("clade_name\tX\nd__B|g__Escherichia|s__Escherichia_coli\t30\n")
        subprocess.run([sys.executable, str(S / "validation_species_list.py"), "--species_table", f"{d}/t.tsv",
                        "--taxdb", f"{d}/taxDB", "--out", f"{d}/o.tsv", "--key_out", f"{d}/k.txt"],
                       check=True, capture_output=True)
        row = next(csv.DictReader(open(f"{d}/o.tsv"), delimiter="\t"))
        self.assertEqual((row["label"], row["species"], row["taxid"]), ("Escherichia_coli", "Escherichia coli", "562"))

    def test_b01_ambiguous_label_gets_no_taxid(self):
        d = tempfile.mkdtemp()
        with open(f"{d}/taxDB", "w") as f:       # two species collide on one label
            f.write("111\t1\tFoo bar\tspecies\n222\t1\tFoo_bar\tspecies\n562\t561\tEscherichia coli\tspecies\n")
        with open(f"{d}/t.tsv", "w") as f:
            f.write("clade_name\tX\nd__B|g__Foo|s__Foo_bar\t30\nd__B|g__Escherichia|s__Escherichia_coli\t30\n")
        subprocess.run([sys.executable, str(S / "validation_species_list.py"), "--species_table", f"{d}/t.tsv",
                        "--taxdb", f"{d}/taxDB", "--out", f"{d}/o.tsv", "--key_out", f"{d}/k.txt"],
                       check=True, capture_output=True)
        rows = {r["label"]: r for r in csv.DictReader(open(f"{d}/o.tsv"), delimiter="\t")}
        self.assertEqual(rows["Foo_bar"]["taxid"], "NA")
        self.assertEqual(rows["Escherichia_coli"]["taxid"], "562")

    def test_b02_all_zero_sample_does_not_abort_the_mask(self):
        d = tempfile.mkdtemp()
        with open(f"{d}/table.tsv", "w") as f:
            f.write("clade_name\tX\tZ\nd__B|g__Gen|s__Gen_a\t10\t0\n")
        with open(f"{d}/X.validation_stats.tsv", "w") as f:
            f.write("sample\ttaxon\tstatus\nX\tGen_a\tvalidated\n")
        with open(f"{d}/Z.validation_stats.tsv", "w") as f:
            f.write("sample\ttaxon\tstatus\n")                    # header only: nothing to score
        r = subprocess.run([sys.executable, str(S / "apply_validation_mask.py"), "--species_table", f"{d}/table.tsv",
                            "--stats", f"{d}/X.validation_stats.tsv", f"{d}/Z.validation_stats.tsv", "--out_dir", d],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        row = next(csv.DictReader(open(f"{d}/validated.species.tsv"), delimiter="\t"))
        self.assertEqual((row["X"], row["Z"]), ("10", "0"))

    def test_b03_shadow_spread_over_many_genomes_fails_not_insufficient(self):
        d = tempfile.mkdtemp()
        with open(f"{d}/contigs.tsv", "w") as f:
            f.write("contig\tlabel\taccession\tlength\n")
            f.write(f"Real_sp|acc_r|c1\tReal_sp\tacc_r\t{G}\n")
            for g in range(60):
                f.write(f"Spa_sp|acc_{g}|c1\tSpa_sp\tacc_{g}\t{G}\n")
        with open(f"{d}/table.tsv", "w") as f:
            f.write("clade_name\tX\nd__B|g__Real|s__Real_sp\t100\nd__B|g__Spa|s__Spa_sp\t100\n")
        with open(f"{d}/x.sam", "w") as f:
            for i in range(200):     # every read equal-best on Real_sp and on one of 60 Spa_sp strains
                f.write(sam_line(f"r{i}", 0, "Real_sp|acc_r|c1", i * 450))
                f.write(sam_line(f"r{i}", 256, f"Spa_sp|acc_{i % 60}|c1", i * 450))
        r = subprocess.run([sys.executable, str(S / "validation_score.py"), "--sam", f"{d}/x.sam", "--sample", "X",
                            "--contigs", f"{d}/contigs.tsv", "--species_table", f"{d}/table.tsv", "--out_dir", d],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        rows = {x["taxon"]: x for x in csv.DictReader(open(f"{d}/X.validation_stats.tsv"), delimiter="\t")}
        self.assertEqual(rows["Spa_sp"]["status"], "failed")                  # was: insufficient
        self.assertIn("unique_fraction", rows["Spa_sp"]["fail_reason"])

    def test_b04_past_snapshot_is_refused_not_mislabelled(self):
        """Decision 26: a past RefSeq month cannot be re-downloaded, so the build must stop."""
        d = tempfile.mkdtemp()
        with open(f"{d}/species.tsv", "w") as f:
            f.write("label\tspecies\ttaxid\n")
        r = subprocess.run([sys.executable, str(S / "build_validation_ref.py"), "--species", f"{d}/species.tsv",
                            "--cache_dir", f"{d}/cache", "--out_dir", d, "--snapshot", "2000-01"],
                           capture_output=True, text=True)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("past RefSeq snapshot cannot be re-downloaded", r.stderr)

    def test_b05_oversized_reference_is_refused_before_download(self):
        d = tempfile.mkdtemp(); cache = f"{d}/cache"; os.makedirs(cache)
        cols = ["assembly_accession", "bioproject", "biosample", "wgs_master", "refseq_category", "taxid",
                "species_taxid", "organism_name", "infraspecific_name", "isolate", "version_status",
                "assembly_level", "release_type", "genome_rep", "seq_rel_date", "asm_name", "asm_submitter",
                "gbrs_paired_asm", "paired_asm_comp", "ftp_path", "excluded_from_refseq",
                "relation_to_type_material", "asm_not_live_date", "assembly_type", "group", "genome_size"]
        for g in ("bacteria", "archaea", "fungi", "protozoa"):   # = build_validation_ref.GROUPS: no network
            with open(f"{cache}/assembly_summary_{g}.txt", "w") as f:
                f.write("#   See ftp://ftp.ncbi.nlm.nih.gov/genomes/README_assembly_summary.txt\n")
                f.write("#" + "\t".join(cols) + "\n")
                if g == "bacteria":
                    row = dict.fromkeys(cols, "na")
                    row.update(assembly_accession="GCF_1.1", taxid="9", species_taxid="9", organism_name="Big one",
                               version_status="latest", assembly_level="Complete Genome",
                               refseq_category="reference genome", genome_size="60000000000",
                               ftp_path="https://example.invalid/GCF_1.1_x")
                    f.write("\t".join(row[c] for c in cols) + "\n")
        with open(f"{d}/species.tsv", "w") as f:
            f.write("label\tspecies\ttaxid\nBig_one\tBig one\t9\n")
        r = subprocess.run([sys.executable, str(S / "build_validation_ref.py"), "--species", f"{d}/species.tsv",
                            "--cache_dir", cache, "--out_dir", d, "--max_ref_gb", "40"],
                           capture_output=True, text=True)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("above --validation_max_ref_gb", r.stderr)
        self.assertFalse(os.listdir(f"{cache}/genomes"))          # nothing was downloaded

    def test_unsupported_is_zeroed_decision_29(self):
        """Bracken >= 25 but < 10 supporting alignments: unsupported, and the mask zeroes it."""
        d = tempfile.mkdtemp()
        labs = {"Few_sp": (100, 3), "None_sp": (100, 0), "Some_sp": (100, 15), "Low_sp": (20, 0)}
        with open(f"{d}/contigs.tsv", "w") as f:
            f.write("contig\tlabel\taccession\tlength\n")
            for lab in labs:
                f.write(f"{lab}|acc_{lab}|c1\t{lab}\tacc_{lab}\t{G}\n")
        with open(f"{d}/table.tsv", "w") as f:
            f.write("clade_name\tX\n")
            for lab, (bracken, _) in labs.items():
                f.write(f"d__B|g__{lab.split('_')[0]}|s__{lab}\t{bracken}\n")
        with open(f"{d}/x.sam", "w") as f:
            for lab, (_, n) in labs.items():
                for i in range(n):
                    f.write(sam_line(f"{lab}_r{i}", 0, f"{lab}|acc_{lab}|c1", i * 5000))
        r = subprocess.run([sys.executable, str(S / "validation_score.py"), "--sam", f"{d}/x.sam", "--sample", "X",
                            "--contigs", f"{d}/contigs.tsv", "--species_table", f"{d}/table.tsv", "--out_dir", d],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        rows = {x["taxon"]: x["status"] for x in csv.DictReader(open(f"{d}/X.validation_stats.tsv"), delimiter="\t")}
        self.assertEqual(rows["Few_sp"], "unsupported")      # 3 of 100
        self.assertEqual(rows["None_sp"], "unsupported")     # 0 of 100: "none of it aligns"
        self.assertEqual(rows["Some_sp"], "insufficient")    # 15: some support, kept
        self.assertEqual(rows["Low_sp"], "insufficient")     # Bracken 20: too few to test, kept
        r = subprocess.run([sys.executable, str(S / "apply_validation_mask.py"), "--species_table", f"{d}/table.tsv",
                            "--stats", f"{d}/X.validation_stats.tsv", "--out_dir", d], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        masked = {x["clade_name"].rsplit("s__", 1)[1]: x["X"]
                  for x in csv.DictReader(open(f"{d}/validated.species.tsv"), delimiter="\t")}
        self.assertEqual((masked["Few_sp"], masked["None_sp"]), ("0", "0"))
        self.assertEqual((masked["Some_sp"], masked["Low_sp"]), ("100", "20"))

    def test_b09_human_row_is_never_scored_or_masked(self):
        """A Homo_sapiens row in a pass-through table: human is only the host competitor."""
        d = tempfile.mkdtemp()
        with open(f"{d}/contigs.tsv", "w") as f:
            f.write("contig\tlabel\taccession\tlength\n")
            f.write(f"Homo_sapiens|hs|chr1\tHomo_sapiens\ths\t{G}\n")
        with open(f"{d}/table.tsv", "w") as f:
            f.write("clade_name\tX\nd__Eukaryota|g__Homo|s__Homo_sapiens\t100\n")
        with open(f"{d}/x.sam", "w") as f:
            for i in range(10):      # few, piled-up reads: would 'fail' if human were scored
                f.write(sam_line(f"r{i}", 0, "Homo_sapiens|hs|chr1", 5000 + i))
        r = subprocess.run([sys.executable, str(S / "validation_score.py"), "--sam", f"{d}/x.sam", "--sample", "X",
                            "--contigs", f"{d}/contigs.tsv", "--species_table", f"{d}/table.tsv", "--out_dir", d],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        rows = {x["taxon"]: x for x in csv.DictReader(open(f"{d}/X.validation_stats.tsv"), delimiter="\t")}
        self.assertEqual(rows["Homo_sapiens"]["status"], "not_in_reference")


class UniqueReadBins(unittest.TestCase):
    """Audit 2026-09-30 V01: a present minor species next to an abundant relative must not fail
    bins because of the reads it shares with that relative (they pile into conserved regions)."""

    def setUp(self):
        self.d = d = tempfile.mkdtemp()
        big = 2_000_000                     # 200 bins of 10 kb, so 60 spread reads do not saturate
        with open(f"{d}/contigs.tsv", "w") as f:
            f.write("contig\tlabel\taccession\tlength\n")
            f.write(f"Maj_sp|acc_maj|c1\tMaj_sp\tacc_maj\t{big}\n")
            f.write(f"Min_sp|acc_min|c1\tMin_sp\tacc_min\t{big}\n")
        with open(f"{d}/table.tsv", "w") as f:
            f.write("clade_name\tX\nd__B|g__Maj|s__Maj_sp\t2000\nd__B|g__Min|s__Min_sp\t660\n")
        self.lines = []
        for i in range(1200):                # the abundant relative: unique, spread
            self.lines.append(sam_line(f"maj{i}", 0, "Maj_sp|acc_maj|c1", (i * 1601) % (big - 200)))
        for i in range(600):                 # conserved region: tied Maj/Min, all inside one 20 kb window
            p = 500_000 + (i * 29) % 19_800
            self.lines.append(sam_line(f"sh{i}", 0, "Maj_sp|acc_maj|c1", p))
            self.lines.append(sam_line(f"sh{i}", 256, "Min_sp|acc_min|c1", p))
        self.minor = [sam_line(f"min{i}", 0, "Min_sp|acc_min|c1", i * 33_000) for i in range(60)]

    def score(self, n_minor=60, *extra):
        with open(f"{self.d}/x.sam", "w") as f:   # the minor species' own reads, spread over its genome
            f.writelines(self.lines + self.minor[:n_minor])
        r = subprocess.run([sys.executable, str(S / "validation_score.py"), "--sam", f"{self.d}/x.sam",
                            "--sample", "X", "--contigs", f"{self.d}/contigs.tsv",
                            "--species_table", f"{self.d}/table.tsv", "--out_dir", self.d, *extra],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        return {row["taxon"]: row for row in csv.DictReader(open(f"{self.d}/X.validation_stats.tsv"), delimiter="\t")}

    def test_minor_species_validates_on_its_unique_reads(self):
        rows = self.score()
        self.assertEqual(rows["Min_sp"]["status"], "validated", rows["Min_sp"])
        self.assertEqual((rows["Min_sp"]["bins_reads"], rows["Min_sp"]["reads_for_bins"]), ("unique", "60"))
        self.assertEqual(rows["Maj_sp"]["status"], "validated")

    def test_all_reads_rule_reproduces_the_false_failure(self):
        row = self.score(60, "--bins_reads", "all", "--min_unique_frac", "0.02")["Min_sp"]
        self.assertEqual(row["status"], "failed", row)
        self.assertIn("bins_ratio", row["fail_reason"])

    def test_too_few_unique_reads_to_judge_spread_is_insufficient(self):
        # 20 unique of 620 reads: ufrac 0.032 passes 0.02, but 20 < --min_support unique reads on the genome
        row = self.score(20, "--min_unique_frac", "0.02")["Min_sp"]
        self.assertEqual(row["status"], "insufficient", row)
        # at the new default 0.05 the same cell is a shadow of its relative
        row = self.score(20)["Min_sp"]
        self.assertEqual(row["status"], "failed", row)
        self.assertIn("unique_fraction", row["fail_reason"])

    def test_wrong_label_with_few_unique_reads_still_fails_identity(self):
        # 2026-09-30 re-score: cells with < --min_support unique reads were marked insufficient before
        # identity was looked at, so 473 wrong-label cells (3-7% divergent) kept their counts.
        self.lines = [l.replace("NM:i:0", "NM:i:6") if "\tMin_sp|" in l else l for l in self.lines]
        self.minor = [l.replace("NM:i:0", "NM:i:6") for l in self.minor]
        row = self.score(20, "--min_unique_frac", "0.02")["Min_sp"]
        self.assertEqual(row["status"], "failed", row)
        self.assertIn("identity", row["fail_reason"])
        self.assertNotIn("bins_ratio", row["fail_reason"])   # spread not judged on 20 unique reads


class Mask(unittest.TestCase):
    def test_only_failed_cells_are_zeroed_and_genus_rolls_up(self):
        d = tempfile.mkdtemp()
        with open(f"{d}/table.tsv", "w") as f:
            f.write("clade_name\tX\tY\n")
            f.write("d__B|g__Gen|s__Gen a\t10\t20\nd__B|g__Gen|s__Gen b\t5\t7\nd__B|g__Oth|s__Oth c\t3\t0\n")
        cols = "sample\ttaxon\tstatus\n"
        open(f"{d}/X.validation_stats.tsv", "w").write(cols + "X\tGen_a\tvalidated\nX\tGen_b\tfailed\nX\tOth_c\tinsufficient\n")
        open(f"{d}/Y.validation_stats.tsv", "w").write(cols + "Y\tGen_a\tfailed\nY\tGen_b\tvalidated\n")
        r = subprocess.run([sys.executable, str(S / "apply_validation_mask.py"), "--species_table", f"{d}/table.tsv",
                            "--stats", f"{d}/X.validation_stats.tsv", f"{d}/Y.validation_stats.tsv", "--out_dir", d],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        sp = {row["clade_name"]: row for row in csv.DictReader(open(f"{d}/validated.species.tsv"), delimiter="\t")}
        self.assertEqual((sp["d__B|g__Gen|s__Gen a"]["X"], sp["d__B|g__Gen|s__Gen a"]["Y"]), ("10", "0"))
        self.assertEqual((sp["d__B|g__Gen|s__Gen b"]["X"], sp["d__B|g__Gen|s__Gen b"]["Y"]), ("0", "7"))
        self.assertEqual(sp["d__B|g__Oth|s__Oth c"]["X"], "3")          # insufficient keeps its count
        ge = {row["clade_name"]: row for row in csv.DictReader(open(f"{d}/validated.genus.tsv"), delimiter="\t")}
        self.assertEqual((ge["d__B|g__Gen"]["X"], ge["d__B|g__Gen"]["Y"]), ("10", "7"))

    def test_missing_sample_stats_is_an_error(self):
        d = tempfile.mkdtemp()
        open(f"{d}/table.tsv", "w").write("clade_name\tX\tY\nd__B|g__Gen|s__Gen a\t1\t1\n")
        open(f"{d}/X.validation_stats.tsv", "w").write("sample\ttaxon\tstatus\nX\tGen_a\tvalidated\n")
        r = subprocess.run([sys.executable, str(S / "apply_validation_mask.py"), "--species_table", f"{d}/table.tsv",
                            "--stats", f"{d}/X.validation_stats.tsv", "--out_dir", d], capture_output=True, text=True)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("no validation stats", r.stderr)


class SpeciesList(unittest.TestCase):
    def test_support_cut_taxid_match_and_empty_list(self):
        d = tempfile.mkdtemp()
        open(f"{d}/taxDB", "w").write("562\t561\tEscherichia coli\tspecies\n851\t848\tFusobacterium nucleatum\tspecies\n")
        open(f"{d}/t.tsv", "w").write("clade_name\tX\tY\n"
                                      "d__B|g__Escherichia|s__Escherichia coli\t30\t0\n"
                                      "d__B|g__Fusobacterium|s__Fusobacterium nucleatum\t10\t20\n"
                                      "d__B|g__Mad|s__Mad eup\t99\t0\n")
        r = subprocess.run([sys.executable, str(S / "validation_species_list.py"), "--species_table", f"{d}/t.tsv",
                            "--taxdb", f"{d}/taxDB", "--out", f"{d}/o.tsv", "--key_out", f"{d}/k.txt"],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        rows = {r["species"]: r for r in csv.DictReader(open(f"{d}/o.tsv"), delimiter="\t")}
        self.assertEqual(set(rows), {"Escherichia coli", "Mad eup"})     # F. nucleatum max 20 < 25
        self.assertEqual(rows["Escherichia coli"]["taxid"], "562")
        self.assertEqual(rows["Mad eup"]["taxid"], "NA")
        self.assertEqual(len(open(f"{d}/k.txt").read().strip()), 16)
        r = subprocess.run([sys.executable, str(S / "validation_species_list.py"), "--species_table", f"{d}/t.tsv",
                            "--taxdb", f"{d}/taxDB", "--min_support", "1000", "--out", f"{d}/o.tsv",
                            "--key_out", f"{d}/k.txt"], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(Path(f"{d}/k.txt").read_text().strip(), "no_candidates")
        with open(f"{d}/o.tsv") as fh:
            self.assertEqual(list(csv.DictReader(fh, delimiter="\t")), [])


class CompareLevels(unittest.TestCase):
    def test_agreement_labels(self):
        d = tempfile.mkdtemp()
        h = "taxon_id\tdetected_batch_count\tdetected_batches\tmin_batches\tfinal_contaminant\n"
        open(f"{d}/s.tsv", "w").write(h + "d__B|g__E|s__E coli\t2\t\t2\tTRUE\nd__B|g__P|s__P m\t0\t\t2\tFALSE\n")
        open(f"{d}/g.tsv", "w").write(h + "d__B|g__E\t2\t\t2\tTRUE\nd__B|g__B\t2\t\t2\tTRUE\n")
        subprocess.run([sys.executable, str(S / "compare_decontam_levels.py"), "--species_final", f"{d}/s.tsv",
                        "--genus_final", f"{d}/g.tsv", "--out", f"{d}/o.tsv"], check=True, capture_output=True)
        got = {r["taxon"]: r["agreement"] for r in csv.DictReader(open(f"{d}/o.tsv"), delimiter="\t")}
        self.assertEqual(got, {"d__B|g__E|s__E coli": "agree", "d__B|g__E": "agree", "d__B|g__B": "genus_only"})


class Wiring(unittest.TestCase):
    def test_module_and_params(self):
        text = (ROOT / "main.nf").read_text()
        self.assertIn("params.run_alignment_validation = false", text)
        self.assertIn("params.validation_min_identity = 0.98", text)
        self.assertIn("include { ALIGNMENT_VALIDATION; compareDecontamLevels }", text)
        self.assertIn("ALIGNMENT_VALIDATION(VALIDATION_TABLE, CLASSIFICATION_READS)", text)
        # Validation feeds the masked species table to species-first decontamination.
        self.assertIn("VALIDATED_SPECIES.set { PRIMARY_SPECIES }", text)
        # The sixth element names the table decontamination received (shown in the cohort report).
        self.assertIn("tuple('species_run', table, meta, library, 'species',", text)
        mod = (ROOT / "Modules" / "alignment_validation.nf").read_text()
        self.assertIn('grep -c "loaded/built the index"', mod)       # one-part index guard
        self.assertIn('storeDir { "${params.validation_cache_dir}/ref-${ref_key}" }', mod)


if __name__ == "__main__":
    unittest.main()


class ManifestRebuild(unittest.TestCase):
    """Review #41: a preserved manifest rebuilds the same reference, bit for bit, offline
    (file:// URLs); missing or changed material stops the rebuild instead of substituting."""

    COLS = ["assembly_accession", "bioproject", "biosample", "wgs_master", "refseq_category", "taxid",
            "species_taxid", "organism_name", "infraspecific_name", "isolate", "version_status",
            "assembly_level", "release_type", "genome_rep", "seq_rel_date", "asm_name", "asm_submitter",
            "gbrs_paired_asm", "paired_asm_comp", "ftp_path", "excluded_from_refseq",
            "relation_to_type_material", "asm_not_live_date", "assembly_type", "group", "genome_size"]

    def setUp(self):
        import gzip as gz, random
        self.d = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.d)
        self.cache = self.d / "cache"
        self.src = self.d / "src"
        rng = random.Random(41)
        rows = []
        for acc, taxid, name in (("GCF_A1.1", "11", "Alpha sp"), ("GCF_B1.1", "22", "Beta sp")):
            asm = self.src / f"{acc}_asm"
            asm.mkdir(parents=True)
            seq = "".join(rng.choice("ACGT") for _ in range(2000))
            with gz.open(asm / f"{acc}_asm_genomic.fna.gz", "wt") as fh:
                fh.write(f">{acc}_c1\n{seq}\n")
            row = dict.fromkeys(self.COLS, "na")
            row.update(assembly_accession=acc, taxid=taxid, species_taxid=taxid, organism_name=name,
                       version_status="latest", assembly_level="Complete Genome",
                       refseq_category="reference genome", genome_size="2000",
                       ftp_path=f"file://{asm}")
            rows.append(row)
        self.cache.mkdir()
        for g in ("bacteria", "archaea", "fungi", "protozoa"):
            with open(self.cache / f"assembly_summary_{g}.txt", "w") as fh:
                fh.write("# header\n#" + "\t".join(self.COLS) + "\n")
                if g == "bacteria":
                    for row in rows:
                        fh.write("\t".join(row[c] for c in self.COLS) + "\n")
        import gzip as gz2
        with gz2.open(self.cache / "T2T-CHM13v2.0.fna.gz", "wt") as fh:
            fh.write(">chrT\n" + "".join(rng.choice("ACGT") for _ in range(500)) + "\n")
        with open(self.d / "species.tsv", "w") as fh:
            fh.write("label\tspecies\ttaxid\nAlpha_sp\tAlpha sp\t11\nBeta_sp\tBeta sp\t22\n")

    def run_build(self, out, *extra):
        return subprocess.run([sys.executable, str(S / "build_validation_ref.py"),
                               "--cache_dir", str(self.cache), "--out_dir", str(self.d / out), *extra],
                              capture_output=True, text=True)

    def build_once(self):
        r = self.run_build("out1", "--species", str(self.d / "species.tsv"))
        self.assertEqual(r.returncode, 0, r.stderr)
        return self.d / "out1" / "validation_reference_manifest.tsv"

    def test_rebuild_is_bit_identical(self):
        manifest = self.build_once()
        r = self.run_build("out2", "--from_manifest", str(manifest))
        self.assertEqual(r.returncode, 0, r.stderr)
        for name in ("validation_reference.fna", "contig_labels.tsv", "validation_reference_manifest.tsv"):
            self.assertEqual((self.d / "out1" / name).read_bytes(), (self.d / "out2" / name).read_bytes(),
                             name)

    def test_changed_genome_content_stops_the_rebuild(self):
        import gzip as gz
        manifest = self.build_once()
        cached = self.cache / "genomes" / "GCF_A1.1_asm_genomic.fna.gz"
        with gz.open(cached, "wt") as fh:                      # valid gzip, different sequence
            fh.write(">GCF_A1.1_c1\n" + "A" * 2000 + "\n")
        r = self.run_build("out3", "--from_manifest", str(manifest))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("md5", r.stderr)
        self.assertIn("GCF_A1.1", r.stderr)

    def test_missing_material_stops_the_rebuild(self):
        manifest = self.build_once()
        (self.cache / "genomes" / "GCF_B1.1_asm_genomic.fna.gz").unlink()
        shutil.rmtree(self.src / "GCF_B1.1_asm")               # gone from the cache AND the source
        r = self.run_build("out4", "--from_manifest", str(manifest))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("could not be downloaded", r.stderr)
        self.assertIn("GCF_B1.1", r.stderr)

    def test_changed_human_reference_stops_the_rebuild(self):
        """Review T08: the cached T2T is replaced by another valid gzip, microbial genomes untouched."""
        import gzip as gz
        manifest = self.build_once()
        with gz.open(self.cache / "T2T-CHM13v2.0.fna.gz", "wt") as fh:
            fh.write(">chrT\n" + "C" * 500 + "\n")
        r = self.run_build("out6", "--from_manifest", str(manifest))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("GCF_009914755.1", r.stderr)
        self.assertIn("md5", r.stderr)

    def test_manifest_without_exactly_one_human_record_stops(self):
        manifest = self.build_once()
        lines = manifest.read_text().splitlines(keepends=True)
        human = [l for l in lines if "\t9606\t" in l]
        self.assertEqual(len(human), 1)
        for name, body in (("none", [l for l in lines if l not in human]), ("two", lines + human)):
            bad = self.d / f"manifest_{name}.tsv"
            bad.write_text("".join(body))
            r = self.run_build(f"out_{name}", "--from_manifest", str(bad))
            self.assertNotEqual(r.returncode, 0, name)
            self.assertIn("human (taxid 9606) records", r.stderr)

    def test_species_and_manifest_are_exclusive(self):
        manifest = self.build_once()
        r = self.run_build("out5", "--species", str(self.d / "species.tsv"),
                           "--from_manifest", str(manifest))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("exactly one of --species or --from_manifest", r.stderr)


class LowSupportFlag(unittest.TestCase):
    """Review #3 acceptance: "a 10,000-read Bracken call with ~20 relevant alignments cannot silently
    remain indistinguishable from a well-supported call". Defaults: estimate >= 1000, ratio < 0.01."""

    def setUp(self):
        sys.path.insert(0, str(S))
        import validation_score
        self.flag = validation_score.low_support_flag

    def test_big_estimate_with_few_alignments_is_flagged(self):
        self.assertEqual(self.flag(10000, 20), "yes")

    def test_big_estimate_that_aligns_is_not_flagged(self):
        self.assertEqual(self.flag(10000, 5000), "no")

    def test_small_estimate_is_not_flagged(self):
        self.assertEqual(self.flag(500, 2), "no")

    def test_zero_estimate_is_na(self):
        self.assertEqual(self.flag(0, 0), "NA")

    def test_boundaries(self):
        self.assertEqual(self.flag(1000, 9), "yes")     # at the estimate floor, ratio 0.009
        self.assertEqual(self.flag(1000, 10), "no")     # ratio exactly 0.01 is not below it
        self.assertEqual(self.flag(999, 0), "no")       # just below the estimate floor


class QueryCoverage(unittest.TestCase):
    """Review S02: identity ignores clipped bases; an alignment must cover --min_query_cov of the read."""

    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(S))
        import validation_score
        cls.V = validation_score

    def test_cigar_edge_cases(self):
        V = self.V
        self.assertEqual(V.query_aligned("150M"), 150)
        self.assertEqual(V.query_aligned("60M90S"), 60)
        self.assertEqual(V.query_length("60M90S"), 150)
        self.assertEqual(V.query_aligned("10S50M5I50M35S"), 105)        # insertion is query sequence
        self.assertEqual(V.query_aligned("75M10D75M"), 150)              # deletion is not
        self.assertEqual(V.query_length("20H130M"), 150)                 # hard clip counts as read length
        self.assertAlmostEqual(V.query_coverage("60M90S", 150), 0.4)
        self.assertAlmostEqual(V.query_coverage("148=2X", 150), 1.0)
        self.assertAlmostEqual(V.query_coverage("100M", 150), 100 / 150)  # hard-clipped secondary: primary length
        self.assertTrue(V.query_coverage("*", 0) != V.query_coverage("*", 0))   # unmapped: NaN

    def score(self, records, *extra):
        d = tempfile.mkdtemp()
        with open(f"{d}/contigs.tsv", "w") as f:
            f.write("contig\tlabel\taccession\tlength\n")
            f.write(f"Gen_a|acc_a|c1\tGen_a\tacc_a\t{G}\nHomo_sapiens|hs|chr1\tHomo_sapiens\ths\t1000000\n")
        with open(f"{d}/table.tsv", "w") as f:
            f.write("clade_name\tX\nd__Bacteria|g__Gen|s__Gen a\t100\n")
        with open(f"{d}/x.sam", "w") as f:
            f.write("@HD\tVN:1.6\n")
            for q, flag, ref, pos, cigar, seq, AS, NM in records:
                f.write("\t".join([q, str(flag), ref, str(pos + 1), "60", cigar, "*", "0", "0",
                                   seq, "*", f"AS:i:{AS}", f"NM:i:{NM}"]) + "\n")
        r = subprocess.run([sys.executable, str(S / "validation_score.py"), "--sam", f"{d}/x.sam", "--sample", "X",
                            "--contigs", f"{d}/contigs.tsv", "--species_table", f"{d}/table.tsv", "--out_dir", d,
                            "--min_support", "5", "--min_confirmed", "5", *extra], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        with open(f"{d}/X.validation_stats.tsv") as fh:
            stats = {row["taxon"]: row for row in csv.DictReader(fh, delimiter="\t")}
        with open(f"{d}/X.validation_alignment_qc.tsv") as fh:
            qc = next(csv.DictReader(fh, delimiter="\t"))
        return stats, qc

    def test_partial_local_match_is_not_evidence(self):
        seq = "A" * 150
        full = [(f"f{i}/1", 0, "Gen_a|acc_a|c1", i * 1500, "150M", seq, 290, 2) for i in range(30)]     # 98.7%
        part = [(f"p{i}/1", 0, "Gen_a|acc_a|c1", 50_000 + i * 1500, "60M90S", seq, 120, 0) for i in range(30)]  # 100%, 40%
        stats, qc = self.score(full + part)
        self.assertEqual(int(stats["Gen_a"]["supporting_reads"]), 30)
        self.assertEqual(qc["alignments_rejected_query_cov"], "30")
        self.assertEqual(qc["reads_all_alignments_rejected"], "30")
        self.assertEqual(qc["min_query_cov"], "0.9")
        stats, _ = self.score(full + part, "--min_query_cov", "0")
        self.assertEqual(int(stats["Gen_a"]["supporting_reads"]), 60)     # the old behaviour, for comparison

    def test_human_hits_meet_the_same_rule(self):
        seq = "A" * 150
        # Each read: full-length on Gen_a, and a better-scoring but partial (40%) hit on human.
        recs = []
        for i in range(30):
            recs.append((f"r{i}/1", 0, "Homo_sapiens|hs|chr1", i * 1000, "60M90S", seq, 300, 0))
            recs.append((f"r{i}/1", 256, "Gen_a|acc_a|c1", i * 1500, "150M", "*", 290, 2))
        stats, qc = self.score(recs)
        self.assertEqual(int(stats["Gen_a"]["supporting_reads"]), 30)    # the partial human hit no longer wins
        self.assertEqual(qc["alignments_rejected_query_cov"], "30")
        self.assertEqual(qc["reads_all_alignments_rejected"], "0")


class ConfidenceTables(unittest.TestCase):
    """Reviews S03, S04, S05: estimates kept as provisional; high-confidence and group-resolved tables."""

    def run_mask(self, table, stats, groups=None):
        d = tempfile.mkdtemp()
        open(f"{d}/table.tsv", "w").write(table)
        files = []
        cols = "sample\ttaxon\tstatus\tlow_support_flag\tani_group\tgroup_status\n"
        for sample, rows in stats.items():
            files.append(f"{d}/{sample}.validation_stats.tsv")
            open(files[-1], "w").write(cols + "".join("\t".join([sample, *r]) + "\n" for r in rows))
        extra = []
        if groups:
            open(f"{d}/groups.tsv", "w").write(groups); extra = ["--groups", f"{d}/groups.tsv"]
        r = subprocess.run([sys.executable, str(S / "apply_validation_mask.py"), "--species_table", f"{d}/table.tsv",
                            "--stats", *files, "--out_dir", d, *extra], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        read = lambda name, key: {row[key]: row for row in csv.DictReader(open(f"{d}/{name}"), delimiter="\t")}
        return (read("validated.species.tsv", "clade_name"), read("validated.high_confidence.species.tsv", "clade_name"),
                read("validation_status_summary.tsv", "status"), read("validated.group_resolved.tsv", "group"))

    def test_s03_acceptance_10000_estimated_20_aligned(self):
        # Ludmil's open #3 case: Bracken 10,000, ~20 supporting alignments -> insufficient, low support.
        main, high, summary, _ = self.run_mask(
            "clade_name\tX\nd__B|g__Gen|s__Gen a\t10000\nd__B|g__Gen|s__Gen b\t900\n",
            {"X": [("Gen_a", "insufficient", "yes", "NA", "NA"), ("Gen_b", "validated", "no", "NA", "NA")]})
        self.assertEqual(main["d__B|g__Gen|s__Gen a"]["X"], "10000")    # main table keeps it (provisional, #3 open)
        self.assertEqual(high["d__B|g__Gen|s__Gen a"]["X"], "NA")       # not established, not zero
        self.assertEqual(high["d__B|g__Gen|s__Gen b"]["X"], "900")
        self.assertEqual(summary["insufficient"]["bracken_reads"], "10000")
        self.assertEqual(summary["validated"]["cells"], "1")

    def test_s04_na_versus_zero_and_low_support(self):
        main, high, summary, _ = self.run_mask(
            "clade_name\tX\tY\nd__B|g__Gen|s__Gen a\t50\t0\nd__B|g__Gen|s__Gen b\t5000\t40\nd__B|g__Oth|s__Oth c\t30\t30\n",
            {"X": [("Gen_a", "not_in_reference", "no", "NA", "NA"), ("Gen_b", "validated", "yes", "NA", "NA"),
                   ("Oth_c", "failed", "no", "NA", "NA")],
             "Y": [("Gen_b", "validated", "no", "NA", "NA"), ("Oth_c", "unsupported", "no", "NA", "NA")]})
        self.assertEqual((high["d__B|g__Gen|s__Gen a"]["X"], high["d__B|g__Gen|s__Gen a"]["Y"]), ("NA", "0"))
        self.assertEqual((high["d__B|g__Gen|s__Gen b"]["X"], high["d__B|g__Gen|s__Gen b"]["Y"]), ("NA", "40"))
        self.assertEqual(high["d__B|g__Oth|s__Oth c"]["X"], "NA")          # failed: zeroed in main, NA here
        self.assertEqual(main["d__B|g__Oth|s__Oth c"]["X"], "0")
        self.assertEqual(summary["validated_low_support"]["cells"], "1")
        self.assertEqual(summary["not_in_reference"]["bracken_reads"], "50")

    def test_s05_group_evidence_is_not_a_species_call(self):
        table = ("clade_name\tX\nd__B|g__Fus|s__Fus nuc\t8000\nd__B|g__Fus|s__Fus ani\t1500\nd__B|g__Fus|s__Fus vin\t500\n"
                 "d__B|g__Esc|s__Esc coli\t300\nd__B|g__Shi|s__Shi flex\t100\n")
        stats = {"X": [("Fus_nuc", "validated_group", "no", "FusG", "validated"),
                       ("Fus_ani", "validated_group", "no", "FusG", "validated"),
                       ("Fus_vin", "validated_group", "no", "FusG", "validated"),
                       ("EscShi", "validated", "no", "NA", "NA")]}
        main, high, _, grp = self.run_mask(table, stats, groups="group\tmember\nEscShi\tEsc coli\nEscShi\tShi flex\n")
        for sp in ("s__Fus nuc", "s__Fus ani", "s__Fus vin"):
            self.assertEqual(high[f"d__B|g__Fus|{sp}"]["X"], "NA")          # group-only: no species call
        self.assertEqual(main["d__B|g__Fus|s__Fus nuc"]["X"], "8000")       # provisional estimate kept
        self.assertEqual(grp["FusG"]["X"], "10000")                         # counted once, as the group
        self.assertEqual(grp["FusG"]["spans_genera"], "no")
        self.assertEqual(high["d__B|g__Esc|s__Esc coli"]["X"], "NA")       # predefined pooled group: not a species
        self.assertEqual((grp["EscShi"]["X"], grp["EscShi"]["kind"], grp["EscShi"]["spans_genera"]), ("400", "predefined", "yes"))


class Competitors(unittest.TestCase):
    """Review S01: each scored taxon records the same-genus species it competed against."""

    def test_relatives_in_reference_are_recorded(self):
        d = tempfile.mkdtemp()
        with open(f"{d}/contigs.tsv", "w") as f:
            f.write("contig\tlabel\taccession\tlength\n")
            for lab in ("Fus_nuc", "Fus_ani", "Fus_vin", "Bac_fra"):
                f.write(f"{lab}|acc_{lab}|c1\t{lab}\tacc_{lab}\t{G}\n")
            f.write("Homo_sapiens|hs|chr1\tHomo_sapiens\ths\t1000000\n")
        with open(f"{d}/table.tsv", "w") as f:
            f.write("clade_name\tX\nd__B|g__Fus|s__Fus nuc\t100\nd__B|g__Bac|s__Bac fra\t100\n")
        with open(f"{d}/x.sam", "w") as f:
            f.write("@HD\tVN:1.6\n")
            for i in range(30):
                f.write(sam_line(f"r{i}/1", 0, "Fus_nuc|acc_Fus_nuc|c1", i * 1600))
        r = subprocess.run([sys.executable, str(S / "validation_score.py"), "--sam", f"{d}/x.sam", "--sample", "X",
                            "--contigs", f"{d}/contigs.tsv", "--species_table", f"{d}/table.tsv", "--out_dir", d],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        with open(f"{d}/X.validation_stats.tsv") as fh:
            rows = {row["taxon"]: row for row in csv.DictReader(fh, delimiter="\t")}
        self.assertEqual(rows["Fus_nuc"]["relatives_in_reference"], "Fus_ani,Fus_vin")
        self.assertEqual(rows["Fus_nuc"]["n_relatives_in_reference"], "2")
        self.assertEqual(rows["Bac_fra"]["relatives_in_reference"], "none")
