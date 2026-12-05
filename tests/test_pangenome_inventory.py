"""lib/Provenance.groovy pangenomeIndexes()/pangenome(): one index inventory for mapping, the launch
check and the -resume fingerprint (review T15). Synthetic files only.

Runs the real Groovy class through Nextflow on a temporary tree with indexes at depth 1 and depth 5.
Changing the deep index, adding, deleting or renaming an index must change the fingerprint; an
unrelated file beside the indexes must not. The inventory is sorted and reaches every depth.
"""
import os
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NF_ENV = Path(os.environ.get("NF_ENV", "/nonexistent"))
NEXTFLOW = os.environ.get("NEXTFLOW") or shutil.which("nextflow") or (
    str(NF_ENV / "bin" / "nextflow") if (NF_ENV / "bin" / "nextflow").exists() else None)

# Each step mutates the tree, then prints the fingerprint and the inventory.
GROOVY = r"""
import java.nio.file.*
def root = Paths.get('%(root)s')
def show = { String step ->
    def inv = Provenance.pangenomeIndexes(root).collect { root.relativize(it).toString() }.join(',')
    println "STEP|${step}|${Provenance.pangenome(root)}|${inv}"
}
def deep = root.resolve('a/b/c/d/hap2.mmi')
workflow {
    show('base')
    deep.toFile().text = 'rebuilt index, different size'
    show('deep_changed')
    root.resolve('a/b/c/d/hap3.mmi').toFile().text = 'new'
    show('added')
    Files.delete(root.resolve('a/b/c/d/hap3.mmi'))
    show('removed')
    Files.move(root.resolve('hap1.mmi'), root.resolve('hap0.mmi'))
    show('renamed')
    root.resolve('a/b/c/d/README.txt').toFile().text = 'not an index'
    root.resolve('a/notes.tsv').toFile().text = 'x'
    show('unrelated_added')
    println "FILE|${Provenance.pangenomeIndexes(root.resolve('hap0.mmi')).size()}|${Provenance.pangenome(root.resolve('hap0.mmi'))}"
    println "EMPTY|${Provenance.pangenomeIndexes(Paths.get('%(empty)s')).size()}"
}
"""


@unittest.skipUnless(NEXTFLOW, "nextflow not available")
class PangenomeInventory(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="pangenome_inv_"))
        (cls.tmp / "lib").mkdir()
        shutil.copy(ROOT / "lib" / "Provenance.groovy", cls.tmp / "lib")
        root = cls.tmp / "pangenome"
        (root / "a" / "b" / "c" / "d").mkdir(parents=True)
        (root / "hap1.mmi").write_text("index one")
        (root / "a" / "b" / "c" / "d" / "hap2.mmi").write_text("index two")
        (cls.tmp / "empty").mkdir()
        (cls.tmp / "main.nf").write_text(GROOVY % {"root": root, "empty": cls.tmp / "empty"})
        env = dict(os.environ, NXF_ANSI_LOG="false", NXF_DISABLE_CHECK_LATEST="true")
        if (NF_ENV / "lib" / "jvm").exists():
            env["JAVA_HOME"] = str(NF_ENV / "lib" / "jvm")
        r = subprocess.run([NEXTFLOW, "-q", "run", "main.nf"], cwd=cls.tmp, env=env,
                           capture_output=True, text=True, timeout=600)
        cls.stderr = r.stderr
        cls.steps = {m.group(1): (m.group(2), m.group(3))
                     for m in re.finditer(r"STEP\|([a-z_]+)\|([^|]+)\|([^\n]*)", r.stdout)}
        cls.file = re.search(r"FILE\|(\d+)\|(\S+)", r.stdout)
        cls.empty = re.search(r"EMPTY\|(\d+)", r.stdout)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def fp(self, step):
        self.assertIn(step, self.steps, self.stderr[-2000:])
        return self.steps[step][0]

    def test_inventory_reaches_every_depth_sorted(self):
        self.assertEqual(self.steps["base"][1], "a/b/c/d/hap2.mmi,hap1.mmi", self.stderr[-2000:])

    def test_deep_index_change_invalidates(self):
        self.assertNotEqual(self.fp("base"), self.fp("deep_changed"))

    def test_add_delete_rename_change_the_fingerprint(self):
        self.assertNotEqual(self.fp("deep_changed"), self.fp("added"))
        self.assertEqual(self.fp("deep_changed"), self.fp("removed"))   # back to the same inventory
        self.assertNotEqual(self.fp("removed"), self.fp("renamed"))

    def test_unrelated_files_keep_the_cache(self):
        self.assertEqual(self.fp("renamed"), self.fp("unrelated_added"))

    def test_single_file_and_empty_dir(self):
        self.assertIsNotNone(self.file, self.stderr[-2000:])
        self.assertEqual(self.file.group(1), "1")
        self.assertTrue(self.file.group(2).endswith("/mmi"))
        self.assertEqual(self.empty.group(1), "0")


class Wiring(unittest.TestCase):
    def test_mapping_launch_check_and_fingerprint_share_the_inventory(self):
        main = (ROOT / "main.nf").read_text()
        mapping = (ROOT / "Modules" / "map_reads.nf").read_text()
        self.assertIn("Provenance.pangenomeIndexes(params.pangenome_db)", mapping)
        self.assertNotIn("find \"${params.pangenome_db}\"", mapping)
        self.assertIn("Provenance.pangenomeIndexes(pangenomeIndex)", main)
        self.assertIn("Provenance.pangenome(params.pangenome_db)", main)
        self.assertNotIn("params.t2t_phix_db, params.pangenome_db])", main)
        self.assertNotIn("Files.walk(dir, 3)", (ROOT / "lib" / "Provenance.groovy").read_text()
                         .split("static List<Path> pangenomeIndexes")[1].split("private static")[0])


if __name__ == "__main__":
    unittest.main()
