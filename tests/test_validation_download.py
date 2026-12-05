"""scripts/build_validation_ref.py fetch(): concurrent builders never read or publish a partial
genome file (review T09). Synthetic data from a local HTTP server; no network.

Two processes request the same genome at once from a server that streams it slowly; a third keeps
reading the destination and must only ever see the complete file. A transfer that is cut off is
retried, a download that does not match the source md5 is never published, and every failure is
recorded for failed_downloads.tsv.
"""
import gzip
import hashlib
import http.server
import multiprocessing as mp
import os
import shutil
import sys
import tempfile
import threading
import time
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import build_validation_ref as bvr  # noqa: E402

PAYLOAD = gzip.compress(b"".join(b">c%d\n%s\n" % (i, b"ACGT" * 2000) for i in range(64)))
MD5 = hashlib.md5(PAYLOAD).hexdigest()
COUNTS = {}   # path -> requests; the server runs in this process, builders in forked ones


class Handler(http.server.BaseHTTPRequestHandler):

    def log_message(self, *a):
        pass

    def do_GET(self):
        COUNTS[self.path] = COUNTS.get(self.path, 0) + 1
        if self.path.endswith("md5checksums.txt"):
            body = f"{MD5}  ./slow.fna.gz\n{MD5}  ./flaky.fna.gz\n".encode()
            self.send_response(200); self.end_headers(); self.wfile.write(body); return
        data = PAYLOAD
        if self.path.endswith("flaky.fna.gz") and COUNTS[self.path] == 1:
            data = PAYLOAD[: len(PAYLOAD) // 3]          # cut off: an invalid gzip stream
        self.send_response(200)
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        step = max(1, len(data) // 20)
        for i in range(0, len(data), step):              # slow: ~1 s for the whole file
            self.wfile.write(data[i:i + step]); self.wfile.flush()
            if self.path.endswith("slow.fna.gz"):
                time.sleep(0.05)


def _builder(url, dest, q):
    q.put(bvr.fetch(url, dest, tries=3, want_md5=MD5, retry_wait=0))


def _watcher(dest, stop, q):
    seen_bad = 0
    while not stop.is_set():
        try:
            with open(dest, "rb") as fh:
                if hashlib.md5(fh.read()).hexdigest() != MD5:
                    seen_bad += 1
        except FileNotFoundError:
            pass
        time.sleep(0.01)
    q.put(seen_bad)


class Download(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        cls.base = f"http://127.0.0.1:{cls.srv.server_address[1]}/asm"
        threading.Thread(target=cls.srv.serve_forever, daemon=True).start()

    @classmethod
    def tearDownClass(cls):
        cls.srv.shutdown()

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="valdl_"))
        COUNTS.clear()
        bvr.FETCH_ERRORS.clear()

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def leftovers(self):
        return sorted(p.name for p in self.tmp.iterdir() if p.name.endswith(".part")
                      and p.name != "slow.fna.gz.part")

    def test_two_builders_one_genome(self):
        dest = str(self.tmp / "slow.fna.gz")
        ctx = mp.get_context("fork")
        q, wq, stop = ctx.Queue(), ctx.Queue(), ctx.Event()
        watcher = ctx.Process(target=_watcher, args=(dest, stop, wq)); watcher.start()
        builders = [ctx.Process(target=_builder, args=(self.base + "/slow.fna.gz", dest, q)) for _ in range(2)]
        for b in builders:
            b.start()
        for b in builders:
            b.join(60)
        stop.set(); watcher.join(10)
        self.assertEqual([q.get(timeout=5), q.get(timeout=5)], [True, True])
        self.assertEqual(wq.get(timeout=5), 0, "a reader saw an incomplete genome file")
        self.assertEqual(hashlib.md5(Path(dest).read_bytes()).hexdigest(), MD5)
        self.assertEqual(self.leftovers(), [])
        # The lock and the re-check inside it: the second builder used the first one's file.
        self.assertEqual(COUNTS.get("/asm/slow.fna.gz"), 1)

    def test_other_builders_temporary_file_is_not_touched(self):
        # The shared dest + '.part' let one builder truncate or rename another's download in progress.
        dest = str(self.tmp / "slow.fna.gz")
        other = Path(dest + ".part")
        other.write_bytes(b"another builder is writing this")
        self.assertTrue(bvr.fetch(self.base + "/slow.fna.gz", dest, want_md5=MD5, retry_wait=0))
        self.assertEqual(other.read_bytes(), b"another builder is writing this")
        self.assertEqual(hashlib.md5(Path(dest).read_bytes()).hexdigest(), MD5)

    def test_cut_off_transfer_is_retried(self):
        dest = str(self.tmp / "flaky.fna.gz")
        self.assertTrue(bvr.fetch(self.base + "/flaky.fna.gz", dest, tries=3, want_md5=MD5, retry_wait=0))
        self.assertEqual(COUNTS["/asm/flaky.fna.gz"], 2)
        self.assertEqual(hashlib.md5(Path(dest).read_bytes()).hexdigest(), MD5)
        self.assertEqual(self.leftovers(), [])
        self.assertNotIn(dest, bvr.FETCH_ERRORS)

    def test_md5_mismatch_is_never_published(self):
        dest = str(self.tmp / "slow.fna.gz")
        self.assertFalse(bvr.fetch(self.base + "/slow.fna.gz", dest, tries=2, want_md5="0" * 32, retry_wait=0))
        self.assertFalse(os.path.exists(dest))
        self.assertEqual(self.leftovers(), [])
        self.assertIn("does not match the source", bvr.FETCH_ERRORS[dest])

    def test_published_file_is_reused_inside_the_lock(self):
        dest = str(self.tmp / "slow.fna.gz")
        Path(dest).write_bytes(PAYLOAD)
        self.assertTrue(bvr.fetch(self.base + "/slow.fna.gz", dest, want_md5=MD5, retry_wait=0))
        self.assertNotIn("/asm/slow.fna.gz", COUNTS)

    def test_source_md5_from_ncbi_list(self):
        self.assertEqual(bvr.source_md5(self.base + "/slow.fna.gz"), MD5)
        self.assertIsNone(bvr.source_md5(self.base + "/other.fna.gz"))


class Wiring(unittest.TestCase):
    def test_build_records_failed_downloads(self):
        src = (ROOT / "scripts" / "build_validation_ref.py").read_text()
        self.assertIn("failed_downloads.tsv", src)
        self.assertNotIn('dest + ".part"', src)
        self.assertIn('path("failed_downloads.tsv")', (ROOT / "Modules" / "alignment_validation.nf").read_text())


if __name__ == "__main__":
    unittest.main()
