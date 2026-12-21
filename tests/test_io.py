"""Run with python3 tests/test_io.py build_Vanilla."""

import random
import signal
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


class MapperIO(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.work = Path(cls.temp.name)
        cls.sequence = "".join(random.Random(1).choices("ACTG", k=800))
        (cls.work / "ref.fa").write_text(">ref\n" + cls.sequence + "\n")
        subprocess.run([BUILD / "columba_build", "-r", "ref", "-f", "ref.fa"],
                       cwd=cls.work, check=True, stdout=subprocess.PIPE, timeout=30)

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def map_reads(self, *args, index="ref", **options):
        return subprocess.run([BUILD / "columba", "-r", index, *args],
                              cwd=self.work, capture_output=True, timeout=10, **options)

    def test_ordered_shutdown(self):
        # More workers than chunks can leave the writer waiting between
        # successive end markers. Exercise several possible schedules.
        (self.work / "tiny.fa").write_text(">one\n" + self.sequence[:50] + "\n")
        for _ in range(10):
            run = self.map_reads("-f", "tiny.fa", "-R", "-t", "8", "-o", "tiny.sam")
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertIn(b"\none\t", (self.work / "tiny.sam").read_bytes())

    def test_ordered_pairs_after_inference(self):
        names = [f"r{i}" for i in range(2000)]
        for mate, offset in enumerate((0, 100)):
            with (self.work / f"mate{mate}.fa").open("w") as reads:
                for i, name in enumerate(names):
                    start = offset + i % 250
                    reads.write(f">{name}\n{self.sequence[start:start + 50]}\n")

        run = self.map_reads("-f", "mate0.fa", "-F", "mate1.fa",
                             "-R", "-t", "2", "-o", "pairs.sam")
        self.assertEqual(run.returncode, 0, run.stderr)
        lines = (self.work / "pairs.sam").read_text().splitlines()
        ids = [line.split("\t")[0] for line in lines if not line.startswith("@")]
        self.assertEqual(ids, [name for name in names for _ in range(2)])

    def test_startup_failure_preserves_output(self):
        output = self.work / "prior.sam"
        output.write_bytes(b"previous results")
        for reads, index in [("missing.fa", "ref"), ("ref.fa", "missing")]:
            with self.subTest(reads=reads, index=index):
                run = self.map_reads("-f", reads, "-o", output, index=index)
                self.assertGreater(run.returncode, 0)
                self.assertEqual(output.read_bytes(), b"previous results")

    def test_output_open_failure(self):
        (self.work / "directory.sam").mkdir()
        run = self.map_reads("-f", "ref.fa", "-o", "directory.sam")
        self.assertGreater(run.returncode, 0)
        self.assertNotIn(b"Finished writing", run.stdout)

    @unittest.skipUnless(hasattr(signal, "SIGXFSZ"), "requires POSIX file limits")
    def test_output_size_limit(self):
        import resource

        def limit_output():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (64, 64))

        # One record fails during flush. Many records fill the buffer mid-run.
        for count in (1, 5000):
            (self.work / "limit.fa").write_text(
                "".join(f">r{i}\n{self.sequence[:50]}\n" for i in range(count)))
            for output in ("limit.sam", "limit.sam.gz"):
                with self.subTest(count=count, output=output):
                    run = self.map_reads("-f", "limit.fa", "-o", output,
                                         "-R", "-t", "4", preexec_fn=limit_output)
                    if b"without zlib support" in run.stdout + run.stderr:
                        self.skipTest("build lacks zlib")
                    self.assertGreater(run.returncode, 0)
                    self.assertEqual((self.work / output).stat().st_size, 64)
                    self.assertNotIn(b"Finished writing", run.stdout)


if __name__ == "__main__":
    BUILD = Path(sys.argv.pop(1)).resolve()
    unittest.main()
