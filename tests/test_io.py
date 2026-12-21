"""Run with python3 tests/test_io.py build_Vanilla."""

import random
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

    def map_reads(self, *args):
        return subprocess.run([BUILD / "columba", "-r", "ref", *args],
                              cwd=self.work, capture_output=True, timeout=10)

    def test_ordered_shutdown(self):
        # More workers than chunks can leave the writer waiting between
        # successive end markers. Exercise several possible schedules.
        (self.work / "tiny.fa").write_text(">one\n" + self.sequence[:50] + "\n")
        for _ in range(10):
            run = self.map_reads("-f", "tiny.fa", "-R", "-t", "8", "-o", "tiny.sam")
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertIn(b"\none\t", (self.work / "tiny.sam").read_bytes())


if __name__ == "__main__":
    BUILD = Path(sys.argv.pop(1)).resolve()
    unittest.main()
