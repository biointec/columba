"""Run with python3 tests/test_io.py build_Vanilla."""

import gzip
import os
import random
import re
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

    def check_truncated_index(self, suffix):
        path = self.work / ("ref" + suffix)
        original = path.read_bytes()
        (self.work / "query.fa").write_text(f">one\n{self.sequence[:50]}\n")
        try:
            # A missing newline alone is valid in the text metadata.
            truncated = original.rsplit(b"\n", 2)[0] if suffix == ".meta" else original[:-1]
            for data in (original[:1], truncated):
                path.write_bytes(data)
                run = self.map_reads("-f", "query.fa", "-o", "query.sam")
                self.assertGreater(run.returncode, 0)
                self.assertIn(path.name.encode(), run.stdout + run.stderr)
        finally:
            path.write_bytes(original)

    def test_omitted_cigar(self):
        # A non-exact hit used to leave an empty SAM field and XA component.
        seq = self.sequence
        (self.work / "two.fa").write_text(f">r1\n{seq}\n>r2\n{seq}\n")
        subprocess.run([BUILD / "columba_build", "-r", "dup", "-f", "two.fa"],
                       cwd=self.work, check=True, stdout=subprocess.PIPE, timeout=30)
        replacement = "C" if seq[85] == "A" else "A"
        first = seq[40:85] + replacement + seq[86:140]
        second = seq[210:310].translate(str.maketrans("ACGT", "TGCA"))[::-1]
        (self.work / "a.fa").write_text(f">one\n{first}\n")
        (self.work / "b.fa").write_text(f">one\n{second}\n")
        for options, count in [((), 2), (("-XA",), 1), (("-F", "b.fa", "-nI"), 4)]:
            with self.subTest(options=options):
                run = self.map_reads("-f", "a.fa", "-nC", *options,
                                     "-o", "noc.sam", index="dup")
                self.assertEqual(run.returncode, 0, run.stderr)
                rows = [line.split("\t") for line in
                        (self.work / "noc.sam").read_text().splitlines()
                        if not line.startswith("@")]
                self.assertEqual(len(rows), count)
                self.assertTrue(all(not int(row[1]) & 4 and row[5] == "*"
                                    for row in rows))
                self.assertIn("NM:i:1", rows[0])
                if "-XA" in options:
                    self.assertTrue(any(tag.startswith("XA:Z:") and ",*,1;" in tag
                                        for tag in rows[0]))

    def test_truncated_reference(self):
        self.check_truncated_index(".txt.bin")

    def test_truncated_names(self):
        self.check_truncated_index(".sna")

    def check_naive_suffix(self, metric, read):
        (self.work / "suffix.fa").write_text(f">one\n{read}\n")
        for threshold in ("0", "4"):
            run = self.map_reads("-f", "suffix.fa", "-S", "naive", "-m", metric,
                                 "-a", "all", "-e", "2", "-i", threshold,
                                 "-o", "suffix.sam")
            self.assertEqual(run.returncode, 0, run.stderr)
            sam = (self.work / "suffix.sam").read_text()
            self.assertIn("\none\t0\tref\t176\t", sam)
            self.assertIn("\tNM:i:1\t", sam)

    def test_naive_edit_suffix(self):
        self.check_naive_suffix("edit", self.sequence[175:195] + self.sequence[196:225])

    def test_naive_hamming_suffix(self):
        alt = "G" if self.sequence[195] == "T" else "T"
        self.check_naive_suffix("hamming", self.sequence[175:195] + alt + self.sequence[196:225])

    def test_edit_at_reference_ends(self):
        # Without direct verification the index search must finish the
        # alignment even when the branch has no DNA extension.
        for start, offset in [(0, 2), (700, 97)]:
            with self.subTest(start=start):
                read = list(self.sequence[start:start + 100])
                read[offset] = "C" if read[offset] == "A" else "A"
                (self.work / "end.fa").write_text(">one\n" + "".join(read) + "\n")
                run = self.map_reads("-f", "end.fa", "-a", "all", "-e", "4",
                                     "-i", "0", "-o", "end.sam")
                self.assertEqual(run.returncode, 0, run.stderr)
                sam = (self.work / "end.sam").read_text()
                self.assertIn(f"\none\t0\tref\t{start + 1}\t", sam)
                self.assertIn("\tNM:i:1\t", sam)

    def test_best_plus_x_includes_exact_and_respects_identity(self):
        seq = self.sequence[:100]
        near = seq[:45] + ("A" if seq[45] != "A" else "C") + seq[46:]
        (self.work / "strata.fa").write_text(f">exact\n{seq}\n>near\n{near}\n")
        subprocess.run([BUILD / "columba_build", "-r", "strata", "-f", "strata.fa"],
                       cwd=self.work, check=True, capture_output=True, timeout=30)
        (self.work / "exact.fa").write_text(f">q\n{seq}\n")
        for identity, expected in [(100, {"exact"}), (95, {"exact", "near"})]:
            for metric in ("edit", "hamming"):
                run = self.map_reads("-f", "exact.fa", "-m", metric, "-x", "1",
                                     "-I", str(identity), "-o", "exact.sam", index="strata")
                self.assertEqual(run.returncode, 0, run.stderr)
                rows = self.sam_rows("exact.sam")
                self.assertEqual({row[2] for row in rows}, expected)
                self.assertIn("NM:i:0", rows[0])

    def sam_rows(self, name):
        return [line.split("\t") for line in (self.work / name).read_text().splitlines()
                if not line.startswith("@")]

    def test_single_end_all_observed_distance(self):
        # Exhaustively score every nonempty span independently on each
        # reference and strand. Compare full sets, including secondaries.
        refs = {"run": "C" + "A" * 21 + "G",
                "chain": "AC" * 12,
                "repeat": "AC" * 33 + "AGT" * 24,
                "palindrome": "GTCA" + "ACGT" * 5 + "GCAT",
                "end": self.sequence[:40]}
        reads = {"adjacent": "A" * 20,
                 "one_error": "AC" * 4 + "GC" + "AC" * 5,
                 "hidden": "GT" + "AGT" * 12,
                 "both": "ACGT" * 5,
                 "right": self.sequence[22:40] + "AT"}
        self.check_edit_all(refs, reads, 3)

    def test_single_end_all_independent_groups(self):
        # Separated groups of repetitive hits must be handled independently.
        refs = {"groups": "AC" * 11 + "TTGTT" + "AC" * 11}
        self.check_edit_all(refs, {"chain": "AC" * 9 + "G"}, 1)

    def test_single_end_all_direction_changes(self):
        # Distinct start positions can share an end. The second query
        # also exercises the verification window after a backward step.
        refs = {"boundary": "AC" * 33 + "AGT" * 24,
                "switch": "TGCT" * 14 + "AGTC" * 12,
                "tail": "GCTAAGC"}
        reads = {"edge": "AAGTAGTAGTAGTAGTATTAG",
                 "back": "GCTTGCTAGTCGTCAGTCGTCAGTCAGTCAGTCAGTCAGTC"}
        self.check_edit_all(refs, reads, 6)

    def test_single_end_all_anchored_end(self):
        # The suffix fixes the end even when the candidate window would
        # start before coordinate zero. At k=7 fixed and projected ends
        # use different bit-vector widths.
        ref = self.sequence[:48]
        self.check_edit_all({"first": ref, "next": self.sequence[100:130]},
                            {"left": "GCTA" + ref[:40],
                             "right": ref[5:] + "ACG"}, 7)

    def test_single_end_all_short_spans(self):
        # A CIGAR from a clipped suffix used to be copied onto full spans.
        refs = {"prefix": "ACGTACGT", "unit": "CCAACC" * 20, "tail": "C" * 7}
        self.check_edit_all(refs, {"six": "ACACAA", "short": "ACA"}, 4)

    def test_single_end_all_endpoint_eligibility(self):
        # Exercise shorter ties, endpoints on slopes and reflection ties.
        refs = {"tie": "CCACACCAACCACA", "middle": "ACAAC",
                "flanked": "AACCAAC", "mirror": "TA", "reverse": "GTTGGTT"}
        self.check_edit_all(refs, {"tie": "CACCA", "slope": "AC",
                                   "gap": "AAC", "mirror": "AT"}, 2)

    def test_single_end_all_reflection(self):
        query = "ACACACAGAGAG"
        text = "ATC" + query
        self.check_edit_all({"left": text, "right": text[::-1]},
                            {"q": query, "reverse": query[::-1]}, 2)

    def test_single_end_all_join(self):
        # The last 17 bases of r9 match exactly. Extending into r10
        # gives an illegal ED 1 match. Keep the legal 17M3I at ED 3.
        # The surrounding sequences affect dynamic read partitioning.
        sequences = [
            "GATCGTCGATCCCATCCCGCCGGACAAGTGCAACCCTGCTTACACGT",
            "ACACACACACACACACACACACACACACACACACACACACACAC",
            "AGTAGTAGTAGTAGTAGTAGTAGTAGTAGTAGTAGTAGTAGTAGTAGTAGT",
            "GG",
            "CGT",
            "TGCAGGT",
            "CGGGAGGATGGGAGAACGTCAAAGCCACGTTGCATTCATGGGCCCTTCCC",
            "TGTACCCCT",
            "ACACACACACACACACACACACACACACACACACACACACACACACACAC",
            "TTCCTTGTTTATCAACGGTCTCACCAGCGGCAAACACCACTAATGGGACCGATCAC",
            "CACACACACACACACACACACACACACACACACACACACACACACACACACA",
            "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
            "ACCTTGATTCTAGGAGTCTATGTATACTGCCTTCTTCCTGAGCACATTCAATAACGCTAAA",
        ]
        refs = {f"r{i}": seq for i, seq in enumerate(sequences)}
        self.check_edit_all(refs, {"join": "CTAATGGGACCGATCACGAC"}, 4)

    def test_single_end_all_tandem(self):
        # The candidate [14,158) at ED 13 sits between two perfect copies.
        # Each of its endpoints has an ED 8 alternative.
        text = (("A" * 21 + "C") * 8)[:172]
        self.check_edit_all({"periodic": text, "tail": "GT"},
                            {"repeat": text[:150]}, 13)

    def check_edit_all(self, refs, reads, limit):
        for path, records in [("allref", refs), ("allreads", reads)]:
            (self.work / (path + ".fa")).write_text(
                "".join(f">{name}\n{seq}\n" for name, seq in records.items()))
        subprocess.run([BUILD / "columba_build", "-r", "allref", "-f", "allref.fa"],
                       cwd=self.work, check=True, capture_output=True, timeout=30)

        def spans(ref, query):
            for start in range(len(ref)):
                row = list(range(len(query) + 1))
                for width, base in enumerate(ref[start:start + len(query) + limit], 1):
                    nxt = [width]
                    for i, char in enumerate(query):
                        nxt.append(min(row[i + 1] + 1, nxt[-1] + 1,
                                       row[i] + (base != char)))
                    row = nxt
                    if row[-1] <= limit:
                        yield row[-1], width, start

        expected = []
        for name, query in reads.items():
            reverse = query.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            for chrom, ref in refs.items():
                for strand, seq in [(0, query), (16, reverse)]:
                    pool = list(spans(ref, seq))
                    starts, ends = {}, {}
                    for d, width, pos in pool:
                        starts[pos] = min((d, width), starts.get(pos, (d, width)))
                        end = pos + width
                        ends[end] = min((d, width), ends.get(end, (d, width)))

                    def priority(hit):
                        d, width, pos = hit
                        return d, width, min(pos, len(ref) - pos - width)

                    kept = []
                    for hit in sorted(pool, key=priority):
                        d, width, pos = hit
                        end = pos + width
                        if (d, width) != starts[pos] or (d, width) != ends[end]:
                            continue
                        if any(rank < priority(hit) and
                               max(0, pos - p, q - end) <= d + e
                               for rank, p, q, e in kept):
                            continue
                        kept.append((priority(hit), pos, end, d))
                        expected.append((name, chrom, strand, pos, width, d))

        # These tests also run against RLC with CIGARs enabled.
        options = [[], ["-p", "uniform"], ["-S", "naive"]]
        help_text = subprocess.run([BUILD / "columba", "--help"], cwd=self.work,
                                   capture_output=True, timeout=10)
        if b"--activate-CIGAR" in help_text.stdout + help_text.stderr:
            options = [["-aC", *flags] for flags in options]
        else:
            options.extend([["-i", "0"], ["-i", "100"]])
        for k in range(limit + 1):
            for flags in options:
                with self.subTest(k=k, flags=flags):
                    run = self.map_reads("-a", "all", "-e", str(k), "-f", "allreads.fa",
                                         "-o", "all.sam", "-K", "4", *flags, index="allref")
                    self.assertEqual(run.returncode, 0, run.stderr)
                    actual = []
                    for row in self.sam_rows("all.sam"):
                        if int(row[1]) & 4:
                            continue
                        nm = int(next(t[5:] for t in row if t.startswith("NM:i:")))
                        ref = refs[row[2]]
                        query = reads[row[0]]
                        if int(row[1]) & 16:
                            query = query.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                        i, j, score = 0, int(row[3]) - 1, 0
                        for count, op in re.findall(r"(\d+)([MID])", row[5]):
                            n = int(count)
                            if op == "M":
                                score += sum(a != b for a, b in zip(
                                    query[i:i + n], ref[j:j + n]))
                            else:
                                score += n
                            i += 0 if op == "D" else n
                            j += 0 if op == "I" else n
                        self.assertEqual(i, len(reads[row[0]]))
                        self.assertLessEqual(j, len(ref))
                        self.assertEqual(score, nm, row)
                        width = j - (int(row[3]) - 1)
                        actual.append((row[0], row[2], int(row[1]) & 16,
                                       int(row[3]) - 1, width, nm))
                    self.assertCountEqual(actual, [h for h in expected if h[-1] <= k])

    def test_cached_intermediate_stratum(self):
        # The first mate has distance 2, between the search bounds 1 and 3.
        seq = list(self.sequence[160:260])
        for i in (27, 76):
            seq[i] = "A" if seq[i] != "A" else "C"
        (self.work / "a.fa").write_text(">q\n" + "".join(seq) + "\n")
        (self.work / "b.fa").write_text(">q\n" + "N" * 100 + "\n")
        for flags in ([], ["-nI"]):
            run = self.map_reads("-f", "a.fa", "-F", "b.fa", "-o", "a.sam", *flags)
            self.assertEqual(run.returncode, 0, run.stderr)
            rows = self.sam_rows("a.sam")
            self.assertEqual(rows[0][2:4], ["ref", "161"])
            self.assertIn("NM:i:2", rows[0])

    def test_paired_extra_strata(self):
        fragment = self.sequence[:300]
        near = list(fragment)
        near[35] = "A" if near[35] != "A" else "C"
        (self.work / "fragments.fa").write_text(
            f">exact\n{fragment}\n>near\n{''.join(near)}\n")
        subprocess.run([BUILD / "columba_build", "-r", "frag", "-f", "fragments.fa"],
                       cwd=self.work, check=True, capture_output=True, timeout=30)
        mate = fragment[-100:].translate(str.maketrans("ACGT", "TGCA"))[::-1]
        (self.work / "a.fa").write_text(f">q\n{fragment[:100]}\n")
        (self.work / "b.fa").write_text(f">q\n{mate}\n")
        for flags in ([], ["-nI"]):
            for x, expected in [(0, ["exact"] * 2), (1, ["exact"] * 2 + ["near"] * 2)]:
                run = self.map_reads("-f", "a.fa", "-F", "b.fa", "-x", str(x),
                                     "-o", "pair.sam", *flags, index="frag")
                self.assertEqual(run.returncode, 0, run.stderr)
                self.assertCountEqual([row[2] for row in self.sam_rows("pair.sam")], expected)

    def test_unpaired_sam_strands(self):
        # The reverse hit precedes the forward hit, incompatible with FR.
        reverse = self.sequence[:100].translate(str.maketrans("ACGT", "TGCA"))[::-1]
        (self.work / "a.fa").write_text(f">q\n{self.sequence[200:300]}\n")
        (self.work / "b.fa").write_text(f">q\n{reverse}\n")
        for flags in ([], ["-a", "all"]):
            run = self.map_reads("-f", "a.fa", "-F", "b.fa", "-nI",
                                 "-o", "strands.sam", *flags)
            self.assertEqual(run.returncode, 0, run.stderr)
            first, second = self.sam_rows("strands.sam")
            self.assertEqual([int(first[1]), int(second[1])], [1 | 64 | 32, 1 | 128 | 16])
            self.assertEqual(second[9], self.sequence[:100])

    def test_paired_input_validation(self):
        def record(name):
            return f"@{name}\tmetadata\n{self.sequence[:50]}\n+\n{'I' * 50}\n"

        first, second = self.work / "first.fq", self.work / "second.fq"
        first.write_text(record("r/1"))
        second.write_text(record("r/2").rstrip())
        args = ("-f", first, "-F", second, "-o", "pair.sam", "-R", "-nI")
        run = self.map_reads(*args)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual([r[0] for r in self.sam_rows("pair.sam")], ["r", "r"])

        # 32 pairs fill exactly one block with a single worker. A missing
        # final newline must not hide an extra record in the second file.
        block = record("q") * 32
        for a, b in [(block.rstrip(), block + record("z")),
                     (block + record("z"), block),
                     (record("a"), record("b"))]:
            first.write_text(a)
            second.write_text(b)
            prior = self.work / "pair.sam"
            prior.write_text("prior")
            run = self.map_reads(*args)
            self.assertGreater(run.returncode, 0)
            self.assertEqual(prior.read_text(), "prior")

    def test_invalid_plain_input_preserves_output(self):
        (self.work / "dir.fq").mkdir()
        (self.work / "empty.fa").write_text(f">empty\n>ok\n{self.sequence[:50]}\n")
        (self.work / "space.fq").write_text("@ok\nA C\n+\nIII\n")
        for reads in ["dir.fq", "empty.fa", "space.fq"]:
            prior = self.work / "plain.sam"
            prior.write_text("prior")
            run = self.map_reads("-f", reads, "-o", prior)
            self.assertGreater(run.returncode, 0)
            self.assertIn(reads.encode(), run.stdout + run.stderr)
            self.assertEqual(prior.read_text(), "prior")

    def test_missing_parent_does_not_redirect_output(self):
        prior = self.work / "local.sam"
        prior.write_text("prior")
        run = self.map_reads("-f", "ref.fa", "-o", "missing/local.sam")
        self.assertGreater(run.returncode, 0)
        self.assertEqual(prior.read_text(), "prior")

    @unittest.skipUnless(os.name == "posix", "requires POSIX links")
    def test_output_must_not_alias_reads(self):
        reads = self.work / "input.fa"
        original = f">q\n{self.sequence[:50]}\n"
        reads.write_text(original)
        (self.work / "alias.sam").symlink_to(reads.name)
        os.link(reads, self.work / "alias.log")
        for args in [("-o", "alias.sam"), ("-l", "alias.log")]:
            run = self.map_reads("-f", reads, *args)
            self.assertGreater(run.returncode, 0)
            self.assertEqual(reads.read_text(), original)

    @unittest.skipUnless(hasattr(signal, "SIGXFSZ"), "requires POSIX file limits")
    def test_index_write_failure(self):
        import resource

        def limit_output():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (64, 64))

        run = subprocess.run([BUILD / "columba_build", "-r", "limited", "-f", "ref.fa"],
                             cwd=self.work, capture_output=True, timeout=10,
                             preexec_fn=limit_output)
        self.assertGreater(run.returncode, 0)
        self.assertIn(b"limited.txt.bin", run.stdout + run.stderr)
        self.assertNotIn(b"completed successfully", run.stdout)

    def test_invalid_reference_records(self):
        for contents in ("", ">empty\n>ok\nACGT\n", ">ok\nACGT\n>empty\n", ">\nACGT\n"):
            (self.work / "emptyref.fa").write_text(contents)
            run = subprocess.run([BUILD / "columba_build", "-r", "invalid", "-f", "emptyref.fa"],
                                 cwd=self.work, capture_output=True, timeout=10)
            self.assertGreater(run.returncode, 0)
            self.assertIn(b"emptyref.fa", run.stdout + run.stderr)

    def test_incomplete_index_components(self):
        for suffix in (".bwt", ".brt", ".rev.brt", ".sa.4", ".sa.bv.4",
                       ".headerSN.bin", ".cct", ".pos", ".fsid", ".meta"):
            with self.subTest(suffix=suffix):
                self.check_truncated_index(suffix)

    def test_inconsistent_index_metadata(self):
        for suffix, offset in [(".bwt", 8), (".sa.bv.4", 0), (".brt", 8),
                               (".pos", 0), (".headerSN.bin", 7)]:
            with self.subTest(suffix=suffix):
                path = self.work / ("ref" + suffix)
                original = path.read_bytes()
                changed = bytearray(original)
                changed[offset] ^= 1
                try:
                    path.write_bytes(changed)
                    prior = self.work / "prior.sam"
                    prior.write_bytes(b"previous")
                    run = self.map_reads("-f", "ref.fa", "-o", prior)
                    self.assertGreater(run.returncode, 0)
                    self.assertIn(path.name.encode(), run.stdout + run.stderr)
                    self.assertEqual(prior.read_bytes(), b"previous")
                finally:
                    path.write_bytes(original)

    def test_ordered_shutdown(self):
        # More workers than chunks can leave the writer waiting between
        # successive end markers. Exercise several possible schedules.
        (self.work / "tiny.fa").write_text(">one\n" + self.sequence[:50] + "\n")
        for _ in range(10):
            run = self.map_reads("-f", "tiny.fa", "-R", "-t", "8", "-o", "tiny.sam")
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertIn(b"\none\t", (self.work / "tiny.sam").read_bytes())

    def test_one_unambiguous_pair_has_finite_bounds(self):
        for mate, start in enumerate((0, 100)):
            (self.work / f"one{mate}.fa").write_text(
                f">pair\n{self.sequence[start:start + 50]}\n")
        run = self.map_reads("-f", "one0.fa", "-F", "one1.fa", "-o", "one.sam")
        self.assertEqual(run.returncode, 0, run.stderr)
        log = run.stdout + run.stderr
        self.assertIn(b"Standard deviation of detected fragment size: 0\n", log)
        self.assertIn(b"Max fragment size: 150\n", log)
        self.assertIn(b"Min fragment size: 150\n", log)

    def test_inference_uses_first_750_unambiguous_pairs(self):
        # The sample ends inside a chunk. Extra pairs in flight have a
        # different fragment size and must not affect the inferred bounds.
        for mate in (0, 1):
            with (self.work / f"infer{mate}.fa").open("w") as reads:
                for i in range(1500):
                    start = i % 200 + mate * (100 if i < 750 else 200)
                    reads.write(f">p{i}\n{self.sequence[start:start + 50]}\n")
        for threads in ("1", "6"):
            run = self.map_reads("-f", "infer0.fa", "-F", "infer1.fa",
                                 "-R", "-t", threads, "-I", "100", "-o", "infer.sam")
            self.assertEqual(run.returncode, 0, run.stderr)
            for bound in (b"Min", b"Max"):
                self.assertIn(bound + b" fragment size: 150\n", run.stdout + run.stderr)
            rows = (self.work / "infer.sam").read_text().splitlines()
            self.assertEqual(sum(not line.startswith("@") for line in rows), 3000)

    def test_ordered_pairs_after_inference(self):
        names = [f"r{i}" for i in range(6000)]
        for mate, offset in enumerate((0, 100)):
            with (self.work / f"mate{mate}.fa").open("w") as reads:
                for i, name in enumerate(names):
                    start = offset + i % 250
                    reads.write(f">{name}\n{self.sequence[start:start + 50]}\n")

        run = self.map_reads("-f", "mate0.fa", "-F", "mate1.fa",
                             "-R", "-t", "6", "-I", "100", "-o", "pairs.sam")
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

    def test_invalid_reads_preserve_output(self):
        valid = f"@one\n{self.sequence[:50]}\n+\n{'I' * 50}\n"
        reads = self.work / "late.fq"
        # Fail both before any valid record and after multiple worker batches.
        for count in (0, 5000):
            reads.write_text(valid * count + "@bad\nAC\n+\nI\n")
            for name in ("prior.sam", "prior.rhs", "prior.sam.gz", "prior.rhs.gz"):
                with self.subTest(count=count, name=name):
                    output = self.work / name
                    output.write_bytes(b"previous results")
                    before = set(self.work.iterdir())
                    run = self.map_reads("-f", reads, "-o", output, "-R", "-t", "4")
                    if b"without zlib support" in run.stdout + run.stderr:
                        self.skipTest("build lacks zlib")
                    self.assertGreater(run.returncode, 0)
                    self.assertEqual(output.read_bytes(), b"previous results")
                    self.assertEqual(set(self.work.iterdir()), before)
                    self.assertNotIn(b"Finished writing", run.stdout)

    def test_success_replaces_output(self):
        reads = self.work / "replace.fa"
        reads.write_text(f">one\n{self.sequence[:50]}\n")
        for name, opener in [("replace.sam", open), ("replace.sam.gz", gzip.open)]:
            with self.subTest(name=name):
                output = self.work / name
                output.write_bytes(b"previous results")
                before = set(self.work.iterdir())
                run = self.map_reads("-f", reads, "-o", output)
                if b"without zlib support" in run.stdout + run.stderr:
                    self.skipTest("build lacks zlib")
                self.assertEqual(run.returncode, 0, run.stderr)
                with opener(output, "rt") as stream:
                    self.assertIn("\none\t0\tref\t1\t", stream.read())
                self.assertEqual(set(self.work.iterdir()), before)

    @unittest.skipUnless(os.name == "posix", "requires POSIX symlinks")
    def test_output_symlink(self):
        target = self.work / "private.sam"
        target.write_bytes(b"previous results")
        target.chmod(0o600)
        link = self.work / "link.sam"
        link.symlink_to(target.name)
        run = self.map_reads("-f", "ref.fa", "-o", link)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertTrue(link.is_symlink())
        self.assertTrue(target.read_bytes().startswith(b"@HD"))
        self.assertEqual(target.stat().st_mode & 0o777, 0o600)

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
                    (self.work / output).write_bytes(b"previous results")
                    run = self.map_reads("-f", "limit.fa", "-o", output,
                                         "-R", "-t", "4", preexec_fn=limit_output)
                    if b"without zlib support" in run.stdout + run.stderr:
                        self.skipTest("build lacks zlib")
                    self.assertGreater(run.returncode, 0)
                    self.assertEqual((self.work / output).read_bytes(), b"previous results")
                    self.assertNotIn(b"Finished writing", run.stdout)

    def test_crlf_inputs(self):
        (self.work / "windows.fa").write_bytes(
            f">ref\r\n{self.sequence[:200]}\r\n{self.sequence[200:]}\r\n".encode())
        subprocess.run([BUILD / "columba_build", "-r", "windows", "-f", "windows.fa"],
                       cwd=self.work, check=True, stdout=subprocess.PIPE, timeout=30)
        seq = self.sequence[175:225]
        quality = "I" * len(seq)
        fastq = f"@one\r\n{seq}\r\n+\r\n{quality}\r\n".encode()
        fasta = f">one\r\n{seq[:25]}\r\n{seq[25:]}\r\n".encode()
        for name, data, qual in [("one.fa", fasta, "*"), ("one.fq", fastq, quality),
                                 ("one.fq.gz", gzip.compress(fastq), quality)]:
            with self.subTest(name=name):
                (self.work / name).write_bytes(data)
                run = self.map_reads("-f", name, "-o", "one.sam", index="windows")
                if b"without zlib support" in run.stdout + run.stderr:
                    self.skipTest("build lacks zlib")
                self.assertEqual(run.returncode, 0, run.stderr)
                lines = (self.work / "one.sam").read_bytes().decode().split("\n")
                row, = [line.split("\t") for line in lines if line and line[0] != "@"]
                self.assertEqual([row[i] for i in (0, 2, 3, 5, 9, 10)],
                                 ["one", "ref", "176", "50M", seq, qual])

    def test_damaged_gzip_reads(self):
        record = f"@one\n{self.sequence[:50]}\n+\n{'I' * 50}\n".encode()
        data = gzip.compress(record)
        bad_crc = bytearray(data)
        bad_crc[-8] ^= 1
        path = self.work / "damaged.fq.gz"
        path.write_bytes(data + data)
        run = self.map_reads("-f", path, "-o", "valid.sam")
        if b"without zlib support" in run.stdout + run.stderr:
            self.skipTest("build lacks zlib")
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual((self.work / "valid.sam").read_bytes().count(b"\none\t"), 2)

        for label, contents in [("footer", data[:-6]), ("CRC", bad_crc),
                                ("second member", data + data[:-1])]:
            with self.subTest(damage=label):
                path.write_bytes(contents)
                run = self.map_reads("-f", path, "-o", "damaged.sam")
                self.assertGreater(run.returncode, 0)
                self.assertIn(path.name.encode(), run.stdout + run.stderr)
                self.assertFalse((self.work / "damaged.sam").exists())

        # A late error on the second mate must also prevent publication.
        first = self.work / "first.fq"
        first.write_bytes(record * 5000)
        path.write_bytes(gzip.compress(first.read_bytes())[:-6])
        output = self.work / "paired.sam"
        output.write_bytes(b"previous results")
        run = self.map_reads("-f", first, "-F", path, "-R", "-t", "4", "-o", output)
        self.assertGreater(run.returncode, 0)
        self.assertIn(path.name.encode(), run.stdout + run.stderr)
        self.assertEqual(output.read_bytes(), b"previous results")

    def test_truncated_gzip_reference(self):
        path = self.work / "truncated.fa.gz"
        path.write_bytes(gzip.compress((self.work / "ref.fa").read_bytes())[:-6])
        run = subprocess.run([BUILD / "columba_build", "-r", "broken", "-f", path],
                             cwd=self.work, capture_output=True, timeout=10)
        self.assertGreater(run.returncode, 0)
        self.assertIn(path.name.encode(), run.stdout + run.stderr)

    def test_malformed_fastq(self):
        for record in ("@r\nAC\n+\n", "@r\nAC\n+\nI\n", "@r\nAC\n-\nII\n",
                       "@r\n\n+\n\n", "@\nAC\n+\nII\n", "@r\nAC\n+\nI \n"):
            with self.subTest(record=record):
                (self.work / "bad.fq").write_text(record)
                run = self.map_reads("-f", "bad.fq")
                self.assertGreater(run.returncode, 0)
                self.assertIn(b"Invalid FASTQ record", run.stdout + run.stderr)

    def test_trim_reads(self):
        seq = self.sequence[:50]
        qual = "1234567890" * 5
        (self.work / "trim.fa").write_text(f">one\n{seq}\n")
        (self.work / "trim.fq").write_text(f"@one\n{seq}\n+one\n{qual}")
        for reads, expected in [("trim.fa", "*"), ("trim.fq", qual[5:35])]:
            run = self.map_reads("-f", reads, "-T", "5-35", "-o", "trim.sam")
            self.assertEqual(run.returncode, 0, run.stderr)
            row = (self.work / "trim.sam").read_text().splitlines()[-1].split("\t")
            self.assertEqual(row[9:11], [seq[5:35], expected])

    def test_mixed_case_sam(self):
        (self.work / "one.fa").write_text(f">one\n{self.sequence[:50]}\n")
        for name, opener in [("out.SAM", open), ("out.SaM.GZ", gzip.open)]:
            with self.subTest(name=name):
                run = self.map_reads("-f", "one.fa", "-o", name)
                if b"without zlib support" in run.stdout + run.stderr:
                    self.skipTest("build lacks zlib")
                self.assertEqual(run.returncode, 0, run.stderr)
                with opener(self.work / name, "rt") as output:
                    self.assertIn("\none\t0\tref\t1\t", output.read())

    def test_rhs_record_boundaries(self):
        shared = self.sequence[:50]
        unique = self.sequence[100:150]
        (self.work / "rhs.fa").write_text(
            f">first\n{self.sequence}\n>second\n{shared}{self.sequence[300:]}\n")
        subprocess.run([BUILD / "columba_build", "-r", "rhs", "-f", "rhs.fa"],
                       cwd=self.work, check=True, stdout=subprocess.PIPE, timeout=30)
        (self.work / "rhs_reads.fa").write_text(
            f">multi\n{shared}\n>missing\n{'A' * 50}\n>single\n{unique}\n")
        expected = ("ReadID\tHits\n"
                    "multi\t(first,0);(second,0)\n"
                    "missing\t*\n"
                    "single\t(first,0)\n")
        for name, opener in [("out.rhs", open), ("out.rhs.gz", gzip.open)]:
            with self.subTest(name=name):
                run = self.map_reads("-f", "rhs_reads.fa", "-I", "100", "-R",
                                     "-t", "4", "-o", name, index="rhs")
                if b"without zlib support" in run.stdout + run.stderr:
                    self.skipTest("build lacks zlib")
                self.assertEqual(run.returncode, 0, run.stderr)
                with opener(self.work / name, "rt") as output:
                    self.assertEqual(output.read(), expected)

    def test_sam_sort_order(self):
        (self.work / "unsorted.fa").write_text(
            f">z\n{self.sequence[:50]}\n>a\n{self.sequence[50:100]}\n")
        for flags in ([], ["-R"]):
            run = self.map_reads("-f", "unsorted.fa", "-o", "unsorted.sam", *flags)
            self.assertEqual(run.returncode, 0, run.stderr)
            header = (self.work / "unsorted.sam").read_text().splitlines()[0]
            self.assertIn("SO:unsorted", header.split("\t"))


if __name__ == "__main__":
    BUILD = Path(sys.argv.pop(1)).resolve()
    unittest.main()
