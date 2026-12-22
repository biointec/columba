"""Optional Vanilla alignment checks using the published chromosome 19 example."""

import argparse
import subprocess
import tempfile
from itertools import islice
from pathlib import Path


def check_example(build, data, work):
    refs = [data / "reference_files" / f"HG0009{n}.1.19.fasta" for n in (6, 7)]
    subprocess.run([build / "columba_build", "-r", "chr", "-f", *refs],
                   cwd=work, check=True, stdout=subprocess.DEVNULL)
    for mate in (1, 2):
        path = data / "read_files" / f"SRR17981962_{mate}_sampled.fastq"
        with path.open() as stream:
            lines = list(islice(stream, 40000))
        if mate == 1:
            (work / "first.fq").write_text("".join(lines))
        for n in (195, 1036):
            record = lines[4 * (n - 1):4 * n]
            if record[0].split()[0] != f"@SRR17981962.{n}":
                raise ValueError(f"Unexpected read order in {path}")
            (work / f"{n}_{mate}.fq").write_text("".join(record))

    def align(*args):
        subprocess.run([build / "columba", "-r", "chr", "-o", "out.sam", *args],
                       cwd=work, check=True, stdout=subprocess.DEVNULL)
        with (work / "out.sam").open() as sam:
            return [line.rstrip("\n").split("\t") for line in sam if not line.startswith("@")]

    def exact(x):
        return {(r[0], r[2], r[3], int(r[1]) & 16)
                for r in align("-f", "first.fq", "-x", x) if "NM:i:0" in r}

    default, extra = exact("0"), exact("1")
    names = {hit[0] for hit in default}
    if len(names) != 6606 or default != extra:
        raise AssertionError(f"Exact hits changed with -x 1. Lost {len(default - extra)} hits")
    print(f"All {len(names)} reads retained their exact hits with -x 1")

    expected = {("HG00096.1.19", "41884433"), ("HG00097.1.19", "41883757")}
    for flags in ([], ["-nI"]):
        rows = align("-f", "1036_1.fq", "-F", "1036_2.fq", *flags)
        hits = {(r[2], r[3]) for r in rows if int(r[1]) & 64 and "NM:i:6" in r}
        if hits != expected:
            raise AssertionError(f"Unexpected mate 1 hits for pair 1036 with {flags}: {hits}")
    print("Pair 1036 retained both distance-six hits with and without inference")

    rows = align("-f", "195_1.fq", "-F", "195_2.fq", "-nI")
    primary = {int(r[1]) & 192: r for r in rows if not int(r[1]) & 256}
    for mate, key in [(1, 64), (2, 128)]:
        row = primary[key]
        flag = int(row[1])
        _, seq, _, qual = (work / f"195_{mate}.fq").read_text().splitlines()
        if flag & 16:
            seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            qual = qual[::-1]
        if flag & 4 or row[9:11] != [seq, qual]:
            raise AssertionError(f"Incorrect sequence or qualities for pair 195 mate {mate}")
        if bool(flag & 32) != bool(int(primary[192 - key][1]) & 16):
            raise AssertionError(f"Incorrect mate strand for pair 195 mate {mate}")
    print("Pair 195 strand flags agree with the input sequences and qualities")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="Vanilla build directory")
    parser.add_argument("data", type=Path, help="Directory containing read_files and reference_files")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        check_example(args.build.resolve(), args.data.resolve(), Path(tmp))
