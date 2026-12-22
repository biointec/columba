import mmap
import multiprocessing as mp
import re
import struct
import sys
from pathlib import Path

import edlib

base = sys.argv[1]
fh = open(base + ".txt.bin", "rb")
T = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ)
assert len(T) - 4 == struct.unpack("<I", T[:4])[0] and T[-1:] == b"$"
pos = [x[0] for x in struct.iter_unpack("<I", Path(base + ".pos").read_bytes())]
names = []
with open(base + ".sna", "rb") as f:
    while length := f.read(8):
        names.append(f.read(struct.unpack("<Q", length)[0]).decode())
assert pos[-1] == len(T) - 5 and len(names) + 1 == len(pos)
bounds = dict(zip(names, zip(pos, pos[1:])))
with open("pac20.fq", "rb") as f:
    reads = {q[1:].split()[0].decode(): s.strip() for q, s, _, _ in zip(f, f, f, f)}
assert len(reads) == 20
comp = bytes.maketrans(b"ACGT", b"TGCA")


def lookup(q):
    s = reads[q]
    best = 13
    for start, end in bounds.values():
        text = T[start + 4 : end + 4]
        for t in (s, s.translate(comp)[::-1]):
            x = edlib.align(t, text, mode="HW", k=best - 1)["editDistance"]
            if x != -1:
                best = min(best, x)
            if best == 0:
                return best
    return best


def check(sam, cut):
    seen = set()
    best = {}
    n = bad = 0
    with open(sam) as f:
        for line in f:
            if line.startswith("@"):
                continue
            name, flag, r, beg, _, cigar = line.split()[:6]
            flag = int(flag)
            seen.add(name)
            if flag & 4:
                continue
            d = int(re.search(r"NM:i:(\d+)", line)[1])
            s = reads[name]
            best[name] = min(best.get(name, d), d)
            if flag & 16:
                s = s.translate(comp)[::-1]
            a = b = e = 0
            v = [(int(l), op) for l, op in re.findall(r"(\d+)([MID])", cigar)]
            span = sum(l for l, op in v if op != "I")
            start, end = bounds[r]
            off = start + int(beg) - 1
            assert start <= off and off + span <= end and d <= cut
            t = T[4 + off : 4 + off + span]
            for l, op in v:
                if op == "M":
                    e += sum(x != y for x, y in zip(s[a : a + l], t[b : b + l]))
                else:
                    e += l
                if op != "D":
                    a += l
                if op != "I":
                    b += l
            if (
                a != len(s)
                or b != span
                or e != d
                or edlib.align(s, t, mode="NW")["editDistance"] != d
            ):
                bad += 1
            n += 1
    assert seen == set(reads)
    diff = [
        (q, d, best.get(q, 13))
        for q, d in exact.items()
        if (d if d <= cut else 13) != best.get(q, 13)
    ]
    print(sam, len(seen), len(best), n, bad, len(diff), diff[:5], flush=True)

    assert not bad and not diff


if not Path("pacdist").exists():
    with mp.get_context("fork").Pool(20) as pool:
        dist = pool.map(lookup, reads, chunksize=1)
    Path("pacdist").write_bytes(bytes(dist))
exact = dict(zip(reads, Path("pacdist").read_bytes()))
assert len(exact) == 20
print(sorted(exact.values()))
for sam in sys.argv[2:]:
    check(sam, {"75": 12, "80": 10, "90": 5}[sam[5:7]])
