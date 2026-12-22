import hashlib
import multiprocessing as mp
import re
from pathlib import Path

import edlib

from measure import digest

tiny = Path("tiny.fa").read_bytes().splitlines()[1]
comp = bytes.maketrans(b"ACGT", b"TGCA")


def eddist(s):
    d = 8
    for t in (s, s.translate(comp)[::-1]):
        z = edlib.align(t, tiny, mode="HW", k=7)["editDistance"]
        if z != -1:
            d = min(z, d)
    return d


def verify(sam, cut):
    print(sam, flush=True)
    h = hashlib.sha256()
    digest(Path(sam), h, True)
    print(h.hexdigest(), flush=True)
    seen = set()
    best = {}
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
            best[name] = min(best.get(name, d), d)
    assert len(seen) == len(reads) and seen == set(reads)
    diff = [
        (k, d, best.get(k, 8))
        for k, d in exact.items()
        if (d if d <= cut else 8) != best.get(k, 8)
    ]
    print(
        "mapped",
        len(best),
        "diff",
        len(diff),
        "ambiguities",
        sum(b"N" in reads[k] for k, _, _ in diff),
        "examples",
        diff[:5],
        flush=True,
    )

    assert not diff


with open("bact.fq", "rb") as f:
    reads = {q[1:].split()[0].decode(): s.strip() for q, s, _, _ in zip(f, f, f, f)}
assert len(reads) == 100000
if not Path("distances").exists():
    with mp.get_context("fork").Pool(12) as pool:
        dist = pool.map(eddist, reads.values(), chunksize=100)
    Path("distances").write_bytes(bytes(dist))
exact = dict(zip(reads, Path("distances").read_bytes()))
assert len(exact) == len(reads)
for flv in ("v", "r"):
    for id in (95, 98):
        verify(flv + str(id) + ".sam", 7 if id == 95 else 3)
