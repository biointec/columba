import mmap
import re
import sys

import edlib


def check(case):
    base = {"tiny": "tiny", "v": "ec256", "r": "ec256", "l": "ec256", "b": "b1024"}[
        case
    ]
    with open(base + ".fa", "rb") as f:
        T = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
        bounds = {}
        offsets = {}
        bases = 0
        while h := T.readline():
            assert h.startswith(b">")
            name = h[1:].split()[0].decode()
            assert name not in bounds
            start = T.tell()
            end = T.find(b"\n", start)
            assert end > start
            bounds[name] = start, end
            offsets[name] = bases
            bases += end - start
            T.seek(end + 1)
    with open("val.fq", "rb") as f:
        reads = {q[1:].split()[0].decode(): s.strip() for q, s, _, _ in zip(f, f, f, f)}
    seen = set()
    n = bad = amb = 0
    best = {}
    beyond = 0
    trans = bytes.maketrans(b"ACGT", b"TGCA")
    with open("val" + case + ".sam") as f:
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
                s = s.translate(trans)[::-1]
            a = b = e = 0
            v = [(int(l), op) for l, op in re.findall(r"(\d+)([MID])", cigar)]
            span = sum(l for l, op in v if op != "I")
            start, end = bounds[r]
            off = start + int(beg) - 1
            assert start <= off and off + span <= end and d <= 7
            if offsets[r] + int(beg) - 1 >= 2**32:
                beyond += 1
            t = T[off : off + span].upper()
            if re.search(b"[^ACGT]", t):
                amb += 1
                continue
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
                if bad < 3:
                    print("invalid", name, r, beg, cigar, d, e)
                bad += 1
            n += 1
    assert seen == set(reads)
    print(case, len(seen), len(best), n, bad, amb, beyond, flush=True)
    if case == "tiny":
        s, e = next(iter(bounds.values()))
        text = T[s:e]
        diff = []
        for name, q in reads.items():
            d = 8
            for t in (q, q.translate(trans)[::-1]):
                dist = edlib.align(t, text, mode="HW", k=7)["editDistance"]
                if dist != -1:
                    d = min(d, dist)
            if d != best.get(name, 8):
                diff.append((name, d, best.get(name, 8)))
        print("tiny exhaustive best discrepancies", len(diff), diff[:3], flush=True)
        assert not diff
    assert not bad


for case in sys.argv[1:]:
    check(case)
