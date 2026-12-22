import struct
import sys
from collections import Counter
from pathlib import Path

idx = sys.argv[1]
a, b = sys.argv[2:4]


def read(f):
    return Counter(line.strip() for line in open(f) if not line.startswith("@PG"))


L = read(a)
R = read(b)
diff = [list((L - R).elements()), list((R - L).elements())]
names = {line.split("\t", 1)[0] for x in diff for line in x}
print("records", list(map(len, diff)), "qnames", len(names))
refnames = []
with open(idx + ".sna", "rb") as f:
    while length := f.read(8):
        refnames.append(f.read(struct.unpack("<Q", length)[0]).decode())
pos = [x[0] for x in struct.iter_unpack("<I", Path(idx + ".pos").read_bytes())]
offs = dict(zip(refnames, pos))
reads = {}
indexes = {}
for i, f in enumerate(["h100.fq", "h100b.fq"]):
    with open(f, "rb") as fq:
        for j, (q, s, _, _) in enumerate(zip(fq, fq, fq, fq), 1):
            q = q[1:].split()[0].decode()
            if q in names:
                reads[q, i] = s.strip()
                indexes[q] = j


def check(lines):
    keep = Counter()
    with open(idx + ".txt.bin", "rb") as ref:
        for line in lines:
            q, flag, r, beg, mq, cigar, mr, mp, tl, *rest = line.split("\t")
            flag = int(flag)
            s = reads[q, int(bool(flag & 128))]
            if flag & 16:
                s = s.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]
            ref.seek(4 + offs[r] + int(beg) - 1)
            assert (
                ref.read(len(s)) == s
                and cigar == str(len(s)) + "M"
                and "NM:i:0" in rest
            )
            keep[q, flag & ~256, r, beg, mq, cigar, mr, mp, tl, tuple(rest[2:])] += 1
            if flag == 99:
                print(q, indexes[q], r, beg, mp, tl, mq)
    return keep


assert check(diff[0]) == check(diff[1])
print("equivalent placements")
