import collections
import gzip

counter = collections.Counter()
counts = collections.Counter()
with (
    gzip.open("6k_bacterial_concat.fasta.gz") as g,
    open("b1024.fa", "wb") as a,
    open("ec256.fa", "wb") as b,
):
    for i in range(1024):
        h, s = g.readline(), g.readline()
        assert h.startswith(b">") and not s.startswith(b">") and s.endswith(b"\n")
        sp = b" ".join(h.split()[1:3])
        counter[sp] += 1
        a.write(h + s)
        counts["mixed"] += len(s) - 1
        if sp == b"Escherichia coli" and counter[sp] <= 256:
            b.write(h + s)
            counts["ec"] += len(s) - 1
        if (i + 1) % 64 == 0:
            print(i + 1, counts, counter[b"Escherichia coli"], flush=True)
    assert counter[b"Escherichia coli"] >= 256 and counts["mixed"] > 2**32
    print(counter.most_common(10))
assert counts["mixed"] == 4634097069 and counts["ec"] == 1279336762
