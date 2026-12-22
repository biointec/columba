with open("ec256.fa") as f, open("tiny.fa", "w") as g:
    h = f.readline()
    print(h.strip())
    g.write(h)
    s = f.readline()[:900000]
    assert len(s) == 900000
    print(set(s))
    g.write(s + "\n")
