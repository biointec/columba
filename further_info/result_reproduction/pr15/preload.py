import json
import re
import statistics as st
import subprocess as sp
import sys
import time
from pathlib import Path

from measure import cases, cpus

base = Path("preloaded")
base.mkdir(exist_ok=True)


def core(spec, who, i):
    flv, case, threads = spec.split("/")
    tag = spec.replace("/", "_") + "_" + who + "_" + str(i)
    dest = base / (tag + ".json")
    if dest.exists():
        raise FileExistsError(dest)
    ref, files, options = cases[case]
    assert len(files) == 1 and "-F" not in options
    idx = flv + ref
    cmd = (
        [
            "taskset",
            "-c",
            cpus(threads),
            "./core" + flv + who,
            "-r",
            idx,
            "-f",
            files[0] + ".fq",
            "-v",
            "-t",
            threads,
        ]
        + (["-aC"] if flv == "r" else ["-s", "4"])
        + options
        + ["-o", "core.sam"]
    )
    p = sp.run(cmd, stdout=sp.PIPE, stderr=sp.STDOUT, text=True, timeout=240)
    (base / (tag + ".log")).write_text(p.stdout)
    assert p.returncode == 0
    n, m, t = re.search(r"CORE (\d+) (\d+) ([0-9.e+-]+)", p.stdout).groups()
    r = dict(case=spec, build=who, round=i, core=float(t), n=int(n), m=int(m), args=cmd)
    dest.write_text(json.dumps(r) + "\n")
    print(time.strftime("%H:%M:%S"), tag, n, m, t, flush=True)
    return r


def stats(spec, n):
    r = []
    for i in range(n):
        for who in ["main", "head"][:: (-1) ** i]:
            r.append(core(spec, who, i))
    assert len({(a["n"], a["m"]) for a in r}) == 1
    assert (
        r[0]["n"]
        == sum(1 for _ in open(cases[spec.split("/")[1]][1][0] + ".fq", "rb")) // 4
    )
    m, h = ([a["core"] for a in r if a["build"] == who] for who in ("main", "head"))

    def label(t):
        return f"{st.median(t):.3f} [{min(t):.3f}–{max(t):.3f}]"

    print(
        f"| {spec} | {n} | {label(m)} | {label(h)} | {st.median(m) / st.median(h):.2f}× |"
    )


if __name__ == "__main__":
    for s in sys.argv[2:]:
        stats(s, int(sys.argv[1]))
