"""One mapper at a time. Case names e.g. v/b64.96/18/R."""

import hashlib
import json
import os
import re
import signal
import subprocess as sp
import time
from pathlib import Path


def add(label, ref, files, options):
    cases[label] = ref, files.split(), options.split()


cases = {}
for k in ["tiny", "b64", "b1024", "ec256"]:
    for t in (95, 96, 98):
        add(f"{k}.{t}", k, "bact", f"-I {t}")
        add(f"{k}10.{t}", k, "bact10", f"-I {t}")
        add(f"{k}m.{t}", k, "bact.full", f"-I {t}")
add("miss", "b64", "off", "-I 96")
add("offref", "chr", "bact10", "-I 98")
add("off92", "chr", "bact10", "-I 92")
for k in ("dna", "rna"):
    add(k, k, k + "1 " + k + "2", "-I 97 -nU")
    add(k + "1", k, k + "1", "-I 97 -nU")
add("sparse", "rna", "rna1 rna2", "-I 97 -nU -K 11")
for t in (89, 92, 94, 95, 96, 98, 100):
    for label, reads in [
        ("chr", "chr"),
        ("exact40", "c40"),
        ("chr10", "c10"),
        ("pairs", "c10"),
        ("pairs100", "chr"),
        ("hg", "h100"),
        ("hg25", "h25"),
        ("pe", "h100"),
        ("pe25", "h25"),
        ("million", "human"),
        ("short", "ill"),
    ]:
        pe = {"pe": "h100b", "pe25": "h25b", "pairs": "c10b", "pairs100": "chr2"}.get(
            label
        )
        add(
            f"{label}.{t}",
            "chr" if label.startswith(("chr", "exact", "pairs")) else "hg",
            reads,
            f"-I {t}" + (" -F " + pe + ".fq" if pe else ""),
        )
for t in (75, 78, 80, 88, 90):
    for f in ("pac20", "pac1", "pac5", "pac100", "pac100k"):
        add(f"{f}.{t}", "hg", f, f"-I {t}")
for t in (2, 4, 6, 8):
    add(f"all{t}", "chr", "c20", f"-a all -e {t}")
add("pacAll", "hg", "pac100k", "-a all -e 4")
out = Path("res")


def cpus(threads):
    allowed = sorted(os.sched_getaffinity(0))
    if int(threads) > len(allowed):
        raise ValueError(f"{threads} CPUs requested, only {len(allowed)} available")
    return os.environ.get("CPUS" + threads, ",".join(map(str, allowed[: int(threads)])))


def digest(sam, h, ordered):
    if ordered:
        with sam.open("rb") as f:
            for line in f:
                if not line.startswith(b"@PG\t"):
                    h.update(line)
                if not line.startswith(b"@"):
                    break
            for b in iter(lambda: f.read(2**20), b""):
                h.update(b)
    else:
        env = dict(os.environ, LC_ALL="C")
        with sp.Popen(
            ["sort", "--parallel=2", "-S", "2G", "-T", ".", str(sam)],
            stdout=sp.PIPE,
            env=env,
        ) as proc:
            for line in proc.stdout:
                if not line.startswith(b"@PG\t"):
                    h.update(line)
        if proc.returncode:
            raise RuntimeError("sort")


def run(spec, who, i):
    out.mkdir(exist_ok=True)
    flv, case, threads, order = spec.split("/")
    if flv not in ("v", "l", "r", "z") or order not in ("R", "D"):
        raise ValueError(spec)
    tag = spec.replace("/", "_") + "_" + who + "_" + str(i)
    dest = out / (tag + ".json")
    if dest.exists():
        raise FileExistsError(f"Existing measurement {dest}, use a fresh directory")
    ref, files, options = cases[case]
    idx = flv + ref
    if flv == "z":
        idx = "r" + ref
    digestor = hashlib.sha256()
    rss = wall = mapping = mapped = hits = nodes = verif = size = cpu = 0
    argslist = []
    for f in files:
        isOrd = order == "R"
        sam = Path("out.sam")
        if sam.exists():
            raise FileExistsError(sam)
        exe = ("r" if flv == "z" else flv) + who + "/columba"
        cmd = (
            [
                "/usr/bin/time",
                "-f",
                "PEAK_KiB %M CPU %U %S",
                "taskset",
                "-c",
                cpus(threads),
                exe,
                "-r",
                idx,
                "-f",
                f + ".fq",
                "-v",
                "-t",
                threads,
            ]
            + (["-aC"] if flv == "r" else [] if flv == "z" else ["-s", "4"])
            + (["-R"] if isOrd else [])
            + options
            + ["-o", str(sam)]
        )
        argslist.append(cmd)
        start = time.monotonic()
        p = sp.Popen(
            cmd, stdout=sp.PIPE, stderr=sp.STDOUT, text=True, start_new_session=True
        )
        try:
            txt = p.communicate(timeout=int(os.environ.get("LIMIT", "360")))[0]
        except sp.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            txt = p.communicate()[0]
            print("TIMEOUT", tag, time.monotonic() - start, flush=True)
        wall += time.monotonic() - start
        (out / (tag + "." + f + ".log")).write_text(txt)
        if p.returncode or "[ERROR]" in txt:
            raise RuntimeError((tag, p.returncode, txt[-650:]))

        def get(r, default=None, txt=txt):
            m = re.search(r, txt)
            if not m and default is None:
                raise ValueError((r, txt[-800:]))
            return m[1] if m else default

        rss = max(rss, int(get(r"PEAK_KiB (\d+)")) / 1024)
        cpu += sum(
            map(float, re.search(r"PEAK_KiB \d+ CPU ([\d.]+) ([\d.]+)", txt).groups())
        )
        mapping += float(get(r"mapping threads finished mapping in ([0-9.]+)s"))
        mapped += int(get(r"Mapped (?:reads|pairs): (\d+)"))
        hits += int(get(r"Total no. matches\s*: (\d+)"))
        nodes += int(get(r"Total no. Nodes: (\d+)", 0))
        verif += int(get(r"In text verification procedures (\d+)", 0))
        size += sam.stat().st_size
        digest(sam, digestor, isOrd)
        if case.startswith("pe") and os.getenv("KEEP_SAM"):
            import shutil

            shutil.copyfile(sam, tag + ".sam")
        sam.unlink()
    r = dict(
        case=spec,
        build=who,
        round=i,
        wall=round(wall, 6),
        worker=round(mapping, 6),
        rss=rss,
        cpu=round(cpu, 4),
        mapped=mapped,
        hits=hits,
        n=nodes,
        v=verif,
        sha=digestor.hexdigest(),
        size=size,
        args=argslist,
    )
    dest.write_text(json.dumps(r) + "\n")
    print(
        time.strftime("%H:%M:%S"),
        tag,
        r["wall"],
        r["worker"],
        round(rss),
        mapped,
        hits,
        r["sha"][:10],
        flush=True,
    )
    return r


def group(spec, rounds, builds):
    outputs = []
    for i in range(rounds):
        order = (
            builds[:: (-1) ** i]
            if len(builds) == 2
            else builds[i % 3 :] + builds[: i % 3]
        )
        for b in order:
            r = run(spec, b, i)
            outputs.append(r)
            if any(r[k] != outputs[0][k] for k in ("sha", "mapped", "hits")):
                raise RuntimeError("Output mismatch " + spec + " " + b + " " + str(i))
    return outputs


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rounds", type=int)
    parser.add_argument("builds", choices=["main,head", "main,old,head"])
    parser.add_argument("specs", nargs="+")
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("rounds must be positive")
    for spec in args.specs:
        group(spec, args.rounds, args.builds.split(","))
