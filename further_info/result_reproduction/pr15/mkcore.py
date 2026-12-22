import shlex
import subprocess as sp
import sys
from pathlib import Path

here = Path.cwd()
for build in sys.argv[1:]:
    b = Path(build)
    d = b / "CMakeFiles/columba.dir"
    flags = shlex.split(
        " ".join(
            l.split("=", 1)[1]
            for l in (d / "flags.make").read_text().splitlines()
            if l.startswith("CXX_")
        )
    )
    args = shlex.split((d / "link.txt").read_text())
    src = here / build[1:] / "src"
    out = here / ("core" + build)
    sp.run(
        [
            args[0],
            *flags,
            "-I" + str(src),
            "-c",
            str(here / "core.cpp"),
            "-o",
            str(out) + ".o",
        ],
        cwd=b,
        check=True,
    )
    args[args.index("CMakeFiles/columba.dir/src/parallel.cpp.o")] = str(out) + ".o"
    args[args.index("columba")] = str(out)
    sp.run(args, cwd=b, check=True)
