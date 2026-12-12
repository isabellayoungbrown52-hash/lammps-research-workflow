"""Build the four examples and collect numerical inputs for the README figures."""

import argparse
import json
import subprocess
import sys
from pathlib import Path

from checks import require
from demo import SCRIPTS, run


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--lmp")
    a = p.parse_args()
    base = a.out.resolve()
    extra = ["--lmp", a.lmp] if a.lmp else []
    base.mkdir(parents=True)
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "demo.py"),
            "--out",
            str(base / "demo"),
            "--threads",
            str(a.threads),
            *extra,
        ],
        check=True,
    )
    for model, steps in [("fcc", 2000), ("chain", 4000)]:
        folder = base / model
        run("build", model, "--steps", steps, "--stride", 100, "--out", folder)
        run("run", folder, "--threads", a.threads, *extra)
        result = run("verify", folder)
        require(result["numerics"] == "passed", str(result["warnings"]))
        print(model, result["trajectory"], flush=True)
    run(
        base / "fcc" / "traj.dump",
        "--type",
        1,
        "--dt-fs",
        2,
        "--bins",
        162,
        "--out",
        base / "crystal",
        tool="bulk.py",
    )
    run(
        base / "chain" / "chain.data",
        base / "chain" / "traj.dump",
        "--dt-fs",
        1,
        "--out",
        base / "size",
        tool="chains.py",
    )
    wall = run("--out", base / "wall", tool="analyze.py")
    print(json.dumps({"slit_frames": wall["frames"], "exits": wall["escapes"]}))
    print("To render, run", 'node scripts/gallery.cjs "' + str(base) + '"')


if __name__ == "__main__":
    main()
