"""Run and verify two short SPC/E segments. No packages beyond Python + LAMMPS."""

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import checks

SCRIPTS = Path(__file__).resolve().parent


def run(*args, tool="md.py"):
    command = [sys.executable, str(SCRIPTS / tool), *map(str, args)]
    p = subprocess.run(
        command,
        check=False,
        text=True,
        encoding="utf-8",
        capture_output=True,
        env=dict(os.environ, PYTHONUTF8="1"),
    )
    if p.returncode:
        raise SystemExit(p.stderr or p.stdout or "LAMMPS command failed")
    return json.loads(p.stdout)


def plot(path, panels):
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1320" height="442" viewBox="0 0 1320 442">',
        '<rect width="1320" height="442" rx="12" fill="#f4f7f8"/>',
        '<g font-family="Arial,sans-serif" fill="#153346">',
    ]
    for col, (title, unit, points, color) in enumerate(panels):
        left = 62 + col * 435
        bottom = 351
        mag = max(v for _, v in points) or 1
        low = min(v for _, v in points) * 0.98 if col == 0 else 0.0
        high = mag * 1.02
        xmax = max(x for x, _ in points)

        def X(x, left=left, xmax=xmax):
            return left + 340 * x / xmax

        def Y(y, bottom=bottom, low=low, high=high):
            return bottom - 241 * (y - low) / (high - low)

        svg.append(f'<text x="{left}" y="61" font-size="24" font-weight="bold">{title}</text>')
        for i in range(5):
            tick = low + (high - low) * i / 4
            y = Y(tick)
            svg.append(f'<path d="M {left} {y} h 340" stroke="#c7d4db"/>')
            svg.append(
                f'<text x="{left - 8}" y="{y + 5}" text-anchor="end" font-size="16">{tick:.3g}</text>'
            )
        for i in range(5):
            val = xmax * i / 4
            svg.append(
                f'<text x="{X(val)}" y="379" text-anchor="middle" font-size="16">{val:.2g}</text>'
            )
        line = " ".join(f"{X(x):.2f},{Y(y):.2f}" for x, y in points)
        svg.append(
            f'<polyline points="{line}" stroke="{color}" stroke-width="3.4" stroke-linejoin="round" fill="none"/>'
        )
        svg.append(f'<text x="{left + 340}" y="412" text-anchor="end" font-size="18">{unit}</text>')
    svg.append("</g></svg>")
    path.write_text("\n".join(svg) + "\n", encoding="utf-8")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--lmp")
    a = p.parse_args()
    extra = ["--lmp", a.lmp] if a.lmp else []
    doctor = run("doctor", *extra)
    print(doctor["version"], flush=True)
    if not all(doctor["styles"][s] for s in ["shake", "pppm", "nvt", "lj/cut/coul/long"]):
        raise SystemExit("Missing SPC/E dependencies. Check md.py doctor.")
    out = a.out.resolve()
    out.mkdir(parents=True)
    A, B, C = [out / k for k in ("water", "continued", "oxygen")]
    run("build", "spce", "--steps", 1000, "--stride", 10, "--out", A)
    for case in (A, B):
        if case == B:
            run("resume", A, "--steps", 200, "--out", B)
        result = run("run", case, "--threads", a.threads, *extra)
        checks.require(result["numerics"] == "passed", str(result["warnings"]))
        verified = run("verify", case)
        print(case.name, verified["trajectory"], flush=True)
    run(A / "traj.dump", "--type", 1, "--dt-fs", 1, "--max-lag", 50, "--out", C, tool="bulk.py")

    def xy(name, x, y):
        with (C / name).open(encoding="utf-8") as f:
            return [(x(r), float(r[y])) for r in csv.DictReader(f)]

    rows, _, _ = checks.thermo(A / "native.log")
    temps = {r["Step"] / 1000: r["Temp"] for r in rows}
    plot(
        out / "report.svg",
        [
            ("Temperature (K)", "time (ps)", list(temps.items()), "#007f80"),
            (
                "O–O radial distribution",
                "r (Å)",
                xy("rdf.csv", lambda r: (float(r["lo_A"]) + float(r["hi_A"])) / 2, "g_r"),
                "#3459a1",
            ),
            (
                "O self MSD (Å²)",
                "lag (ps)",
                xy("msd.csv", lambda r: float(r["lag_ps"]), "total_A2"),
                "#be501b",
            ),
        ],
    )
    print("Raw restart deltas:", verified["continuity"])
    print("First 1 ps after warm-up. Diagnostic only:", out / "report.svg")


if __name__ == "__main__":
    main()
