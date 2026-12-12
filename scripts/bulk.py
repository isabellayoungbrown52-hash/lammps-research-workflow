#!/usr/bin/env python3
"""Same-type RDF and multi-origin self MSD for small fixed periodic boxes."""

import argparse
import csv
import json
import math
from pathlib import Path

import checks
from checks import require


def analyze(path, kind, dt_fs, bins, skip, max_lag):
    require(
        kind > 0 and bins > 0 and 0 < dt_fs < math.inf and skip >= 0 and max_lag >= 1,
        "invalid arguments",
    )
    history, counts = [], [0] * bins
    info = checks.scan(path)
    require(info["boundary"] == ["pp"] * 3, "bulk analysis requires pp pp pp")
    require(info["frames"] > skip + 1, "need at least two retained frames")
    step0 = None
    for i, (step, _, box, atoms) in enumerate(checks.frames(path, unwrap=True)):
        if i < skip:
            continue
        if step0 is None:
            step0 = step
            lengths = [hi - lo for lo, hi in box]
            volume = math.prod(lengths)
            stop = min(lengths) / 2
            dr = stop / bins
            ids = sorted(j for j, (k, _) in atoms.items() if k == kind)
            n = len(ids)
            require(n >= 2, "need at least two atoms of this type")
        coordinates = [atoms[j][1] for j in ids]
        history.append(coordinates)
        for a, point in enumerate(coordinates):
            for other in coordinates[:a]:
                d = [p - q for p, q in zip(point, other)]
                r = math.hypot(*(x - l * round(x / l) for x, l in zip(d, lengths)))
                if r < stop:
                    counts[min(int(r / dr), bins - 1)] += 2
    m = len(history)
    cumulative = 0
    rdf = []
    for j, c in enumerate(counts):
        shell = (4 * math.pi / 3) * dr**3 * ((j + 1) ** 3 - j**3)
        cumulative += c
        rdf.append(
            (j * dr, (j + 1) * dr, c, c * volume / (m * n * (n - 1) * shell), cumulative / (m * n))
        )
    msd = []
    for lag in range(1, min(max_lag + 1, m)):
        ss = [0.0, 0.0, 0.0]
        for k in range(m - lag):
            for a, b in zip(history[k], history[k + lag]):
                for dim in range(3):
                    ss[dim] += (a[dim] - b[dim]) ** 2
        v = [x / ((m - lag) * n) for x in ss]
        msd.append((lag * info["stride"] * dt_fs / 1000, m - lag, *v, sum(v)))
    meta = {
        "marker_type": kind,
        "markers": n,
        "retained_frames": m,
        "first_step": step0,
        "frame_ps": info["stride"] * dt_fs / 1000,
        "volume_A3": volume,
        "cutoff_A": stop,
        "drift_removed": False,
        "normalization": "ordered pairs, finite N, no intramolecular exclusions",
    }
    return meta, rdf, msd


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dump", type=Path)
    p.add_argument("--type", type=int, required=True)
    p.add_argument("--dt-fs", type=float, required=True)
    p.add_argument("--skip-frames", type=int, default=0)
    p.add_argument("--bins", type=int, default=100)
    p.add_argument("--max-lag", type=int, default=100)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    require(not a.out.exists(), "choose an unused output path")
    meta, rdf, msd = analyze(a.dump, a.type, a.dt_fs, a.bins, a.skip_frames, a.max_lag)
    a.out.mkdir(parents=True)
    for name, header, rows in [
        ("rdf", "lo_A hi_A ordered_pairs g_r coordination", rdf),
        ("msd", "lag_ps origins x_A2 y_A2 z_A2 total_A2", msd),
    ]:
        with (a.out / (name + ".csv")).open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(header.split())
            w.writerows(rows)
    report = json.dumps(meta, indent=2)
    (a.out / "summary.json").write_text(report + "\n", encoding="utf-8")
    print(report)
