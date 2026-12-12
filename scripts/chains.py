#!/usr/bin/env python3
"""Mass-weighted dimensions of linear molecules from full-style data and an image-aware dump."""

import argparse
import csv
import itertools
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

import checks
from checks import require


def topology(path):
    checks.audit_data(path, "full")
    masses, ids, groups, graph = {}, {}, defaultdict(set), defaultdict(set)
    section = ""
    with path.open(encoding="utf-8-sig") as stream:
        next(stream)
        for line in stream:
            a = line.split("#", 1)[0].split()
            if not a:
                continue
            if a[0][0].isalpha():
                section = " ".join(a)
            elif section == "Masses":
                masses[int(a[0])] = float(a[1])
            elif section == "Atoms":
                i, mol, kind = map(int, a[:3])
                require(mol > 0, "positive molecule IDs required")
                ids[i] = kind
                groups[mol].add(i)
            elif section == "Bonds":
                i, j = map(int, a[2:4])
                require(i != j and j not in graph[i], "duplicate bond or self-loop")
                graph[i].add(j)
                graph[j].add(i)
    require(all(0 < masses.get(k, 0) < math.inf for k in ids.values()), "invalid or missing masses")
    chains = {}
    for mol, atoms in sorted(groups.items()):
        ends = sorted(i for i in atoms if len(graph[i]) == 1)
        require(len(ends) == 2, "expected two ends per molecule; use unbranched chains")
        order = [ends[0]]
        seen = set(order)
        while order[-1] != ends[-1]:
            options = graph[order[-1]] - seen
            require(len(options) == 1, "cycle, branch or incomplete chain")
            j = next(iter(options))
            require(j in atoms, "bond across molecules")
            order.append(j)
            seen.add(j)
        require(seen == atoms, "disconnected chain")
        chains[mol] = (order, [masses[ids[i]] for i in order])
    return ids, chains


def dimensions(points, weights):
    total = math.fsum(weights)
    center = [math.fsum(w * x for w, x in zip(weights, col)) / total for col in zip(*points)]
    rg2 = math.fsum(w * math.dist(p, center) ** 2 for w, p in zip(weights, points)) / total
    return math.sqrt(rg2), math.dist(points[0], points[-1])


def analyze(data, dump, dt_fs, skip, out):
    require(0 < dt_fs < math.inf and skip >= 0, "invalid timestep or skip")
    ids, chains = topology(data)
    info = checks.scan(dump)
    require(
        info["boundary"] == ["pp"] * 3 and info["frames"] > skip, "need retained periodic frames"
    )
    require(not out.exists(), "choose an unused output path")
    out.mkdir(parents=True)
    with (
        (out / "chains.csv").open("w", encoding="utf-8", newline="") as detail,
        (out / "means.csv").open("w", encoding="utf-8", newline="") as means,
    ):
        a, b = csv.writer(detail), csv.writer(means)
        a.writerow(["step", "time_ps", "molecule", "beads", "rg_A", "ree_A"])
        b.writerow(["step", "time_ps", "chains", "mean_rg_A", "mean_ree_A"])
        for f, (step, _, box, atoms) in enumerate(checks.frames(dump, unwrap=True)):
            if f < skip:
                continue
            require(
                {i: t for i, (t, _) in atoms.items()} == ids, "mismatched data and dump IDs/types"
            )
            t = (step - info["first_step"]) * dt_fs / 1000
            rg, ree = [], []
            for mol, (order, mass) in chains.items():
                points = [atoms[i][1] for i in order]
                for p, q in itertools.pairwise(points):
                    require(
                        all(abs(x - y) < (hi - lo) / 2 for x, y, (lo, hi) in zip(p, q, box)),
                        "ambiguous bond across box; check image flags",
                    )
                r, e = dimensions(points, mass)
                a.writerow([step, t, mol, len(order), r, e])
                rg.append(r)
                ree.append(e)
            b.writerow([step, t, len(chains), statistics.fmean(rg), statistics.fmean(ree)])
    meta = {
        "chains": len(chains),
        "frames": info["frames"] - skip,
        "dt_fs": dt_fs,
        "skip_frames": skip,
        "time_origin_step": info["first_step"],
        "averaging": "arithmetic mean over molecules, mass-weighted Rg per chain",
    }
    (out / "summary.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return meta


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("dump", type=Path)
    p.add_argument("--dt-fs", type=float, required=True)
    p.add_argument("--skip-frames", type=int, default=0)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    print(json.dumps(analyze(a.data, a.dump, a.dt_fs, a.skip_frames, a.out), indent=2))
