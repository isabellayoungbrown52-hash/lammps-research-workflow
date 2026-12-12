#!/usr/bin/env python3
"""Compare the identities of waters at two endpoints, after H-bond detection."""

import argparse
import json
import math
from pathlib import Path

DEMO = Path(__file__).resolve().parents[1] / "examples" / "bridges.json"


def hbond(donor, hydrogen, acceptor, xy, radius=3.5, half_angle=30.0):
    """Fixed orthogonal slit, x/y periodic. Angle H-D-A has vertex D."""
    if len(xy) != 2 or any(not math.isfinite(x) or x <= 0 for x in xy):
        raise ValueError("need positive x,y box lengths")
    if not 0 <= half_angle <= 180 or not 0 < radius < min(xy) / 2:
        raise ValueError("check angle and cutoff against half-box")

    def displacement(point):
        if len(point) != 3 or len(donor) != 3:
            raise ValueError("expected 3D positions")
        v = [p - d for p, d in zip(point, donor)]
        if not all(map(math.isfinite, v)):
            raise ValueError("nonfinite position")
        for i, length in enumerate(xy):
            v[i] -= length * round(v[i] / length)
        return v

    dh, da = displacement(hydrogen), displacement(acceptor)
    r, bond = math.hypot(*da), math.hypot(*dh)
    if not r * bond:
        raise ValueError("coincident sites")
    cosine = sum(a * b for a, b in zip(dh, da)) / (r * bond)
    return r <= radius and cosine >= math.cos(math.radians(half_angle)) - 1e-12


def shortest(edges):
    """S is one solute. T represents the surface. W... labels persistent water IDs."""
    graph = {"S": set(), "T": set()}
    for a, b in edges:
        if a == b or not all(x in ("S", "T") or x.startswith("W") and len(x) > 1 for x in (a, b)):
            raise ValueError("edges require distinct S, T or W... nodes")
        graph.setdefault(a, set()).add(b)
        graph.setdefault(b, set()).add(a)
    if "T" in graph["S"]:
        return "direct", set()
    shared = graph["S"] & graph["T"]
    if shared:
        return "one", shared
    pairs = [(a, b) for a in graph["S"] for b in graph[a] & graph["T"]]
    if pairs:
        return "two", {w for pair in pairs for w in pair}
    return "none", set()


def compare(frames, lag):
    if lag <= 0 or lag >= len(frames):
        raise ValueError("lag must be positive and smaller than the frame count")
    states = [shortest(edges) for edges in frames]
    pairs = []
    for i, ((_, a), (_, b)) in enumerate(zip(states, states[lag:])):
        if a:
            pairs.append(
                {
                    "start": i,
                    "end": i + lag,
                    "both": bool(b),
                    "disjoint": a.isdisjoint(b) if b else None,
                    "jaccard": len(a & b) / len(a | b) if b else None,
                }
            )
    both = sum(row["both"] for row in pairs)
    diff = sum(row["disjoint"] is True for row in pairs)
    return {
        "states": [(k, sorted(w)) for k, w in states],
        "pairs": pairs,
        "eligible": len(pairs),
        "both": both,
        "disjoint": diff,
        "recurrence": both / len(pairs) if pairs else None,
        "replacement_given_both": diff / both if both else None,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, nargs="?", default=DEMO)
    parser.add_argument("--lag", type=int, default=2, help="frames")
    args = parser.parse_args()
    print(
        json.dumps(compare(json.loads(args.file.read_text(encoding="utf-8")), args.lag), indent=2)
    )
