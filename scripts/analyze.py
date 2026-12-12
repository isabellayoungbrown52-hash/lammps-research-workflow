#!/usr/bin/env python3
"""Measure visits in a fixed planar slit. Python 3.10+, standard library."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "examples" / "slit.dump.gz"


def read_dump(path, atom_type, dt_fs, side, plane=None, *, boundaries=None):
    """Fixed orthogonal pp pp ff, real units. Keep a stable marker ID set."""
    steps, tracks, signatures, box = [], {}, None, None
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="ascii") as stream:

        def required():
            line = stream.readline()
            if not line:
                raise ValueError("truncated frame")
            return line.strip()

        for head in stream:
            if head.strip() != "ITEM: TIMESTEP":
                raise ValueError("expected ITEM: TIMESTEP")
            step = int(required())
            if steps and (
                step <= steps[-1] or len(steps) > 1 and step - steps[-1] != steps[1] - steps[0]
            ):
                raise ValueError("repeated, missing or irregular step")
            steps.append(step)
            if required() != "ITEM: NUMBER OF ATOMS":
                raise ValueError("missing atom count")
            n = int(required())
            if required().split() != ["ITEM:", "BOX", "BOUNDS", "pp", "pp", "ff"]:
                raise ValueError("only orthogonal pp pp ff supported")
            bounds = tuple(tuple(map(float, required().split())) for _ in range(3))
            if any(len(b) != 2 or not all(map(math.isfinite, b)) or b[0] >= b[1] for b in bounds):
                raise ValueError("invalid bounds")
            if box is not None and bounds != box:
                raise ValueError("changing box")
            box = bounds
            ref = plane if plane is not None else box[2][int(side == "upper")]
            if not box[2][0] <= ref <= box[2][1]:
                raise ValueError("plane outside box")
            header = required().split()
            if header[:2] != ["ITEM:", "ATOMS"]:
                raise ValueError("missing ATOMS header")
            fields = header[2:]
            if len(fields) != len(set(fields)):
                raise ValueError("duplicate field")
            i, j, k = [fields.index(key) for key in ("id", "type", "z")]
            seen = {}
            edge = {}
            if boundaries is not None:
                saved = [fields.index(x) for x in ("x", "y", "z", "vx", "vy", "vz")]
            for _ in range(n):
                row = required().split()
                if len(row) != len(fields):
                    raise ValueError("malformed record")
                ident, kind, z = int(row[i]), int(row[j]), float(row[k])
                if ident in seen or not math.isfinite(z) or not box[2][0] <= z <= box[2][1]:
                    raise ValueError("duplicate id or invalid z")
                seen[ident] = kind
                if boundaries is not None:
                    edge[ident] = (kind, tuple(float(row[m]) for m in saved))
                if kind == atom_type:
                    h = z - ref if side == "lower" else ref - z
                    if h < 0:
                        raise ValueError("negative height: verify plane, marker type and side")
                    tracks.setdefault(ident, []).append(h)
            if signatures is not None and signatures != seen:
                raise ValueError("atom IDs or types changed")
            signatures = seen
            if boundaries is not None:
                if len(steps) == 1:
                    boundaries["first"] = (box, edge)
                boundaries["last"] = (box, edge)
    if len(steps) < 2 or not tracks:
        raise ValueError("need at least two frames and one selected marker")
    area = math.prod(b - a for a, b in box[:2])
    height = box[2][1] - ref if side == "lower" else ref - box[2][0]
    return steps, tracks, (steps[1] - steps[0]) * dt_fs / 1000, area, height, ref


def read_segments(paths, atom_type, dt_fs, side, plane, position_tol=1e-5, velocity_tol=1e-8):
    """Join only matching end/start snapshots, preserving a single copy."""
    if len(paths) == 1:
        return (*read_dump(paths[0], atom_type, dt_fs, side, plane), [])
    steps, tracks, joins = [], {}, []
    previous = None
    for path in paths:
        boundaries = {}
        t, values, delta, a, depth, z = read_dump(
            path, atom_type, dt_fs, side, plane, boundaries=boundaries
        )
        if previous is None:
            steps, tracks, dt, area, height, ref = t, values, delta, a, depth, z
        else:
            box, old = previous
            current, new = boundaries["first"]
            if t[0] != steps[-1] or dt != delta or box != current or old.keys() != new.keys():
                raise ValueError(
                    "segments must share exactly one step, box and IDs, with a common stride"
                )
            error = [0.0, 0.0]
            for i, (kind, xyzv) in new.items():
                if kind != old[i][0]:
                    raise ValueError("segment atom type changed")
                for j, (x, y) in enumerate(zip(xyzv, old[i][1])):
                    d = x - y
                    if not math.isfinite(d):
                        raise ValueError("nonfinite segment boundary")
                    if j < 2:
                        length = box[j][1] - box[j][0]
                        d -= length * round(d / length)
                    error[j // 3] = max(error[j // 3], abs(d))
            if error[0] > position_tol or error[1] > velocity_tol:
                raise ValueError(f"boundary {t[0]} position/velocity mismatch: {error}")
            joins.append(
                {"step": t[0], "max_position_A": error[0], "max_velocity_A_per_fs": error[1]}
            )
            steps.extend(t[1:])
            for i in tracks:
                tracks[i].extend(values[i][1:])
        previous = boundaries["last"]
    return steps, tracks, dt, area, height, ref, joins


def episodes(h, inner, outer):
    """Return (start, end, observed exit, began in first frame) in frame units."""
    start = None
    result = []
    for i, value in enumerate(h):
        if start is None and value < inner:
            start = i
        elif start is not None and value >= outer:
            result.append((start, i, True, start == 0))
            start = None
    if start is not None:
        result.append((start, len(h) - 1, False, start == 0))
    return result


def survival(records, dt, tau):
    """KM at tied frame times. Integrate only to a supported horizon."""
    if not records:
        return [], None
    events = Counter(d for d, hit in records if hit)
    losses = Counter(d for d, hit in records if not hit)
    n, s, last, area = len(records), 1.0, 0.0, 0.0
    table = []
    for tick in sorted(events.keys() | losses.keys()):
        t = tick * dt
        area += s * (min(t, tau) - min(last, tau))
        s *= 1 - events[tick] / n
        table.append((t, n, events[tick], losses[tick], s))
        n -= events[tick] + losses[tick]
        last = t
    if last < tau and not math.isclose(last, tau) and s > 0:
        return table, None
    return table, area


def measure(tracks, dt, core, exit_at, far, tau, area, height, width, rate_start_ps=0.0):
    if not 0 < core < exit_at < far <= height:
        raise ValueError("require 0 < core < exit < far <= available height")
    count = len(next(iter(tracks.values())))
    start_tick = round(rate_start_ps / dt)
    if not 0 <= start_tick < count - 1 or not math.isclose(
        start_tick * dt, rate_start_ps, abs_tol=1e-10
    ):
        raise ValueError("rate start must coincide with a saved frame before the last")
    bins = [0] * math.ceil(height / width)
    exposure = buffered = 0
    rows, obs = [], []
    for ident, h in sorted(tracks.items()):
        exposure += sum(x < core for x in h[start_tick:-1])
        for x in h[:-1]:
            bins[min(len(bins) - 1, int(x / width))] += 1
        for kind, lo, hi in (("escape", core, exit_at), ("visit", exit_at, far)):
            for a, b, hit, left in episodes(h, lo, hi):
                in_rate = kind == "escape" and hit and b > start_tick
                if kind == "escape":
                    buffered += max(0, b - max(start_tick, a))
                rows.append(
                    (kind, ident, a * dt, b * dt, (b - a) * dt, int(hit), int(left), int(in_rate))
                )
                if kind == "visit" and not left:
                    obs.append((b - a, hit))
    n = sum(r[7] for r in rows)
    km, rmst = survival(obs, dt, tau)
    profile = []
    for i, m in enumerate(bins):
        lo, hi = i * width, min(height, (i + 1) * width)
        profile.append((lo, hi, m, m / (area * (hi - lo) * (count - 1))))
    info = {
        "markers": len(tracks),
        "frames": count,
        "frame_ps": dt,
        "span_ps": (count - 1) * dt,
        "area_A2": area,
        "core_fraction": exposure / ((count - 1 - start_tick) * len(tracks)),
        "rate_start_ps": rate_start_ps,
        "buffered_marker_ps": buffered * dt,
        "exits_per_100_buffered_ps": 100 * n / (buffered * dt) if buffered else None,
        "escapes": n,
        "core_marker_ps": exposure * dt,
        "exits_per_100_marker_ps": 100 * n / (exposure * dt) if exposure else None,
        "visits_in_KM": len(obs),
        "right_censored": sum(not hit for _, hit in obs),
        "left_excluded": sum(r[0] == "visit" and r[6] for r in rows),
        "rmst_ps": rmst,
        "tau_ps": tau,
        "core_A": core,
        "exit_A": exit_at,
        "far_A": far,
    }
    return info, rows, km, profile


def write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dump", nargs="?", type=Path, default=DEMO)
    p.add_argument(
        "--next",
        dest="segments",
        type=Path,
        action="append",
        default=[],
        help="additional dump with shared boundary frame and x y z vx vy vz",
    )
    p.add_argument("--type", type=int, dest="marker")
    p.add_argument("--dt-fs", type=float, help="integration step in fs, not dump interval")
    p.add_argument("--side", choices=["lower", "upper"], default="lower")
    p.add_argument("--plane", type=float, help="fixed reference z in A, default = box edge")
    p.add_argument("--core", type=float, default=4.5)
    p.add_argument("--exit", type=float, default=6.0)
    p.add_argument("--far", type=float, default=10.0)
    p.add_argument("--tau", type=float, default=10.0)
    p.add_argument(
        "--rate-start-ps",
        type=float,
        default=0.0,
        help="rate and exposure only, relative to first frame",
    )
    p.add_argument("--width", type=float, default=0.5)
    p.add_argument("--out", type=Path, default=Path("results"))
    args = p.parse_args()
    if args.dump.resolve() == DEMO.resolve():
        if args.marker is None:
            args.marker = 1
        if args.dt_fs is None:
            args.dt_fs = 2.0
    if args.marker is None or args.dt_fs is None:
        p.error("specify --type and --dt-fs for external dumps")
    if not all(math.isfinite(x) and x > 0 for x in (args.dt_fs, args.tau, args.width, args.marker)):
        p.error("expected finite positive dt-fs, tau, width and type")
    if args.out.exists():
        p.error("choose a new --out directory")
    inputs = [args.dump] + args.segments
    steps, tracks, dt, area, height, ref, joins = read_segments(
        inputs, args.marker, args.dt_fs, args.side, args.plane
    )
    info, rows, km, profile = measure(
        tracks,
        dt,
        args.core,
        args.exit,
        args.far,
        args.tau,
        area,
        height,
        args.width,
        args.rate_start_ps,
    )
    digests = []
    for path in inputs:
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1048576), b""):
                digest.update(block)
        digests.append(digest.hexdigest())
    info.update(
        input_sha256=digests[0] if len(inputs) == 1 else digests,
        joins=joins,
        side=args.side,
        plane_A=ref,
        dt_fs=args.dt_fs,
        marker_type=args.marker,
        bin_A=args.width,
        first_step=steps[0],
        last_step=steps[-1],
    )
    args.out.mkdir(parents=True)
    report = json.dumps(info, indent=2, allow_nan=False)
    (args.out / "summary.json").write_text(report + "\n", encoding="utf-8")
    write_csv(
        args.out / "events.csv",
        "kind id start_ps end_ps duration_ps exit_seen first_frame in_rate",
        rows,
    )
    write_csv(args.out / "km.csv", "ps risk exits censored survival", km)
    write_csv(args.out / "density.csv", "low_A high_A count rho_per_A3", profile)
    print(report)


if __name__ == "__main__":
    main()
