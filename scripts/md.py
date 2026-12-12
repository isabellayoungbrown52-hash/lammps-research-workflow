#!/usr/bin/env python3
"""Create, stage, execute, verify and continue CPU LAMMPS cases. Python 3.10+."""

import argparse
import collections
import hashlib
import itertools
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import checks
import systems
from checks import require


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(1048576), b""):
            h.update(buf)
    return h.hexdigest()


def save(file, obj):
    tmp = file.with_suffix(".tmp")
    tmp.write_text(
        json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
    )
    tmp.replace(file)


def load(file):
    return json.loads(file.read_text(encoding="utf-8"))


def executable(name):
    value = (
        name
        or os.environ.get("LAMMPS_EXE")
        or next((n for n in ("lmp", "lmp_serial", "lmp_mpi") if shutil.which(n)), None)
    )
    exe = shutil.which(value) if value else None
    require(exe, "LAMMPS missing, set LAMMPS_EXE or use --lmp")
    return str(Path(exe).resolve())


def doctor(name):
    exe = executable(name)
    p = subprocess.run(
        [exe, "-h"], capture_output=True, text=True, errors="replace", timeout=40, check=False
    )
    require(not p.returncode, p.stderr[-500:])
    return {
        "lmp": exe,
        "version": next((s for s in p.stdout.splitlines() if s.strip()), ""),
        "python": sys.version.split()[0],
        "packmol": shutil.which("packmol"),
        "styles": {
            s: s in p.stdout.split()
            for s in ["shake", "pppm", "lj/cut/coul/long", "wall/lj93", "nvt", "lj/cut", "harmonic"]
        },
    }


def local(folder, name):
    path = (folder / name).resolve()
    require(
        not Path(name).is_absolute()
        and path.is_relative_to(folder.resolve())
        and path != folder.resolve(),
        "expected a path inside the case: " + str(name),
    )
    return path


def manifest(folder, cfg, files):
    cfg["input_sha256"] = {p: digest(local(folder, p)) for p in files}
    save(folder / "case.json", cfg)
    return cfg


def check_inputs(folder, cfg):
    for name, expected in cfg["input_sha256"].items():
        require(
            digest(local(folder, name)) == expected,
            "input changed: " + name + "; create a fresh case",
        )
    require(cfg["input"] in cfg["input_sha256"], "missing input fingerprint")


def build(args, previous=None):
    target = args.out.resolve()
    if previous is None:
        require(6 <= args.cells <= 30 and 0 < args.seed < 900000000, "check cells (6..30) and seed")
        n = args.cells
        atoms, temp, dt = {
            "spce": (3 * n**3, 300.0, 1.0),
            "slit": (180, 150.0, 2.0),
            "fcc": (4 * n**3, 40.0, 2.0),
            "chain": (n**3, 150.0, 1.0),
        }[args.model]
        if args.temperature is not None:
            temp = args.temperature
        if args.dt_fs is not None:
            dt = args.dt_fs
        require(
            0 < temp < math.inf and 0 < dt < math.inf, "temperature and timestep must be positive"
        )
        cfg = {
            "model": args.model,
            "temperature_K": temp,
            "dt_fs": dt,
            "seed": args.seed,
            "cells": n if args.model != "slit" else None,
            "atoms": atoms,
            "start": 0,
            "stride": args.stride,
            "input": "run.in",
            "dump": "traj.dump",
            "restart": "final.restart",
        }
    else:
        previous = previous.resolve()
        cfg = load(previous / "case.json")
        require(
            cfg["model"] in ("spce", "slit", "fcc", "chain"),
            "use a reviewed restart deck for custom models",
        )
        accepted = load(previous / "verified.json")
        result = verify(previous, cfg)
        require(accepted["output_sha256"] == result["output_sha256"], "source outputs changed")
        require(
            result["numerics"] == "passed", "review source warnings before creating a continuation"
        )
        cfg["start"] = cfg["end"]
        cfg["parent_manifest_sha256"] = digest(previous / "case.json")
        cfg["parent_engine"] = load(previous / "state.json")["engine_sha256"]
    require(
        cfg["stride"] > 0 and args.steps > 0 and args.steps % cfg["stride"] == 0,
        "steps must be a positive multiple of stride",
    )
    cfg.update(steps=args.steps, end=cfg["start"] + args.steps)
    target.mkdir(parents=True)
    if previous:
        shutil.copyfile(previous / "final.restart", target / "start.restart")
        # Only the last frame is needed for the continuity check.
        tail = collections.deque(maxlen=cfg["atoms"] + 9)
        with (previous / "traj.dump").open("rb") as f:
            tail.extend(f)
        (target / "parent.dump").write_bytes(b"".join(tail))
    files = systems.prepare(target, cfg, bool(previous))
    if previous:
        files.append("parent.dump")
    if cfg["model"] in ("spce", "chain") and not previous:
        path = "water.data" if cfg["model"] == "spce" else "chain.data"
        audit = checks.audit_data(target / path, "full")
        require(
            audit["atoms"] == cfg["atoms"] and abs(audit["net_charge_e"]) < 1e-7,
            "invalid topology",
        )
    return manifest(target, cfg, files)


def stage(args):
    source, target = args.source.resolve(), args.out.resolve()
    cfg = {
        "model": "custom",
        "input": args.input,
        "start": args.start,
        "end": args.end,
        "atoms": args.atoms,
        "stride": args.stride,
        "dump": args.dump,
        "restart": args.restart,
    }
    require(
        args.end > args.start
        and args.atoms > 0
        and args.stride > 0
        and (args.end - args.start) % args.stride == 0,
        "check start, end, atoms and stride",
    )
    files = list(dict.fromkeys([args.input] + args.file))
    reserved = [
        args.dump,
        args.restart,
        "case.json",
        "state.json",
        "verified.json",
        "screen.txt",
        "native.log",
    ]
    paths = [local(target, n) for n in files + reserved]
    require(len(set(paths)) == len(paths), "input and output filenames overlap")
    for name in files:
        require(local(source, name).is_file(), "missing dependency " + name)
    target.mkdir(parents=True)
    for name in files:
        to = local(target, name)
        to.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(local(source, name), to)
    return manifest(target, cfg, files)


def status(folder, cfg):
    state = (
        load(folder / "state.json") if (folder / "state.json").exists() else {"phase": "prepared"}
    )
    steps, warnings, errors = checks.thermo(folder / "native.log")
    state.update(
        target=cfg["end"],
        last_thermo=steps[-1] if steps else None,
        warnings=warnings,
        errors=errors,
        verified_file=(folder / "verified.json").exists(),
    )
    if state["phase"] == "running":
        state["note"] = (
            "Last recorded launch. Confirm live PID, start time and advancing log before claiming progress."
        )
    return state


def verify(folder, cfg):
    check_inputs(folder, cfg)
    state = load(folder / "state.json")
    require(state.get("returncode") == 0, "engine did not return success")
    require(
        state["manifest_sha256"] == digest(folder / "case.json"), "manifest changed since launch"
    )
    data, warnings, errors = checks.thermo(folder / "native.log")
    require(data and not errors, "LAMMPS errors or missing thermo")
    require(
        data[0]["Step"] == cfg["start"] and data[-1]["Step"] == cfg["end"],
        "unexpected first/last thermo step",
    )
    require(
        all(r.get("Atoms") == cfg["atoms"] for r in data), "thermo needs matching Step and Atoms"
    )
    require(
        all(b["Step"] >= a["Step"] for a, b in itertools.pairwise(data)), "step reset inside run"
    )
    require(
        not any(
            re.search(
                r"lost atoms|missing atoms|inconsistent image|shake determinant|non-numeric",
                w,
                re.IGNORECASE,
            )
            for w in warnings
        ),
        "review LAMMPS warnings",
    )
    restart = local(folder, cfg["restart"])
    require(restart.stat().st_size > 0, "empty final checkpoint")
    stats = checks.scan(
        local(folder, cfg["dump"]),
        cfg["start"],
        cfg["end"],
        cfg["stride"],
        cfg["atoms"],
        cfg["model"] == "spce",
    )
    out = {
        "numerics": "review_warnings" if warnings else "passed",
        "warnings": warnings,
        "trajectory": stats,
        "first": data[0],
        "last": data[-1],
        "elapsed_s": state["elapsed_s"],
    }
    if cfg["model"] in ("spce", "fcc") and not cfg["start"]:
        warm, ww, we = checks.thermo(folder / "warmup.log")
        require(
            warm
            and not we
            and warm[-1]["Step"] == 2000
            and all(r["Atoms"] == cfg["atoms"] for r in warm),
            "incomplete warm-up",
        )
        out["warmup"] = {
            "steps": 2000,
            "dt_fs": 0.5 if cfg["model"] == "spce" else cfg["dt_fs"],
            "max_recorded_K": max(r["Temp"] for r in warm),
        }
        out["warnings"].extend(ww)
    if cfg["model"] != "custom":
        limit = cfg["temperature_K"]
        if any(not limit * 0.5 <= r["Temp"] <= limit * 1.5 for r in data):
            out["warnings"].append(
                "production temperature excursion; inspect initialization and stability"
            )
    if "parent_manifest_sha256" in cfg:
        out["continuity"] = checks.continuity(folder / "parent.dump", folder / "restored.dump")
        projection = 1e-5 if cfg["model"] == "spce" else 1e-7
        out["post_run0"] = checks.continuity(
            folder / "restored.dump", folder / "initial.dump", projection
        )
        # Raw checkpoint coordinates must be sampled before SHAKE initializes.
        # Only classify this warning after both comparisons have succeeded.
        known = [
            w
            for w in warnings
            if w.startswith("WARNING: Calling write_dump before a full system init")
        ]
        if len(known) == 1:
            out["pre_init_snapshot_notice"] = known[0]
            warnings.remove(known[0])
    out["numerics"] = "review_warnings" if warnings else "passed"
    for key in ("Temp", "c_Tmobile", "TotEng", "Press"):
        values = [row[key] for row in data if key in row]
        if values:
            out[key] = {"min": min(values), "max": max(values)}
    names = [cfg["dump"], cfg["restart"], "native.log", "screen.txt"]
    if "continuity" in out:
        names.append("restored.dump")
    if "warmup" in out:
        names.append("warmup.log")
    if cfg["model"] != "custom":
        names.extend(["initial.dump", "final.data"])
        final = checks.audit_data(
            folder / "final.data", "full" if cfg["model"] in ("spce", "chain") else "atomic"
        )
        require(
            final["atoms"] == cfg["atoms"] and abs(final["net_charge_e"] or 0) < 1e-7,
            "final.data mismatch",
        )
        out["final_data"] = final
    out["output_sha256"] = {n: digest(local(folder, n)) for n in names}
    return out


def run(folder, cfg, args):
    check_inputs(folder, cfg)
    exe = executable(args.lmp)
    require(args.threads > 0, "invalid thread count")
    require(
        not any(
            (folder / n).exists()
            for n in ["native.log", "screen.txt", "verified.json", cfg["dump"], cfg["restart"]]
        ),
        "existing outputs; use a fresh case",
    )
    env = dict(
        os.environ,
        OMP_NUM_THREADS=str(args.threads),
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        BLIS_NUM_THREADS="1",
    )
    sha = digest(Path(exe))
    require(cfg.get("parent_engine", sha) == sha, "binary differs from restart source")
    command = [exe, "-in", cfg["input"], "-log", "native.log", "-nonbuf"]
    state = {
        "phase": "starting",
        "command": command,
        "threads": args.threads,
        "engine_sha256": sha,
        "manifest_sha256": digest(folder / "case.json"),
        "started_unix": time.time(),
    }
    record = folder / "state.json"
    with record.open("x", encoding="utf-8") as f:
        json.dump(state, f)
    tic = time.monotonic()
    try:
        with (folder / "screen.txt").open("xb") as output:
            proc = subprocess.Popen(
                command, cwd=folder, env=env, stdout=output, stderr=subprocess.STDOUT
            )
            state.update(pid=proc.pid, phase="running")
            save(record, state)
            try:
                rc = proc.wait()
            except BaseException:
                if proc.poll() is None:
                    proc.terminate()
                    proc.wait()
                raise
        state.update(returncode=rc, phase="finished" if rc == 0 else "failed")
    except BaseException:
        state["phase"] = "interrupted"
        raise
    finally:
        state.update(elapsed_s=time.monotonic() - tic, ended_unix=time.time())
        save(record, state)
    if rc:
        raise ValueError("LAMMPS failed. See screen.txt and native.log")
    try:
        result = verify(folder, cfg)
    except Exception as exc:
        state.update(phase="verification_failed", message=str(exc))
        save(record, state)
        raise
    state.update(phase="verified" if result["numerics"] == "passed" else "review_warnings")
    save(record, state)
    save(folder / "verified.json", result)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    cmds = p.add_subparsers(dest="action", required=True)
    doc = cmds.add_parser("doctor")
    doc.add_argument("--lmp")
    audit = cmds.add_parser("audit-data")
    audit.add_argument("path", type=Path)
    audit.add_argument("--style", choices=["atomic", "full"], required=True)
    scan = cmds.add_parser("audit-dump")
    scan.add_argument("path", type=Path)
    for arg in ("start", "end", "stride", "atoms"):
        scan.add_argument("--" + arg, type=int)
    b = cmds.add_parser("build")
    b.add_argument("model", choices=["slit", "spce", "fcc", "chain"])
    b.add_argument("--cells", type=int, default=6)
    b.add_argument("--temperature", type=float)
    b.add_argument("--dt-fs", type=float)
    b.add_argument("--seed", type=int, default=842771)
    b.add_argument("--stride", type=int, default=100)
    ext = cmds.add_parser("resume")
    ext.add_argument("case", type=Path)
    for which in [b, ext]:
        which.add_argument("--out", type=Path, required=True)
        which.add_argument("--steps", type=int, required=True)
    st = cmds.add_parser("stage")
    st.add_argument("--source", type=Path, required=True)
    st.add_argument("--out", type=Path, required=True)
    st.add_argument("--file", action="append", default=[])
    for a in ("input", "dump", "restart", "start", "end", "atoms", "stride"):
        st.add_argument(
            "--" + a, type=int if a in ("start", "end", "atoms", "stride") else str, required=True
        )
    for what in ("run", "verify", "status"):
        cmd = cmds.add_parser(what)
        cmd.add_argument("case", type=Path)
        if what == "run":
            cmd.add_argument("--lmp")
            cmd.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    action = args.action
    if action == "doctor":
        return doctor(args.lmp)
    if action == "audit-data":
        return checks.audit_data(args.path, args.style)
    if action == "audit-dump":
        return checks.scan(args.path, args.start, args.end, args.stride, args.atoms)
    if action == "stage":
        return stage(args)
    if action in ("build", "resume"):
        return build(args, getattr(args, "case", None))
    folder = args.case.resolve()
    cfg = load(folder / "case.json")
    if action == "run":
        return run(folder, cfg, args)
    if action == "status":
        return status(folder, cfg)
    result = verify(folder, cfg)
    record = folder / "verified.json"
    require(
        record.exists() and load(record)["output_sha256"] == result["output_sha256"],
        "no original verification record or outputs changed",
    )
    return result


if __name__ == "__main__":
    try:
        print(json.dumps(main(), indent=2, ensure_ascii=False, allow_nan=False))
    except (OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError) as exc:
        print(json.dumps({"error": str(exc)}, ensure_ascii=False), file=sys.stderr)
        sys.exit(1)
