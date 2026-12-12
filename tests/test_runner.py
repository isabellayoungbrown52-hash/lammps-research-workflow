"""Offline checks plus optional native integration with MD_TEST_LMP=1."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import csv

import analyze
import bulk
import chains
import checks
import systems


class Runner(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)

    def md(self, *args, ok=True):
        p = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "md.py"), *args],
            cwd=self.d,
            check=False,
            text=True,
            capture_output=True,
        )
        self.assertEqual(p.returncode == 0, ok, p.stderr or p.stdout)
        return json.loads(p.stdout if ok else p.stderr)

    def test_chain_geometry(self):
        data = self.d / "beads.data"
        data.write_text(systems.chain_data(6))
        ids, groups = chains.topology(data)
        self.assertEqual((len(ids), len(groups)), (216, 36))
        self.assertAlmostEqual(chains.dimensions([(0, 0, 0), (4, 0, 0)], [1, 3])[0], 3**0.5)
        data.write_text(systems.chain_data(6).replace("1 1 1 2\n", "1 1 1 3\n"))
        with self.assertRaises(ValueError):
            chains.topology(data)

    def test_wrapped_chain(self):
        data, dump, out = (self.d / name for name in ("cell.data", "traj.dump", "out"))
        data.write_text(
            "linear\n\n3 atoms\n2 bonds\n\nMasses\n\n1 1\n\nAtoms # full\n\n"
            + "1 1 1 0 9 0 0\n2 1 1 0 1 0 0\n3 1 1 0 0 0 0\n\nBonds\n\n1 1 1 3\n2 1 2 3\n"
        )
        frame = (
            "ITEM: TIMESTEP\n{}\nITEM: NUMBER OF ATOMS\n3\nITEM: BOX BOUNDS pp pp pp\n"
            + "0 10\n" * 3
            + "ITEM: ATOMS id type x y z ix iy iz\n"
            + "3 1 0 0 0 1 0 0\n2 1 1 0 0 1 0 0\n1 1 9 0 0 0 0 0\n"
        )
        dump.write_text(frame.format(20) + frame.format(30))
        result = chains.analyze(data, dump, 2, 1, out)
        self.assertEqual(result["frames"], 1)
        with (out / "means.csv").open() as stream:
            row = next(csv.DictReader(stream))
        self.assertAlmostEqual(float(row["mean_rg_A"]), (2 / 3) ** 0.5)
        self.assertAlmostEqual(float(row["mean_ree_A"]), 2)
        self.assertAlmostEqual(float(row["time_ps"]), 0.02)
        dump.write_text(dump.read_text().replace("0 1 0 0\n", "0 0 0 0\n"))
        with self.assertRaises(ValueError):
            chains.analyze(data, dump, 2, 0, self.d / "invalid")

    def test_fcc_first_shell(self):
        # Two ideal 2x2x2 FCC frames. The first shell has 12 neighbours inside 4.6 A.
        xyz = [
            (2.7 * i, 2.7 * j, 2.7 * k)
            for i in range(4)
            for j in range(4)
            for k in range(4)
            if (i + j + k) % 2 == 0
        ]
        lines = "".join(f"{i} 1 {x} {y} {z} 0 0 0\n" for i, (x, y, z) in enumerate(xyz, 1))
        header = (
            "ITEM: TIMESTEP\n{}\nITEM: NUMBER OF ATOMS\n32\nITEM: BOX BOUNDS pp pp pp\n"
            + "0 10.8\n" * 3
            + "ITEM: ATOMS id type x y z ix iy iz\n"
        )
        path = self.d / "fcc.dump"
        path.write_text(header.format(0) + lines + header.format(1) + lines)
        for bins in [27, 54]:
            meta, rdf, msd = bulk.analyze(path, 1, 2, bins, 0, 1)
            self.assertEqual(meta["markers"], 32)
            self.assertAlmostEqual(next(row[-1] for row in rdf if abs(row[1] - 4.6) < 1e-8), 12)
            self.assertEqual(msd[0][-1], 0)

    def test_water(self):
        self.md("build", "spce", "--steps", "200", "--out", "sample")
        model = self.md("audit-data", "sample/water.data", "--style", "full")
        self.assertEqual(model["atoms"], 648)
        self.assertAlmostEqual(model["net_charge_e"], 0)
        self.assertEqual(model["topology"]["Angles"], 216)
        self.assertEqual(model["topology"]["Bonds"], 432)
        self.assertEqual(self.md("status", "sample")["phase"], "prepared")
        self.md("build", "spce", "--steps", "100", "--out", "sample", ok=False)
        self.md("build", "slit", "--steps", "101", "--out", "bad", ok=False)
        self.assertFalse((self.d / "bad").exists())

    def test_stage_integrity(self):
        args = (
            "stage",
            "--source",
            ".",
            "--input",
            "in.lmp",
            "--file",
            "data",
            "--start",
            "0",
            "--end",
            "100",
            "--stride",
            "10",
            "--atoms",
            "2",
            "--dump",
            "traj",
            "--restart",
            "done",
        )
        (self.d / "in.lmp").write_text("run 0\n")
        self.md(*args, "--out", "missing", ok=False)
        (self.d / "data").write_text("sample\n")
        self.md(*args, "--out", "case")
        (self.d / "case/data").write_text("changed\n")
        result = self.md("run", "case", ok=False)
        self.assertIn("input changed", result["error"])
        self.assertFalse((self.d / "case/state.json").exists())
        self.md(*args, "--file", "../invalid", "--out", "unsafe", ok=False)

    def test_reference_integrity(self):
        path = self.d / "w.data"
        path.write_text(systems.water_data(6, 2).replace("1 1 1 2\n", "1 1 1 10000\n"))
        with self.assertRaises(ValueError):
            checks.audit_data(path, "full")

    def test_rate_start_keeps_prior_state(self):
        s, _rows, _, _ = analyze.measure({1: [3, 5, 6, 4, 7]}, 1, 4.5, 6, 10, 2, 100, 20, 1, 1)
        self.assertEqual((s["escapes"], s["core_marker_ps"], s["buffered_marker_ps"]), (2, 1, 2))
        self.assertEqual(s["left_excluded"], 1)
        with self.assertRaises(ValueError):
            analyze.measure({1: [1, 2]}, 1, 4.5, 6, 10, 2, 100, 20, 1, 0.5)

    def test_bulk_periodic_msd(self):
        path = self.d / "bulk.dump"
        frame = (
            "ITEM: TIMESTEP\n{}\nITEM: NUMBER OF ATOMS\n2\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
            "ITEM: ATOMS id type x y z ix iy iz\n1 1 {} 1 1 {} 0 0\n2 1 2 1 1 0 0 0\n"
        )
        path.write_text(frame.format(0, 9, 0) + frame.format(10, 1, 1))
        meta, rdf, msd = bulk.analyze(path, 1, 1.0, 10, 0, 1)
        self.assertEqual(msd[0][-1], 2.0)
        self.assertEqual(rdf[-1][-1], 1.0)
        self.assertEqual(meta["cutoff_A"], 5.0)
        with self.assertRaises(ValueError):
            checks.scan(path, end=20)
        log = self.d / "native.log"
        log.write_text("Step Atoms Temp\n100 2 nan\n")
        with self.assertRaises(ValueError):
            checks.thermo(log)

    def test_time_join(self):
        def frame(step, x, z, v):
            return (
                f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n1\n"
                "ITEM: BOX BOUNDS pp pp ff\n0 20\n0 20\n0 20\n"
                f"ITEM: ATOMS id type x y z vx vy vz\n1 1 {x} 2 {z} 0 0 {v}\n"
            )

        a, b = self.d / "a", self.d / "b"
        a.write_text(frame(0, 19, 4, 1) + frame(10, 20, 5, 1))
        b.write_text(frame(10, 0, 5, 1) + frame(20, 1, 6, 1))
        t, h, *_ = analyze.read_segments([a, b], 1, 1.0, "lower", 0)
        self.assertEqual(t, [0, 10, 20])
        self.assertEqual(analyze.episodes(h[1], 4.5, 6), [(0, 2, True, True)])
        for bad in [frame(10, 0, 5, 0), frame(10, 0, 5.1, 1), frame(11, 0, 5, 1)]:
            b.write_text(bad + frame(20, 1, 6, 1))
            with self.assertRaises(ValueError):
                analyze.read_segments([a, b], 1, 1.0, "lower", 0)

    @unittest.skipUnless(
        os.environ.get("MD_TEST_LMP") == "1", "set MD_TEST_LMP=1 for actual LAMMPS"
    )
    def test_native(self):
        threads = os.environ.get("OMP_NUM_THREADS", "1")
        for name in ["spce", "slit", "fcc", "chain"]:
            self.md("build", name, "--steps", "200", "--out", name)
            self.md("run", name, "--threads", threads)
            self.assertEqual(self.md("verify", name)["numerics"], "passed")
            self.md("run", name, "--threads", threads, ok=False)
            self.md("resume", name, "--steps", "100", "--out", name + "-next")
            result = self.md("run", name + "-next", "--threads", threads)
            self.assertEqual(result["numerics"], "passed", result)
            self.assertEqual(result["trajectory"]["last_step"], 300)
            self.assertLess(result["continuity"]["velocity_A_per_fs"], 1e-10)
        self.md(
            "stage",
            "--source",
            "slit",
            "--input",
            "run.in",
            "--out",
            "custom",
            "--start",
            "0",
            "--end",
            "200",
            "--stride",
            "100",
            "--atoms",
            "180",
            "--dump",
            "traj.dump",
            "--restart",
            "final.restart",
        )
        self.assertEqual(self.md("run", "custom", "--threads", threads)["numerics"], "passed")
        (self.d / "custom/final.restart").write_bytes(b"bad")
        self.md("verify", "custom", ok=False)


if __name__ == "__main__":
    unittest.main()
