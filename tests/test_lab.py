import json
import tempfile
import unittest
from pathlib import Path

from scripts import analyze as a
from scripts import bridges as b


class AnalysisTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.steps, cls.h, cls.dt, cls.area, cls.depth, _ = a.read_dump(a.DEMO, 1, 2.0, "lower")

    def test_track_3(self):
        self.assertEqual(
            (self.steps[0], self.steps[-1], self.dt, len(self.steps)), (0, 10000, 0.05, 401)
        )
        self.assertEqual(
            a.episodes(self.h[3], 4.5, 6), [(38, 90, True, False), (153, 210, True, False)]
        )
        self.assertEqual(a.episodes(self.h[3], 6, 10), [(16, 352, True, False)])

    def test_dose_and_count(self):
        s, _rows, km, p = a.measure(self.h, self.dt, 4.5, 6, 10, 10, self.area, self.depth, 0.7)
        self.assertAlmostEqual(sum((hi - lo) * self.area * rho for lo, hi, n, rho in p), 180)
        self.assertEqual(sum(n for _, _, n, _ in p), 72000)
        self.assertEqual(s["escapes"], 47)
        self.assertAlmostEqual(s["core_marker_ps"], 465.4)
        self.assertEqual((s["visits_in_KM"], s["right_censored"], s["left_excluded"]), (50, 32, 29))
        self.assertAlmostEqual(s["rmst_ps"], 8.839952110389612)
        self.assertEqual(sum(r[2] for r in km), 18)

    def test_web_tracks_unmodified(self):
        data = (a.ROOT / "docs" / "heights.js").read_text(encoding="utf-8")
        self.assertEqual(
            json.loads(data.split("=", 1)[1].strip().rstrip(";")),
            {str(i): h for i, h in self.h.items()},
        )

    def test_first_last_and_buffer(self):
        h = [4, 5, 4, 6, 7, 4.5, 4]
        self.assertEqual(a.episodes(h, 4.5, 6), [(0, 3, True, True), (6, 6, False, False)])
        s, *_ = a.measure({1: h}, 1, 4.5, 6, 10, 3, 10, 20, 0.5)
        self.assertEqual(s["core_marker_ps"], 2)
        self.assertEqual(s["escapes"], 1)
        self.assertIsNone(s["rmst_ps"])

    def test_ties_and_missing_support(self):
        table, r = a.survival([(1, True), (1, False), (2, True)], 1, 3)
        self.assertAlmostEqual(table[0][-1], 2 / 3)
        self.assertAlmostEqual(r, 1 + 2 / 3)
        self.assertIsNone(a.survival([(2, False)], 1, 3)[1])
        self.assertEqual(a.survival([(2, False)], 1, 2)[1], 2)
        s, *_ = a.measure({1: [12, 13]}, 0.5, 4.5, 6, 10, 1, 10, 20, 0.5)
        self.assertIsNone(s["exits_per_100_marker_ps"])

    def test_reject_bad_dump_and_sort_by_id(self):
        template = (
            "ITEM: TIMESTEP\n{}\nITEM: NUMBER OF ATOMS\n2\n"
            "ITEM: BOX BOUNDS pp pp ff\n0 20\n0 20\n0 20\n"
            "ITEM: ATOMS type z id\n{}"
        )
        f = template.format(0, "1 2 4\n1 3 5\n")
        g = template.format(10, "1 4 5\n1 6 4\n")
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "a.dump"

            def parse(s):
                path.write_text(s, encoding="ascii")
                return a.read_dump(path, 1, 1, "upper")

            self.assertEqual(parse(f + g)[1][4], [18, 14])
            for bad in [
                f + f,
                f + g[:-5],
                f + g + template.format(21, "1 4 5\n1 6 4\n"),
                f + g.replace("1 4 5", "1 4 4"),
                f + g.replace("1 4 5", "2 4 5"),
                f + g.replace("1 4 5", "1 nan 5"),
                (f + g).replace("type z", "type zs"),
                f + g.replace("0 20", "0 21"),
                (f + g).replace("pp ff", "pp pp"),
            ]:
                with self.assertRaises(ValueError):
                    parse(bad)


class BridgeTest(unittest.TestCase):
    def test_minimum_image_and_vertex(self):
        d, h, x = (19.5, 5, 4), (0.5, 5, 4), (2.3, 5, 4)
        self.assertTrue(b.hbond(d, h, x, (20, 20)))
        self.assertFalse(b.hbond(d, (19.5, 6, 4), x, (20, 20)))
        self.assertFalse(b.hbond((5, 5, 19), (5, 5, 18), (5, 5, 1), (20, 20)))

    def test_shortest_union_and_precedence(self):
        edges = [("S", "W1"), ("W1", "T"), ("S", "W2"), ("T", "W2")]
        self.assertEqual(b.shortest(edges), ("one", {"W1", "W2"}))
        self.assertEqual(b.shortest(edges + [("T", "S")]), ("direct", set()))
        self.assertEqual(
            b.shortest([("S", "W1"), ("W1", "W2"), ("W2", "T"), ("W1", "W3"), ("T", "W3")]),
            ("two", {"W1", "W2", "W3"}),
        )

    def test_denominators(self):
        r = b.compare(json.loads(b.DEMO.read_text(encoding="utf-8")), 2)
        self.assertEqual((r["eligible"], r["both"], r["disjoint"]), (3, 2, 1))
        self.assertEqual(r["pairs"][1]["jaccard"], 0.5)
        self.assertIsNone(b.compare([[], []], 1)["recurrence"])
        self.assertIsNone(b.compare([[("S", "W1"), ("W1", "T")], []], 1)["replacement_given_both"])


if __name__ == "__main__":
    unittest.main()
