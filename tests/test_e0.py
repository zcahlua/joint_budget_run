"""Standard library tests on toy inputs. Never construct a study instance."""
import json
import unittest
from fractions import Fraction as F

import e0
import e0_gcn as gcn
import e0_tree as tree


class TestE0(unittest.TestCase):
    def test_wl_history_and_role_guard(self):
        path = [[1], [0, 2], [1]]
        colors = e0.wl(path, 2)
        self.assertEqual(colors[1], [0, 1, 0])
        self.assertEqual(e0.lookup(colors[1], [1, 0, 1]), [1, 0])
        with self.assertRaises(ValueError):
            e0.lookup(colors[1], [0, 0, 1])
        marked = e0.wl(path, 2, [1, 0, 0])[2]
        self.assertNotEqual(marked[0], marked[2])

    def test_shape_checks(self):
        for bad in (0, -5, False, "2"):
            with self.assertRaises(ValueError):
                e0.lift_graph(bad)
        adj = [set(), set()]
        e0._edge(adj, 0, 1)
        with self.assertRaises(ValueError):
            e0._edge(adj, 0, 1)
        self.assertEqual(e0._validate(adj), [[1], [0]])

    def test_radicals(self):
        self.assertEqual(gcn._radicand(72), (2, 12))
        self.assertEqual(gcn._bound([(4, F(2))]), [gcn.SCALE, gcn.SCALE])
        lo, hi = gcn._bound([(3, F(-2))])
        self.assertGreater(3*lo**2, 4*gcn.SCALE**2)
        self.assertLess(3*hi**2, 4*gcn.SCALE**2)
        self.assertEqual(gcn.first_s([[1], [0]], e0._relabel), ([0, 0], [[[1, "1"]]]))

    def test_known_self(self):
        # Two vertices. Omitting all entries costs half the full row.
        profiles, ids = gcn._profile([[1], [0]], [0, 0])
        self.assertEqual(ids, [0, 0])
        report = gcn._positive(profiles, [[1]*6], F(1, 101), 0, 0, e0.require)
        self.assertEqual(report["margins"], [[[0, 0]]*6])
        json.dumps(report, allow_nan=False)
        with self.assertRaises(ValueError):
            gcn._positive(profiles, [[1]*6], F(1, 102), 0, 0, e0.require)

    def test_walk_and_ball(self):
        path = [[1], [0, 2], [1]]
        self.assertEqual(tree._walk3(path)[1], {0: F(1, 2), 2: F(1, 2)})
        self.assertEqual(tree._ball(path, 0, 1), {0, 1})

    def test_symbolic_sign(self):
        # Artificial bracket and identity for a toy F2 equation.
        g = {2: F(1)}
        p = tree._Point(F(1, 3), F(1, 2), F(1), g)
        self.assertEqual(p.check({1: F(1), 2: F(1)}), [0, 0, 0])
        self.assertEqual(p.check({1: F(2)})[0], -1)
        self.assertEqual(p.check({1: F(1), 3: F(1)})[0], 1)
        with self.assertRaises(ArithmeticError):
            p.check({1: F(137, 100)})

    def test_toy_interval_code(self):
        self.assertEqual(tree._minimum_n(F(1), F(1, 3)), 3)
        self.assertEqual(tree._minimum_n(F(2), F(1, 7)), 3)
        self.assertEqual(tree._minimum_n(F(2), F(1, 8)), 4)
        tables = tree._Tables({"toy": [0, 1]}, [{1: F(1)}, {0: F(1)}], e0.require)
        idx = tables.add("toy", tree._sides(3))
        p = tree._Point(F(1, 3), F(1, 3), F(0))
        self.assertTrue(tables.evaluate(idx, p)["feasible"])
        self.assertEqual(tables.records[idx]["max_words"], 18)
        self.assertEqual(json.loads(json.dumps(tables.records)), tables.records)


if __name__ == "__main__":
    unittest.main()
