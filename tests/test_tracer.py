import itertools
import unittest

import numpy as np

from twoslices import Anchors, CrossingAnchors, bridge
from twoslices._paths import _backtrack, _pass, _transport
from twoslices._shape import fit
from twoslices.example import phantom
from twoslices.inputs import parse_job
from twoslices.order import constrained


class Paths(unittest.TestCase):
    def test_against_exhaustive_paths_in_both_directions(self):
        rng = np.random.default_rng(721)
        cost = rng.standard_normal((4, 1, 5)).astype("f")
        slope = rng.uniform(-0.8, .8, cost.shape).astype("f")
        costs = []
        z = np.array([0, 2, 4, 5], np.int32)
        for a, b in itertools.product(range(5), repeat=2):
            q = [0, a, b, 4]
            if b < 2:
                continue
            total = 0
            for i in range(1, 4):
                move = (slope[i - 1, 0, q[i - 1]] + slope[i, 0, q[i]]) * (z[i] - z[i - 1]) / 2
                total += cost[i, 0, q[i]] + float(q[i] - q[i - 1] - move)**2
            costs.append((total, q))
        ideal, q = min(costs)
        f, parents = _pass(cost, slope, np.array([0.], "f"), z)
        r, rparents = _pass(cost[::-1], slope[::-1], np.array([4.], "f"), z[::-1])
        self.assertAlmostEqual(f[-1, 0, 4], ideal, places=5)
        np.testing.assert_equal(_backtrack(parents, np.array([4.], "f"))[:, 0], q)
        np.testing.assert_equal(_backtrack(rparents, np.array([0.], "f"))[::-1, 0], q)
        # Reversing changes which endpoint's observation is omitted.
        self.assertAlmostEqual(r[-1, 0, 0], ideal - cost[-1, 0, 4] + cost[0, 0, 0], places=5)
        both = f + r[::-1] - cost
        for i in (1, 2):
            values = np.array([min(total for total, p in costs if p[i] == k)
                               for k in sorted(set(p[i] for _, p in costs))])
            got = both[i, 0][both[i, 0] < 1.e9]
            np.testing.assert_allclose(got - got.min(), values - values.min(), atol=1e-5)

    def test_oblique_angular_path_against_enumeration(self):
        rng = np.random.default_rng(1019)
        z = np.array([0, 2, 3], np.int32)
        cost = rng.normal(size=(3, 1, 17)).astype("f")
        tilt = rng.uniform(-4, 4, size=cost.shape).astype("f")
        first, last = np.array([2.], "f"), np.array([14.], "f")
        cand = []
        for k in range(6, 17):
            total = float(cost[1, 0, k] + cost[2, 0, 14])
            for i, j, end in [(0, 2, k), (1, k, 14)]:
                height, move = z[i + 1] - z[i], end - j
                norm = np.hypot(move, height) / height
                for slope in (tilt[i, 0, j], tilt[i + 1, 0, end]):
                    error = (move - slope * height) / np.hypot(1., slope)
                    total += error**2 / (2 * norm)
                total += .001 * move**2
            cand.append((total, k))
        forward, parent = _pass(cost, tilt, first, z, True)
        _, rev = _pass(cost[::-1], tilt[::-1], last, z[::-1], True)
        best, where = min(cand)
        self.assertAlmostEqual(forward[-1, 0, 14], best, places=4)
        self.assertEqual(_backtrack(parent, last)[1, 0], where)
        self.assertEqual(_backtrack(rev, first)[1, 0], where)

    def test_transport_follows_slope_and_excludes_self(self):
        m = np.full((1, 3, 8), 30, np.float32)
        for j in range(3):
            m[0, j, 2 + j] = 0
        m[0, 1] = 30
        t = _transport(m, np.ones_like(m), np.arange(3, dtype=np.int32), .8, 16.)
        self.assertEqual(t[0, 1, 3], 0.)
        self.assertAlmostEqual(t[0, 1, 2], 6.4, places=5)

    def test_constant_height_is_a_fixed_point(self):
        a = np.full((9, 5), 4, np.float32)
        s = np.zeros((5, 5, 10), np.float32)
        np.testing.assert_allclose(fit(a, s, s, np.arange(0, 9, 2)), a, atol=2e-5)


class LayerOrder(unittest.TestCase):
    def test_conflicting_ends_rejected(self):
        a = [Anchors("p", 0, [1, 2], [2, 2]), Anchors("q", 0, [4, 4], [1, 1])]
        with self.assertRaises(CrossingAnchors):
            bridge(np.zeros((5, 2, 10)), a)

    def test_sideways_crossing_is_rejected(self):
        a = [Anchors("p", 0, [1, 6], [1, 6]), Anchors("q", 0, [4, 3], [4, 3])]
        with self.assertRaises(CrossingAnchors):
            bridge(np.zeros((5, 2, 10)), a)

    def test_projection_partial_overlap_and_subvoxel_pins(self):
        a = [Anchors("a", 1, [2.5, 2.5], [3, 3]), Anchors("b", 2, [11, 11], [8, 8])]
        raw = [np.array([[2.5, 2.5], [13., 12.], [3., 3.]], np.float32),
               np.array([[11., 11.], [1., 3.], [8., 8.]], np.float32)]
        out = constrained(a, raw, 14)
        self.assertEqual(out[0][1, 0], 13.)
        self.assertEqual(out[1][1, 1], 3.)
        self.assertEqual(out[1][1, 0] - out[0][1, 1], 5.)
        self.assertEqual(out[0][1, 1] + out[1][1, 0], 13.)
        self.assertEqual(raw[0][1, 1], 12.)
        for x, y in zip(raw, out):
            np.testing.assert_equal(x[[0, -1]], y[[0, -1]])

    def test_edge_and_order_invariants(self):
        rng = np.random.default_rng(89)
        for n in (2, 3, 7):
            curves = [Anchors(str(i), 0, [i * 8] * 5, [i * 8] * 5) for i in range(n)]
            raw = []
            for i in range(n):
                v = rng.uniform(0, 55, (27, 5)).astype("f")
                v[[0, -1]] = 8 * i
                raw.append(v)
            out = np.stack(constrained(curves[::-1], raw[::-1], 56)[::-1])
            self.assertGreaterEqual(np.diff(out, axis=0).min(), 7 - 1e-5)
            self.assertGreaterEqual(out.min(), 0)
            self.assertLessEqual(out.max(), 55)


class Tracer(unittest.TestCase):
    def test_phantom(self):
        ct, job, exact = phantom()
        slab, origin, pair = parse_job(ct, job)
        before = ct.copy()
        results = bridge(slab, pair)
        self.assertEqual(origin, (1008, 2000, 3000))
        np.testing.assert_equal(ct, before)
        for target, actual in zip(exact, results):
            self.assertLess(np.mean(np.abs(target - actual.depth)), .6)
            np.testing.assert_equal(actual.depth[0], actual.anchors.front)
            np.testing.assert_equal(actual.depth[-1], actual.anchors.back)
            self.assertTrue(np.isfinite(actual.disagreement).all())
        self.assertGreaterEqual((results[1].depth - results[0].depth).min(), 6.9999)

    def test_oblique_slab_preserves_anchors(self):
        z, u, d = np.ogrid[:49, :19, :148]
        target = 8 + 2.5 * z + 0.2 * u
        ct = np.exp(-0.5 * ((d - target) / 4.)**2).astype("f")
        truth = target[:, :, 0].astype("f")
        p = Anchors("s", 0, truth[0], truth[-1])
        self.assertTrue(p.steep(len(ct)))
        actual = bridge(ct, [p])[0]
        self.assertLess(np.mean(np.abs(actual.depth - truth)), 1.5)
        np.testing.assert_equal(actual.depth[[0, -1]], truth[[0, -1]])
        np.testing.assert_equal(actual.independent, actual.smoothed)
        self.assertTrue(Anchors("p", 0, [0, 0, 0], [1, 1, 14]).steep(7))
        self.assertFalse(Anchors("p", 0, [0, 0, 0], [1, 1, 2]).steep(7))

    def test_odd_and_even_section_counts(self):
        for h in (3, 4, 15, 16):
            x = np.zeros((h, 8, 10), np.float32)
            x[:, :, 3:6] = 1.
            before = x.copy()
            p = Anchors("a", 1, [4, 4], [4, 4])
            result = bridge(x, [p])[0]
            self.assertEqual(result.depth.shape, (h, 2))
            self.assertTrue(np.isfinite(result.depth).all())
            np.testing.assert_equal(x, before)

    def test_knots(self):
        a = Anchors.from_knots("t", [[6, 12], [1, 2]], [[4, 8], [8, 10]])
        self.assertEqual((a.start, a.stop), (4, 7))
        np.testing.assert_array_equal(a.front, [8, 10, 12])
        np.testing.assert_array_equal(a.back, [8, 8.5, 9])
        self.assertFalse(a.front.flags.writeable)

    def test_reject_bad_inputs(self):
        p = Anchors("test", 0, [1, 2], [2, 3])
        with self.assertRaises(ValueError):
            bridge(np.zeros((4, 4, 8)), [p])
        with self.assertRaises(ValueError):
            bridge(np.full((4, 4, 8), np.nan), [p])
        with self.assertRaises(ValueError):
            bridge(np.zeros((4, 4, 8)), [p, p])
        with self.assertRaises(ValueError):
            bridge(np.zeros((4, 4, 32)), [Anchors("s", 0, [1, 1], [31, 31])])
        with self.assertRaises(ValueError):
            Anchors.from_knots("t", [[0, 0], [0, 1]], [[0, 0], [1, 1]])
        with self.assertRaises(ValueError):
            Anchors("bad", -1, [3, 3], [4, 4])
