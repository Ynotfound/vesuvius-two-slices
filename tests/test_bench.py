import unittest
from unittest.mock import patch

import numpy as np

from bench.anchors import select
from bench.data import partition
from bench.metrics import Reference, counts, ordering
from bench.other import collar_inputs
from bench.run import evaluate
from bench.summary import paired_delta


class Benchmark(unittest.TestCase):
    def setUp(self):
        self.a = np.zeros((84, 51), np.uint16)
        self.b = np.zeros_like(self.a)
        self.a[:, 10:16] = 23
        self.b[:, 12:18] = 23
        self.s = list(select(self.a, self.b))[0]

    def test_partition_by_physical_section(self):
        self.assertEqual(partition("01744_02256_04048"), "test")
        self.assertEqual(partition("08400_04304_03024"), "val")
        self.assertEqual(partition("10192_03024_02768"), "dev")

    def test_profile_centers(self):
        self.assertEqual(self.s.label, 23)
        self.assertEqual((self.s.start, self.s.stop, self.s.depth), (0, 84, "x"))
        self.assertEqual(self.s.u[-1], 83)
        a, b = self.s.curves()
        np.testing.assert_allclose(a, 12.5)
        np.testing.assert_allclose(b, 14.5)
        self.assertEqual(list(select(self.a.T, self.b.T))[0].depth, "y")

    def test_no_case_without_correspondence(self):
        self.assertEqual(len(list(select(self.a, self.b + 1))), 0)
        self.assertEqual(len(list(select(self.a[:50], self.b[:50]))), 0)
        self.a[38:46] = 0
        self.assertEqual(len(list(select(self.a, self.b))), 0)

    def test_sustained_is_consecutive_and_same_label(self):
        p = np.full((12, 4), 23, np.uint16)
        p[3:9, 0] = 10
        p[:5, 1] = 10
        p[5:10, 1] = 12
        p[:6, 2] = 10
        p[:, 3] = 0
        good = np.ones_like(p, bool)
        eligible = good.copy()
        eligible[2, 2] = False
        result = counts(p, good, eligible, 23)
        self.assertEqual(result["visible"], 47)
        self.assertEqual(result["sustained"], 1)
        self.assertEqual(result["wrong"], 21)
        self.assertEqual(result["wrong_all"], 22)
        self.assertEqual(result["hit_all"], 14)

    def test_same_nominal_grid_and_outside_penalty(self):
        labels = np.zeros((230, 84, 51), np.uint16)
        labels[:, :, 10:15] = 23
        ref = Reference(labels, self.s)
        raw = ref.depth(np.full((193, 84), 12.))
        self.assertEqual(raw["total"], 191 * 84)
        self.assertEqual(raw["hit"], raw["total"])
        xyz = np.zeros((95, 42, 3))
        xyz[:, :, 0] = 12
        xyz[:2, :, 0] = 51
        coarse = ref.xyz(xyz)
        self.assertEqual(coarse["outside"], 84)
        self.assertEqual(coarse["hit_all"], 93 * 42)
        self.assertEqual(coarse["wrong_all"], 0)

    def test_collar_is_outside(self):
        xyz, known, target = collar_inputs(self.s, self.a, self.b)
        np.testing.assert_equal(np.unique(xyz[..., 2][known]), [30., 32., 224., 226.])
        self.assertFalse((target & known).any())
        self.assertTrue((xyz[target] == -1).all())
        self.assertEqual(target.sum(), 95 * 42)

    def test_holdout_mask_cannot_change_mesh(self):
        labels = np.zeros((230, 84, 51), np.uint16)
        labels[32] = self.a
        labels[224] = self.b
        ct = np.zeros_like(labels, dtype=np.uint8)
        signatures = []

        def traced(volume, strips, report):
            s = strips[0]
            signatures.append((volume.shape, s.label, s.u.tolist(), s.first.tolist(), s.last.tolist()))
            return [{k: np.full((193, 84), 12.) for k in (
                "linear", "independent", "independent_ordered", "no_transport", "transport", "two_slices")}]

        with patch("bench.run.estimate", side_effect=traced):
            a, _ = evaluate("test", ct, labels)
            labels[33:224, :, 12] = 23
            b, _ = evaluate("test", ct, labels)
        self.assertEqual(signatures[0], signatures[1])
        self.assertEqual(signatures[0][0], (193, 84, 51))
        self.assertNotEqual(a["strips"][0]["full"], b["strips"][0]["full"])

    def test_order_counts(self):
        a = np.ones((193, 84))
        b = a + 12
        b[1, 2] = .5
        b[2, 2] = 1.9
        result = ordering([self.s, self.s], [a, b])
        self.assertEqual(result, {"pairs": 191 * 84, "reversed": 1, "under_one": 2})

    def test_paired_resampling(self):
        a = {"A": [.2], "B": [.6]}
        b = {"A": [.1], "B": [.5]}
        diff = paired_delta(a, b, 0)
        self.assertEqual(diff["up"], 2)
        self.assertAlmostEqual(diff["delta_pp"], 10.)
        np.testing.assert_allclose(diff["resample_pp"], [10., 10.])
        with self.assertRaises(ValueError):
            paired_delta(a, {"A": [0.]}, 0)
