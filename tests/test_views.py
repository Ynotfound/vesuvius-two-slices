import unittest

import numpy as np

from bench.views import classes, densify, intersect, section


class Views(unittest.TestCase):
    def test_triangles_on_exact_plane_and_oblique_line(self):
        z, x = np.mgrid[:6, :11].astype("f")
        xyz = np.stack([x, 2 * x + z, z], axis=-1)
        for surface in (xyz, densify(xyz)):
            for level in (3, 2.45):
                lines = intersect(surface, level)
                self.assertAlmostEqual(np.abs(np.diff(lines[:, :, 0], axis=1)).sum(), 10.)
                np.testing.assert_allclose(lines[:, :, 1] - 2 * lines[:, :, 0], level,
                                           atol=2e-6)
        xyz[:, :, 2] += x / 3
        lines = intersect(xyz, 3.5)
        self.assertAlmostEqual(np.abs(np.diff(lines[:, :, 0], axis=1)).sum(), 10., places=5)
        np.testing.assert_allclose(lines[:, :, 1] - 5 * lines[:, :, 0] / 3, 3.5, atol=3e-6)
        self.assertEqual(intersect(xyz, -1).shape, (0, 2, 2))

    def test_grid_classification(self):
        z, x = np.mgrid[:3, :6].astype("f")
        points = np.stack([x, z*0, z], axis=-1)
        labels = np.broadcast_to([7, 5, 0, 0, 7], (3, 1, 5))
        actual = classes(points, labels, 7)
        np.testing.assert_equal(actual[0], [3, 2, 1, 1, 3, 0])
        np.testing.assert_equal(densify(points)[::2, ::2], points)

    def test_section_uses_both_gain_and_loss(self):
        a = np.full((95, 10), 3)
        b = a.copy()
        b[20:25] = 2
        for x, y in ((a, b), (b, a)):
            self.assertEqual(section({"independent": x, "two_slices": y}), 78)
        self.assertEqual(section({"independent": a, "two_slices": a}), 128)
