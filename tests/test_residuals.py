# SPDX-License-Identifier: GPL-3.0-only
import math
import unittest

from emris.residuals import effective_contributors, partition_sources, residual_samples


class ResidualTests(unittest.TestCase):
    def test_partition(self):
        p = partition_sources("abcd", "bcd", "cd", "d")
        self.assertEqual(p.undetected, {"a"})
        self.assertEqual(p.detected_unresolved, {"b"})
        self.assertEqual(p.resolved_unsubtracted, {"c"})
        self.assertEqual(p.subtracted, {"d"})

    def test_partition_bad_inclusion_and_duplicates(self):
        for args in (("ab","a","b",""),("ab","ab","ab","x"),("aa","","","")):
            with self.assertRaises(ValueError):
                partition_sources(*args)

    def test_ideal_and_imperfect_subtraction(self):
        truth = {"a": [2,3], "b": [1,-2]}
        noise = [0.25, 0.5]
        self.assertEqual(residual_samples(truth, truth, noise), tuple(noise))
        self.assertEqual(residual_samples(truth, {"a":[1,4]}, noise), (2.25,-2.5))

    def test_coherent_cross_terms(self):
        residual = residual_samples({"a":[1,-1], "b":[1,-1]}, {}, [0,0])
        self.assertEqual(sum(x*x for x in residual), 8)
        cancel = residual_samples({"a":[1,-1], "b":[-1,1]}, {}, [0,0])
        self.assertEqual(cancel, (0,0))

    def test_reject_invalid_series(self):
        for truth, estimates, noise in (({"a":[1]}, {"b":[1]}, [0]),
                                        ({"a":[1,2]}, {}, [0]),
                                        ({"a":[math.inf]}, {}, [0]), ({},{},[])):
            with self.assertRaises(ValueError):
                residual_samples(truth, estimates, noise)

    def test_effective_contributors(self):
        self.assertEqual(effective_contributors([1,1,1]), 3)
        self.assertEqual(effective_contributors([0,5,0]), 1)
        self.assertAlmostEqual(effective_contributors([1e-300,3e-300]), 1.6)
        with self.assertRaises(ValueError):
            effective_contributors([0,0])
