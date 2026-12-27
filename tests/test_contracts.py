# SPDX-License-Identifier: GPL-3.0-only
import unittest

from emris.population import MassPair

class PopulationTests(unittest.TestCase):
    def test_mass_ratio(self):
        self.assertAlmostEqual(MassPair(1_000_000.0, 10.0).mass_ratio, 1e-5)

    def test_invalid_mass(self):
        with self.assertRaises(ValueError):
            MassPair(1.0, -2.0)

    def test_inverted_mass_order(self):
        with self.assertRaises(ValueError):
            MassPair(1.0, 10.0)
