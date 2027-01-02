# SPDX-License-Identifier: GPL-3.0-only
from importlib.util import find_spec
from math import pi, sqrt
import unittest

if find_spec("numpy") is None or find_spec("scipy") is None:
    raise unittest.SkipTest("the perturbative reference needs NumPy and SciPy")

import numpy as np

from emris.schwarzschild_reference import (
    energy_and_momentum_flux, fluxes, harmonic, harmonics, mode, orbit, snapshot)


class OrbitTests(unittest.TestCase):
    def test_circular_limit(self):
        o = orbit(10., 0.)
        self.assertAlmostEqual(o.omega_phi, 10**-1.5, places=14)
        self.assertAlmostEqual(o.omega_r, 10**-1.5*sqrt(1-6/10), places=14)
        self.assertAlmostEqual(o.energy, 8/sqrt(70), places=14)

    def test_periapsis_advance(self):
        # Weak field: 6 pi/p per orbit, next order 27 pi/p^2 at e = 0.
        o = orbit(1e4, .3)
        advance = 2*pi*(o.omega_phi/o.omega_r-1)
        self.assertAlmostEqual(advance/(6*pi/1e4), 1, places=3)

    def test_invalid(self):
        for p, e in ((6.5, .3), (10., 1.), (10., -.1)):
            with self.assertRaises(ValueError):
                orbit(p, e)


class RadiationTests(unittest.TestCase):
    def test_harmonic_normalization(self):
        x, w = np.polynomial.legendre.leggauss(40)
        theta = np.arccos(x)
        for l, m, k in ((2, 2, 2), (5, -3, 5), (4, 1, 6)):
            product = sum(a*harmonic(l, m, t)*harmonic(k, m, t) for a, t in zip(w, theta))
            self.assertAlmostEqual(2*pi*product, float(l == k), places=12)
        self.assertAlmostEqual(harmonic(2, 2, .4), sqrt(5/(64*pi))*(1+np.cos(.4))**2, places=14)

    def test_post_newtonian_quadrupole(self):
        # l = m = 2 flux: 1 - 107/21 v^2 + 4 pi v^3 + O(v^4)
        for p in (1e3, 1e4):
            _, infinity, _ = fluxes(p, 0., 2, 2, 0)
            expected = 1-107/21/p+4*pi*p**-1.5
            self.assertLess(abs(2*infinity/(6.4*p**-5)-expected), 10*p**-2)

    def test_horizon_absorption(self):
        # Leading order: v^8 of the quadrupole flux.
        p = 1e3
        _, infinity, horizon = fluxes(p, 0., 2, 2, 0)
        self.assertAlmostEqual(horizon/infinity*p**4, 1, delta=.02)

    def test_eccentric_newtonian_limit(self):
        p, e = 1e4, .3
        energy, momentum = energy_and_momentum_flux(harmonics(p, e, cut=1e-3))
        factor = (1-e*e)**1.5
        self.assertAlmostEqual(energy/(6.4*p**-5*factor*(1+73/24*e**2+37/96*e**4)), 1, delta=2e-3)
        self.assertAlmostEqual(momentum/(6.4*p**-3.5*factor*(1+7/8*e**2)), 1, delta=2e-3)

    def test_polarization_sign(self):
        # Seen along z at azimuth 0: h_plus - i h_cross = -(4/p) exp(-2 i phase).
        modes, omega = harmonics(1e4, 0., cut=1e-3), 1e-6
        times = np.array([0., .4, 1.1])/omega
        expected = -4e-4*np.exp(-2j*omega*times)
        self.assertLess(abs(snapshot(modes, times, 0., 0.)-expected).max(), 4e-4*3e-3)

    def test_numerical_settings(self):
        for arguments in ((10., .3, 2, 2, 0), (10., .3, 5, 4, 3), (7.5, .2, 2, 0, 1)):
            _, z, h = mode(*arguments)
            _, y, g = mode(*arguments, samples=256, tolerance=1e-13)
            self.assertLess(abs(z/y-1), 1e-7)
            self.assertLess(abs(h/g-1), 1e-7)

    def test_negative_frequency_symmetry(self):
        w, z, _ = mode(10., .3, 3, 2, 1)
        v, y, _ = mode(10., .3, 3, -2, -1)
        self.assertEqual((v, y), (-w, -z.conjugate()))


if __name__ == "__main__":
    unittest.main()
