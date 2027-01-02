# SPDX-License-Identifier: GPL-3.0-only
from dataclasses import replace
from importlib.util import find_spec
from math import inf, nan, pi
import os
import tempfile
import unittest
from unittest import mock

from emris import waveforms
from emris.population import MassPair
from emris.waveforms import SCHWARZSCHILD, WaveformRequest, generate

DATA = os.environ.get("EMRIS_FEW_DATA")
REQUEST = WaveformRequest(
    masses=MassPair(1e6, 10.), semilatus_rectum=10., eccentricity=.2, redshift=0.,
    luminosity_distance_gpc=1., theta=.7, phi=.2, sample_interval_s=10., duration_s=1e4)


class DomainTests(unittest.TestCase):
    def test_inside(self):
        for change in ({}, {"eccentricity": 0.}, {"eccentricity": .7, "semilatus_rectum": 17.4},
                       {"masses": MassPair(1e6, 100.)}, {"theta": pi}, {"redshift": 3.}):
            replace(REQUEST, **change).check(SCHWARZSCHILD)

    def test_outside(self):
        for change in (
                {"spin": .1}, {"eccentricity": .71}, {"eccentricity": -.1},
                {"semilatus_rectum": 6.5}, {"semilatus_rectum": 16.41},
                {"eccentricity": .6, "semilatus_rectum": 8.5},
                {"masses": MassPair(1e6, 101.)}, {"redshift": -.1},
                {"luminosity_distance_gpc": 0.}, {"theta": -.1}, {"theta": 3.2},
                {"sample_interval_s": 0.}, {"duration_s": 5.}, {"duration_s": 1e9},
                {"phi": nan}, {"duration_s": inf}):
            with self.subTest(change), self.assertRaises(ValueError):
                replace(REQUEST, **change).check(SCHWARZSCHILD)

    def test_the_domain_is_checked_before_the_backend(self):
        with mock.patch.object(waveforms, "_backend", side_effect=AssertionError):
            with self.assertRaises(ValueError):
                generate(replace(REQUEST, spin=.5), ".")
            with self.assertRaises(ValueError):
                generate(REQUEST, "./missing-directory")
            with self.assertRaises(ValueError):
                generate(REQUEST, ".", mode_threshold=0.)

    def test_missing_or_different_backend_is_an_error(self):
        with tempfile.TemporaryDirectory() as directory:
            waveforms._backend.cache_clear()
            with mock.patch.object(waveforms, "version",
                                   side_effect=waveforms.PackageNotFoundError):
                with self.assertRaisesRegex(RuntimeError, "no waveform backend"):
                    generate(REQUEST, directory)
            with mock.patch.object(waveforms, "version", return_value="0.0"):
                with self.assertRaisesRegex(RuntimeError, "required, found 0.0"):
                    generate(REQUEST, directory)


@unittest.skipUnless(DATA and find_spec("few"), "needs emris[few] and EMRIS_FEW_DATA")
class BackendTests(unittest.TestCase):
    def test_duration(self):
        w = generate(REQUEST, DATA)
        self.assertEqual(w.termination, "duration")
        self.assertEqual((len(w.plus), len(w.cross)), (1000, 1000))
        self.assertAlmostEqual(w.end_time_s, 1e4, places=3)
        self.assertLess(w.final_semilatus_rectum, 10.)
        self.assertTrue(w.plus.any() and w.cross.any())

    def test_separatrix(self):
        request = replace(REQUEST, masses=MassPair(1e6, 100.), semilatus_rectum=7.,
                          duration_s=1e6)
        w = generate(request, DATA)
        self.assertEqual(w.termination, "separatrix")
        self.assertLess(w.end_time_s, 1e6)
        self.assertEqual(len(w.plus), int(w.end_time_s/10)+1)  # no zero padding
        self.assertAlmostEqual(w.final_semilatus_rectum, 6.1+2*w.final_eccentricity, places=3)
        self.assertTrue(w.plus[-20:].any())

    def test_undersampling_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "Nyquist"):
            generate(replace(REQUEST, masses=MassPair(1e5, 1.)), DATA)

    def test_settings_do_not_persist(self):
        first = generate(REQUEST, DATA).plus
        generate(REQUEST, DATA, mode_threshold=1e-2, trajectory_error=1e-6)
        self.assertTrue((generate(REQUEST, DATA).plus == first).all())

    def test_phases_and_distance(self):
        w = generate(REQUEST, DATA)
        turned = generate(replace(REQUEST, phi=REQUEST.phi+.3, azimuthal_phase=.3,
                                  luminosity_distance_gpc=2.), DATA)
        self.assertLess(abs(2*turned.plus-w.plus).max(), 1e-9*abs(w.plus).max())


if __name__ == "__main__":
    unittest.main()
