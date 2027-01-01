# SPDX-License-Identifier: GPL-3.0-only
"""Rates, in-band numbers and realizations against analytic Poisson results."""
import json
from statistics import mean, variance
import unittest

from emris.population import MassPair
from emris.realizations import (PopulationEntry, expected_numbers, from_document,
                                observer_rate_per_yr, realize, to_document)


def entry(**changes):
    values = dict(entry_id="a", masses=MassPair(1e6, 10.), spin=.9, redshift=1.,
                  plunge_rate_per_yr=6., in_band_duration_yr=2.)
    return PopulationEntry(**{**values, **changes})


class RealizationTests(unittest.TestCase):
    def setUp(self):
        self.population = (entry(), entry(entry_id="b", masses=MassPair(3e5, 20.), spin=-.3,
                                          plunge_rate_per_yr=1.5, in_band_duration_yr=8.))

    def test_hand_calculated_means(self):
        n = expected_numbers(self.population, 4.)
        self.assertEqual((n.plunge_rate_per_yr, n.in_band_at_one_time,
                          n.plunging_during_observation, n.present_during_observation),
                         (7.5, 24., 30., 54.))

    def test_realizations_have_poisson_means_and_variances(self):
        runs, observation = 1000, 4.
        counts = {"in_band": [], "plunging": [], "present": []}
        for seed in range(runs):
            sources = realize(self.population, observation, seed)
            start = sum(s.in_band(0.) for s in sources)
            plunging = sum(0 <= s.plunge_time_yr < observation for s in sources)
            counts["in_band"].append(start)
            counts["plunging"].append(plunging)
            counts["present"].append(len(sources))
        n = expected_numbers(self.population, observation)
        for name, mu in (("in_band", n.in_band_at_one_time),
                         ("plunging", n.plunging_during_observation),
                         ("present", n.present_during_observation)):
            self.assertLess(abs(mean(counts[name])-mu), 5*(mu/runs)**.5, name)
            error = ((mu+2*mu**2)/runs)**.5  # Standard error of a Poisson variance.
            self.assertLess(abs(variance(counts[name])-mu), 5*error, name)

    def test_in_band_number_is_stationary(self):
        runs = 1000
        late = [sum(s.in_band(3.9) for s in realize(self.population, 4., seed))
                for seed in range(runs)]
        self.assertLess(abs(mean(late)-24), 5*(24/runs)**.5)

    def test_streams_do_not_depend_on_order(self):
        forward = realize(self.population, 4., 3)
        backward = realize(self.population[::-1], 4., 3)
        self.assertEqual(set(forward), set(backward))
        self.assertNotEqual(forward, realize(self.population, 4., 4))
        self.assertEqual(realize([entry(plunge_rate_per_yr=0.)], 4., 3), ())

    def test_splitting_an_entry_keeps_the_means(self):
        parts = (entry(plunge_rate_per_yr=2.), entry(entry_id="c", plunge_rate_per_yr=4.))
        self.assertEqual(expected_numbers(parts, 4.), expected_numbers([entry()], 4.))

    def test_frames(self):
        self.assertEqual(entry().detector_frame_solar_masses, (2e6, 20.))
        self.assertEqual(observer_rate_per_yr(6., 2.), 2.)

    def test_document_round_trip_and_rejection(self):
        document = json.loads(json.dumps(to_document(self.population)))
        self.assertEqual(from_document(document), self.population)
        for change in ({"weight": "number in band"}, {"mass_frame": "detector"},
                       {"schema": "other"}, {"entries": [{"entry_id": "x"}]},
                       {"entries": document["entries"]*2}):
            with self.assertRaises(ValueError):
                from_document({**document, **change})

    def test_invalid_input(self):
        for change in (dict(spin=1.), dict(spin=float("nan")), dict(redshift=-1.),
                       dict(plunge_rate_per_yr=-1.), dict(in_band_duration_yr=0.),
                       dict(masses=(1e6, 10.)), dict(entry_id="")):
            with self.assertRaises(ValueError):
                entry(**change)
        with self.assertRaises(ValueError):
            realize([entry(), entry()], 4., 1)
        for bad in (0., float("inf")):
            with self.assertRaises(ValueError):
                expected_numbers([entry()], bad)
        with self.assertRaises(ValueError):
            realize([entry()], 4., -1)


if __name__ == "__main__":
    unittest.main()
