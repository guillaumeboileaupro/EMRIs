# SPDX-License-Identifier: GPL-3.0-only
"""EMRI event rates, in-band numbers and discrete realizations.

An event rate counts plunges per observer year. The in-band number counts
sources that are emitting in the band at one time. For a steady population
it is the rate times the in-band duration. Both durations and rates here are
in the observer frame; masses are in the source frame. In-band durations are
inputs: this module contains no waveform or inspiral model.
"""
from dataclasses import dataclass
from math import fsum, isfinite
import random
from typing import Iterable, Mapping

from .population import MassPair

SCHEMA = "emris/population/1"


@dataclass(frozen=True)
class PopulationEntry:
    """Sources with common properties; the weight is a plunge rate.

    spin is the dimensionless spin of the massive black hole, positive when
    the orbit is prograde and negative when it is retrograde.
    """
    entry_id: str
    masses: MassPair
    spin: float
    redshift: float
    plunge_rate_per_yr: float
    in_band_duration_yr: float

    def __post_init__(self):
        if not isinstance(self.entry_id, str) or not self.entry_id.strip():
            raise ValueError("entry_id must not be empty")
        if not isinstance(self.masses, MassPair):
            raise ValueError("source-frame MassPair required")
        if not isfinite(self.spin) or abs(self.spin) >= 1:
            raise ValueError("dimensionless spin must be between -1 and 1")
        for name in ("redshift", "plunge_rate_per_yr"):
            value = getattr(self, name)
            if not isfinite(value) or value < 0:
                raise ValueError(f"{name} must be nonnegative and finite")
        if not isfinite(self.in_band_duration_yr) or self.in_band_duration_yr <= 0:
            raise ValueError("in-band duration must be positive and finite")

    @property
    def detector_frame_solar_masses(self) -> tuple[float, float]:
        scale = 1+self.redshift
        return (self.masses.primary_solar_masses*scale, self.masses.secondary_solar_masses*scale)

    @property
    def expected_in_band(self) -> float:
        """Mean number of sources in the band at any one time."""
        return self.plunge_rate_per_yr*self.in_band_duration_yr


def observer_rate_per_yr(source_rate_per_yr: float, redshift: float) -> float:
    """Convert a rate per source-frame year into a rate per observer year."""
    if not isfinite(source_rate_per_yr) or source_rate_per_yr < 0:
        raise ValueError("rate must be nonnegative and finite")
    if not isfinite(redshift) or redshift < 0:
        raise ValueError("redshift must be nonnegative and finite")
    return source_rate_per_yr/(1+redshift)


def _observation(duration):
    if not isfinite(duration) or duration <= 0:
        raise ValueError("observation duration must be positive and finite")


@dataclass(frozen=True)
class ExpectedNumbers:
    plunge_rate_per_yr: float
    in_band_at_one_time: float
    plunging_during_observation: float
    present_during_observation: float


def expected_numbers(entries: Iterable[PopulationEntry], observation_yr: float) -> ExpectedNumbers:
    """Means of four different quantities, which must not be interchanged."""
    _observation(observation_yr)
    entries = tuple(entries)
    rate = fsum(e.plunge_rate_per_yr for e in entries)
    in_band = fsum(e.expected_in_band for e in entries)
    return ExpectedNumbers(rate, in_band, rate*observation_yr, in_band+rate*observation_yr)


@dataclass(frozen=True)
class Source:
    """One source. Times are in observer years from the start of observation."""
    entry_id: str
    entry_time_yr: float
    plunge_time_yr: float

    def in_band(self, time_yr: float) -> bool:
        return self.entry_time_yr <= time_yr < self.plunge_time_yr


def realize(entries: Iterable[PopulationEntry], observation_yr: float,
            seed: int) -> tuple[Source, ...]:
    """Draw every source that is in the band during [0, observation_yr).

    Plunges form a Poisson process for each entry. Streams depend on the
    seed and the entry identifier, not on the order of the entries.
    """
    _observation(observation_yr)
    if type(seed) is not int or seed < 0:
        raise ValueError("nonnegative integer seed required")
    result, names = [], set()
    for e in entries:
        if e.entry_id in names:
            raise ValueError("entry_id must be unique")
        names.add(e.entry_id)
        if e.plunge_rate_per_yr == 0:
            continue
        rng = random.Random(f"{seed}:{e.entry_id}")
        time = rng.expovariate(e.plunge_rate_per_yr)
        while time < observation_yr+e.in_band_duration_yr:
            result.append(Source(e.entry_id, time-e.in_band_duration_yr, time))
            time += rng.expovariate(e.plunge_rate_per_yr)
    return tuple(result)


_FIELDS = {"entry_id", "primary_solar_masses", "secondary_solar_masses", "spin", "redshift",
           "plunge_rate_per_yr", "in_band_duration_yr"}


def to_document(entries: Iterable[PopulationEntry]) -> dict:
    """JSON-compatible catalogue with explicit frames and weight meaning."""
    return {"schema": SCHEMA, "mass_frame": "source", "time_frame": "observer",
            "weight": "plunges per observer year",
            "entries": [{"entry_id": e.entry_id,
                         "primary_solar_masses": e.masses.primary_solar_masses,
                         "secondary_solar_masses": e.masses.secondary_solar_masses,
                         "spin": e.spin, "redshift": e.redshift,
                         "plunge_rate_per_yr": e.plunge_rate_per_yr,
                         "in_band_duration_yr": e.in_band_duration_yr} for e in entries]}


def from_document(document: Mapping) -> tuple[PopulationEntry, ...]:
    """Read a catalogue; any other schema, frame, weight or field is an error."""
    expected = to_document(())
    if (set(document) != set(expected)
            or any(document[k] != v for k, v in expected.items() if k != "entries")):
        raise ValueError("unsupported population schema, frame or weight")
    result = []
    for row in document["entries"]:
        if set(row) != _FIELDS:
            raise ValueError("population fields do not match the schema")
        row = dict(row)
        masses = MassPair(row.pop("primary_solar_masses"), row.pop("secondary_solar_masses"))
        result.append(PopulationEntry(masses=masses, **row))
    if len({e.entry_id for e in result}) != len(result):
        raise ValueError("entry_id must be unique")
    return tuple(result)
