# SPDX-License-Identifier: GPL-3.0-only
"""Explicit source-resolution states and coherently summed waveform residuals."""
from dataclasses import dataclass
from math import fsum, isfinite
from typing import Iterable, Mapping, Sequence


def _identifiers(values: Iterable[str]) -> frozenset[str]:
    seen = set()
    for value in values:
        if not isinstance(value, str) or not value.strip() or value in seen:
            raise ValueError("source identifiers must be unique nonempty strings")
        seen.add(value)
    return frozenset(seen)


@dataclass(frozen=True)
class SourcePartition:
    undetected: frozenset[str]
    detected_unresolved: frozenset[str]
    resolved_unsubtracted: frozenset[str]
    subtracted: frozenset[str]


def partition_sources(all_sources: Iterable[str], detected: Iterable[str],
                      resolved: Iterable[str], subtracted: Iterable[str]) -> SourcePartition:
    """Classify a realization when subtraction is restricted to resolved sources.

    Detection and resolution are explicit inputs, not inferred from SNR.
    """
    total, d, r, s = map(_identifiers, (all_sources, detected, resolved, subtracted))
    if not s <= r <= d <= total:
        raise ValueError("expected subtracted subset of resolved subset of detected subset of all")
    return SourcePartition(total-d, d-r, r-s, s)


def residual_samples(
    truth: Mapping[str, Sequence[float]],
    estimates: Mapping[str, Sequence[float]],
    noise: Sequence[float],
) -> tuple[float, ...]:
    """Return noise + sum(truth) - sum(estimates) on the same real sample grid.

    The caller must align time, units and response convention before calling.
    Estimates may cover a subset of truth identifiers; unmatched candidates
    require a separate false-positive analysis. Summation is coherent, so
    squaring the resulting series retains interference terms.
    """
    if not estimates.keys() <= truth.keys():
        raise ValueError("estimate identifiers must match truth")
    n = len(noise)
    if n == 0:
        raise ValueError("sample grid cannot be empty")
    if any(len(series) != n for series in (*truth.values(), *estimates.values())):
        raise ValueError("all waveforms must have matching sample count")
    result = []
    for i, sample in enumerate(noise):
        terms = [sample, *(series[i] for series in truth.values()),
                 *(-series[i] for series in estimates.values())]
        if not all(isfinite(value) for value in terms):
            raise ValueError("samples must be finite")
        result.append(fsum(terms))
    return tuple(result)


def effective_contributors(contributions: Iterable[float]) -> float:
    """Participation ratio (sum w)^2/sum(w^2), not a source count or rate."""
    values = tuple(contributions)
    if not values or any(not isfinite(x) or x < 0 for x in values):
        raise ValueError("expected finite nonnegative contributions")
    scale = max(values)
    if scale == 0:
        raise ValueError("effective count is undefined for zero total contribution")
    scaled = tuple(value/scale for value in values)
    return fsum(scaled)**2/fsum(x*x for x in scaled)
