# SPDX-License-Identifier: GPL-3.0-only
"""Deterministic source-subtraction fixture with machine-readable evidence.

    python -m emris.residual_evidence OUTPUT_DIRECTORY [--seed SEED]

A synthetic numerical fixture for notebooks. The sources are constant
sinusoids with an assumed amplitude distribution. They are not EMRI waveforms
and the catalogue is not an EMRI population or rate.
"""
import argparse
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
from math import cos, fsum, pi, sin, sqrt
from pathlib import Path
import platform
import random
from statistics import fmean, stdev

from .residuals import effective_contributors, partition_sources, residual_samples

SCHEMA = "emris/residual-evidence/1"
SAMPLES, SAMPLE_INTERVAL_S = 256, 10.
SOURCES, FIRST_BIN, BINS = 40, 10, 6  # several sources share every frequency
NOISE_SIGMA = 1e-20                   # white Gaussian noise per sample, strain
MINIMUM_SNR, DETECTION_SNR = 3., 5.
REALIZATIONS = 200
# Acceptance limits, chosen before evaluation: roundoff for identities,
# five standard errors for sampled statistics.
ROUNDOFF, STANDARD_ERRORS = 1e-12, 5.


def catalogue():
    """Fixed sources in order of decreasing amplitude, with explicit states.

    Amplitudes are quantiles of N(>A) proportional to A^-3. Fixture rules:
    detected if the optimal white-noise SNR is at least 5; resolved if no
    other detected source has the same frequency; subtracted if resolved,
    except for the weakest resolved source.
    """
    unit = NOISE_SIGMA*sqrt(2/SAMPLES)
    sources = {}
    for i in range(SOURCES):
        snr = MINIMUM_SNR*((i+.5)/SOURCES)**(-1/3)
        sources[f"s{i:02d}"] = {"bin": FIRST_BIN+i % BINS, "snr": snr, "amplitude": snr*unit}
    detected = [k for k, s in sources.items() if s["snr"] >= DETECTION_SNR]
    resolved = [k for k in detected
                if sum(sources[j]["bin"] == sources[k]["bin"] for j in detected) == 1]
    partition = partition_sources(sources, detected, resolved, resolved[:-1])
    for state in ("undetected", "detected_unresolved", "resolved_unsubtracted", "subtracted"):
        for name in getattr(partition, state):
            sources[name]["state"] = state
    return sources, partition


def _quadratures():
    """cos and sin of every used frequency, with the integer phase reduced."""
    return {b: ([cos(2*pi*(b*n % SAMPLES)/SAMPLES) for n in range(SAMPLES)],
                [sin(2*pi*(b*n % SAMPLES)/SAMPLES) for n in range(SAMPLES)])
            for b in range(FIRST_BIN, FIRST_BIN+BINS)}


def _wave(table, source, c, s):
    x, y = table[source["bin"]]
    return [c*a+s*b for a, b in zip(x, y)]


def _power(series):
    return fsum(x*x for x in series)/len(series)


def _coherent_power(sources, phasors):
    """Mean square from summed phasors; no time series is used."""
    total = {}
    for name, (c, s) in phasors.items():
        a, b = total.get(sources[name]["bin"], (0., 0.))
        total[sources[name]["bin"]] = (a+c, b+s)
    return fsum(a*a+b*b for a, b in total.values())/2


def _standard_errors(values, expected):
    return abs(fmean(values)-expected)/(stdev(values)/sqrt(len(values)))


def build(seed: int):
    """Return (catalogue, first realization, evidence dictionary)."""
    if type(seed) is not int or not 0 <= seed < 2**53:
        raise ValueError("nonnegative integer seed below 2^53 required")
    sources, partition = catalogue()
    table = _quadratures()
    rng = random.Random(seed)
    zeros = [0.]*SAMPLES
    # Independent Gaussian errors of a linear two-quadrature amplitude fit
    # at known frequency in white noise, without confusion from other sources.
    error = NOISE_SIGMA*sqrt(2/SAMPLES)
    closure = coherent = 0.
    remaining, subtraction, interference, first = [], [], [], None
    for _ in range(REALIZATIONS):
        phase = {k: rng.uniform(0, 2*pi) for k in sources}
        truth = {k: (s["amplitude"]*cos(phase[k]), s["amplitude"]*sin(phase[k]))
                 for k, s in sources.items()}
        estimate = {k: (truth[k][0]+rng.gauss(0, error), truth[k][1]+rng.gauss(0, error))
                    for k in sorted(partition.subtracted)}
        noise = [rng.gauss(0, NOISE_SIGMA) for _ in range(SAMPLES)]
        waves = {k: _wave(table, sources[k], *z) for k, z in truth.items()}
        fitted = {k: _wave(table, sources[k], *z) for k, z in estimate.items()}
        kept = {k: v for k, v in waves.items() if k not in partition.subtracted}
        removed = {k: waves[k] for k in fitted}

        data = residual_samples(waves, {}, noise)
        residual = residual_samples(waves, fitted, noise)
        unsubtracted = residual_samples(kept, {}, zeros)
        imperfection = residual_samples(removed, fitted, zeros)
        closure = max(closure, max(abs(r-(n+u+e)) for r, n, u, e in zip(
            residual, noise, unsubtracted, imperfection))/sqrt(_power(residual)))

        difference = {k: (truth[k][0]-estimate[k][0], truth[k][1]-estimate[k][1]) for k in fitted}
        kept_phasors = {k: truth[k] for k in kept}
        for series, phasors in ((unsubtracted, kept_phasors), (imperfection, difference)):
            coherent = max(coherent, abs(_power(series)/_coherent_power(sources, phasors)-1))
        remaining.append(_power(unsubtracted))
        subtraction.append(_power(imperfection))
        incoherent = fsum(sources[k]["amplitude"]**2 for k in kept)/2
        interference.append(remaining[-1]/incoherent)
        if first is None:
            first = {"data": list(data), "residual": list(residual), "noise": noise,
                     "unsubtracted_signal": list(unsubtracted),
                     "subtraction_error": list(imperfection)}

    weights = [s["amplitude"]**2 for s in sources.values()]
    shares = [w/fsum(weights) for w in weights]
    counts = {k: sum(s["state"] == k for s in sources.values()) for k in
              ("undetected", "detected_unresolved", "resolved_unsubtracted", "subtracted")}
    expected_error = len(partition.subtracted)*error**2
    checks = {
        "residual_closure_error": (closure, ROUNDOFF),
        "coherent_power_error": (coherent, ROUNDOFF),
        "effective_contributors_error": (
            abs(effective_contributors(weights)*fsum(p*p for p in shares)-1), ROUNDOFF),
        "unassigned_sources": (float(abs(SOURCES-sum(counts.values()))), 0.),
        "unsubtracted_power_standard_errors": (_standard_errors(remaining, incoherent), STANDARD_ERRORS),
        "subtraction_error_power_standard_errors": (
            _standard_errors(subtraction, expected_error), STANDARD_ERRORS),
    }
    config = {"seed": seed, "rng": "Python random.Random (MT19937)", "realizations": REALIZATIONS,
              "sample_count": SAMPLES, "sample_interval_s": SAMPLE_INTERVAL_S,
              "sources": SOURCES, "first_frequency_bin": FIRST_BIN, "frequency_bins": BINS,
              "noise_sigma_strain": NOISE_SIGMA, "minimum_snr": MINIMUM_SNR,
              "detection_snr": DETECTION_SNR, "amplitude_distribution": "quantiles of N(>A) ~ A^-3",
              "waveform": "constant sinusoid; not an EMRI model"}
    try:
        package = version("emris")
    except PackageNotFoundError:
        package = "uninstalled source tree"
    evidence = {
        "schema": SCHEMA, "qualification": "numerical fixture", "configuration": config,
        "configuration_sha256": hashlib.sha256(
            json.dumps(config, sort_keys=True).encode()).hexdigest(),
        "environment": {"emris": package, "python": platform.python_version(),
                        "machine": platform.machine()},
        "checks": {name: {"value": value, "limit": limit, "passed": bool(value <= limit)}
                   for name, (value, limit) in checks.items()},
        "measurements": {
            "source_states": counts,
            "effective_contributors": effective_contributors(weights),
            "unsubtracted_power_strain2": {
                "mean": fmean(remaining), "standard_error": stdev(remaining)/sqrt(REALIZATIONS),
                "expected": incoherent},
            "subtraction_error_power_strain2": {
                "mean": fmean(subtraction), "standard_error": stdev(subtraction)/sqrt(REALIZATIONS),
                "expected": expected_error},
            "coherent_to_incoherent_power": {
                "minimum": min(interference), "maximum": max(interference),
                "standard_deviation": stdev(interference)}},
    }
    evidence["passed"] = all(c["passed"] for c in evidence["checks"].values())
    listing = [{"id": k, "frequency_hz": s["bin"]/(SAMPLES*SAMPLE_INTERVAL_S),
                "amplitude_strain": s["amplitude"], "snr": s["snr"], "state": s["state"]}
               for k, s in sources.items()]
    return listing, first, evidence


def write(directory: Path, seed: int) -> dict:
    """Write into a new directory; an existing one is never modified."""
    listing, samples, evidence = build(seed)
    directory = Path(directory)
    directory.mkdir(parents=True)
    evidence["files_sha256"] = {}
    for name, content in (("catalogue.json", listing), ("samples.json", samples)):
        data = (json.dumps(content, indent=1, allow_nan=False)+"\n").encode("ascii")
        (directory/name).write_bytes(data)
        evidence["files_sha256"][name] = hashlib.sha256(data).hexdigest()
    (directory/"evidence.json").write_text(
        json.dumps(evidence, indent=2, sort_keys=True, allow_nan=False)+"\n", encoding="ascii")
    return evidence


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Write a synthetic source-subtraction fixture.")
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seed", type=int, default=20270101)
    args = parser.parse_args(argv)
    evidence = write(args.directory, args.seed)
    print(json.dumps(evidence, indent=2, sort_keys=True))
    return 0 if evidence["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
