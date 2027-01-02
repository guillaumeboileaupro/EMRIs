# SPDX-License-Identifier: GPL-3.0-only
"""Compare the waveform adapter with an independent perturbative calculation.

    python -m emris.waveform_evidence OUTPUT_FILE --data DIRECTORY [--download]

Needs the optional dependency ``emris[few]`` and its 116 MB of tables.
"""
import argparse
from dataclasses import asdict
import json
from math import sqrt
from pathlib import Path
import platform
import time

import numpy as np

from . import schwarzschild_reference as reference
from .population import MassPair
from .waveforms import SCHWARZSCHILD, WaveformRequest, generate

SCHEMA = "emris/waveform-evidence/1"
ORBITS = ((10., 0.), (10., .3), (12., .5), (7.5, .2))
TEST_PARTICLE = MassPair(1e6, .01)  # negligible inspiral during the compared samples
INSPIRAL = (8., 6.5)  # circular evolution, initial and final p
# Limits, chosen from the requirement of a coherent comparison: 1e-3 of the
# waveform norm is a mismatch below 1e-6, and 1e-5 of the phase is 1 rad in
# 1e5 rad, the phase of an inspiral in the band.
FREQUENCY, FLUX, WAVEFORM, PHASE, SCALING = 1e-9, 1e-4, 1e-3, 1e-5, 1e-6


def _request(**changes):
    values = dict(masses=MassPair(1e6, 1.), semilatus_rectum=10., eccentricity=.3, redshift=0.,
                  luminosity_distance_gpc=1., theta=.7, phi=.2, sample_interval_s=10.,
                  duration_s=2e4)
    return WaveformRequest(**(values | changes))


def _difference(a, b):
    """Norm of a - b relative to the norm of b, without any alignment."""
    return float(sqrt(np.vdot(a-b, a-b).real/np.vdot(b, b).real))


def _strain(waveform):
    return waveform.plus-1j*waveform.cross


def circular_phase(p_start: float, p_end: float, nodes: int = 7) -> tuple[float, float]:
    """Time and azimuthal phase, times the symmetric mass ratio, of a circular inspiral.

    Energy balance with the reference fluxes, interpolated by a polynomial in
    p after division by the quadrupole flux.
    """
    grid = np.polynomial.chebyshev.chebpts1(nodes)
    middle, half = (p_start+p_end)/2, (p_start-p_end)/2
    ratio = [reference.energy_and_momentum_flux(
        reference.harmonics(float(middle+half*x), 0., cut=1e-6))[0]
        / (6.4*(middle+half*x)**-5) for x in grid]
    fit = np.polynomial.chebyshev.Chebyshev.fit(grid, ratio, nodes-1, domain=[-1, 1])
    x, weight = np.polynomial.legendre.leggauss(40)
    p = middle+half*x
    energy_slope = (p-6)/(2*(p*(p-3))**1.5)
    time_rate = energy_slope/(6.4*p**-5*fit(x))*weight*half
    return float(time_rate.sum()), float((time_rate*p**-1.5).sum())


def build(data_directory, download: bool = False) -> dict:
    started = time.perf_counter()
    first = generate(_request(masses=TEST_PARTICLE), data_directory, download=download, mode_threshold=1e-9)
    from few.trajectory.inspiral import EMRIInspiral
    from few.trajectory.ode import SchwarzEccFlux
    from few.utils.constants import MRSUN_SI, MTSUN_SI, Gpc
    from few.utils.geodesic import get_fundamental_frequencies

    rates = SchwarzEccFlux()
    checks, orbits = {}, []

    def check(name, value, limit):
        value = max(float(value), checks.get(name, {"value": 0.})["value"])
        checks[name] = {"value": value, "limit": limit, "passed": bool(value <= limit)}

    for p, e in ORBITS:
        o = reference.orbit(p, e)
        modes = reference.harmonics(p, e)
        energy, momentum = reference.energy_and_momentum_flux(modes)
        w = get_fundamental_frequencies(0., p, e, 1.)
        check("orbital_frequency_error", max(abs(w[0]/o.omega_phi-1), abs(w[2]/o.omega_r-1)),
              FREQUENCY)
        few = rates.interpolate_flux_grids(p, e, o.omega_phi)
        flux_error = (float(few[0]/-energy-1), float(few[1]/-momentum-1))
        check("flux_error", max(map(abs, flux_error)), FLUX)
        request = _request(masses=TEST_PARTICLE, semilatus_rectum=p, eccentricity=e)
        waveform = generate(request, data_directory, mode_threshold=1e-9)
        total = request.masses.primary_solar_masses+request.masses.secondary_solar_masses
        reduced = (request.masses.primary_solar_masses*request.masses.secondary_solar_masses
                   / total)
        times = np.arange(len(waveform.plus))*request.sample_interval_s/(total*MTSUN_SI)
        expected = reference.snapshot(modes, times, request.theta, request.phi)
        expected *= reduced*MRSUN_SI/(request.luminosity_distance_gpc*Gpc)
        error = _difference(_strain(waveform), expected)
        check("waveform_difference", error, WAVEFORM)
        orbits.append({
            "semilatus_rectum": p, "eccentricity": e, "reference_harmonics": len(modes),
            "reference_maximum_l": modes[-1].l,
            "energy_flux": energy, "angular_momentum_flux": momentum,
            "horizon_fraction": sum(h.horizon for h in modes)/energy,
            "flux_error": flux_error, "waveform_difference": error})

    # Long circular evolution: same start and end radius in both calculations.
    masses = (1e6, 10.)
    nu = masses[0]*masses[1]/sum(masses)**2
    duration, phase = (x/nu for x in circular_phase(*INSPIRAL))
    t, p, _, _, azimuth, _, _ = EMRIInspiral(func=SchwarzEccFlux)(
        *masses, 0., INSPIRAL[0], 0., 1., T=10., err=1e-11,
        new_t=np.array([0., duration*sum(masses)*MTSUN_SI]), upsample=True)[:7]
    check("circular_phase_error", abs((azimuth[1]-azimuth[0])/phase-1), PHASE)

    # Convergence of the adapter with its two numerical settings.
    base = _request(duration_s=1e5)
    fine = _strain(generate(base, data_directory, mode_threshold=1e-9))
    convergence = {"mode_threshold": {}, "trajectory_error": {}}
    for threshold in (1e-3, 1e-5, 1e-7):
        other = generate(base, data_directory, mode_threshold=threshold)
        convergence["mode_threshold"][f"{threshold:g}"] = {
            "harmonics": len(other.harmonics), "difference": _difference(_strain(other), fine)}
    base = _request(masses=MassPair(1e6, 50.), duration_s=5e6)
    fine = _strain(generate(base, data_directory, trajectory_error=1e-13))
    for error in (1e-7, 1e-9, 1e-11):
        other = generate(base, data_directory, trajectory_error=error)
        convergence["trajectory_error"][f"{error:g}"] = _difference(_strain(other), fine)
    check("default_truncation_difference",
          convergence["mode_threshold"]["1e-05"]["difference"], 1e-2)
    check("default_trajectory_difference", convergence["trajectory_error"]["1e-11"], WAVEFORM)

    # Redshift: times scale by 1 + z and the strain by (1 + z)/d.
    z = 1.5
    shifted = generate(_request(masses=TEST_PARTICLE, redshift=z, sample_interval_s=10*(1+z), duration_s=2e4*(1+z)),
                       data_directory, mode_threshold=1e-9)
    size = min(len(shifted.plus), len(first.plus))
    check("redshift_scaling_error",
          _difference(_strain(shifted)[:size]/(1+z), _strain(first)[:size]), SCALING)

    # Termination at the separatrix, with the time from the same energy balance.
    final = generate(_request(masses=MassPair(1e6, 100.), semilatus_rectum=8., eccentricity=.2,
                              duration_s=1e7), data_directory)
    check("separatrix_distance_error", abs(
        final.final_semilatus_rectum-6-2*final.final_eccentricity
        - SCHWARZSCHILD.separatrix_distance), 1e-3)
    return {
        "schema": SCHEMA, "qualification": "numerical comparison",
        "domain": asdict(SCHWARZSCHILD), "checks": checks,
        "measurements": {
            "orbits": orbits, "convergence": convergence,
            "circular_inspiral": {
                "semilatus_rectum": INSPIRAL, "masses_solar": masses, "phase_rad": phase,
                "phase_difference_rad": float(azimuth[1]-azimuth[0]-phase),
                "final_semilatus_rectum": float(p[1]),
                "duration_yr": duration*sum(masses)*MTSUN_SI/(365.25*86400)},
            "termination": {"state": final.termination, "end_time_s": final.end_time_s,
                            "final_semilatus_rectum": final.final_semilatus_rectum,
                            "final_eccentricity": final.final_eccentricity,
                            "samples": len(final.plus)},
            "wall_time_s": time.perf_counter()-started},
        "environment": {"python": platform.python_version(), "machine": platform.machine(),
                        "solar_mass_s": MTSUN_SI},
        "passed": all(c["passed"] for c in checks.values())}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Qualify the EMRI waveform adapter.")
    parser.add_argument("output", type=Path)
    parser.add_argument("--data", type=Path, required=True, help="directory of the FEW tables")
    parser.add_argument("--download", action="store_true", help="download missing tables (116 MB)")
    args = parser.parse_args(argv)
    if args.output.exists():
        parser.error(f"{args.output} exists")
    evidence = build(args.data, args.download)
    text = json.dumps(evidence, indent=2, sort_keys=True, allow_nan=False)+"\n"
    args.output.write_text(text, encoding="ascii")
    print(text, end="")
    return 0 if evidence["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
