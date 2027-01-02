# SPDX-License-Identifier: GPL-3.0-only
"""Waveform adapter with an explicit domain of validity.

The only backend is FastEMRIWaveforms (FEW), an optional dependency:
``pip install 'emris[few]'``. Without it, ``generate`` raises; no simpler
waveform replaces it. Harmonic amplitudes come from FEW's tables, not from its
neural network, which is less accurate. Requests outside the declared domain raise
``ValueError`` before the backend is called.

Masses are source-frame masses. Sample interval, duration and times are in
the observer frame.
"""
from dataclasses import asdict, dataclass
from functools import lru_cache
from importlib.metadata import PackageNotFoundError, version
from math import ceil, isfinite, pi
import os
from pathlib import Path

from .population import MassPair

FEW_VERSION = "2.2.1.post1"


@dataclass(frozen=True)
class WaveformDomain:
    """Domain declared by an adapter, in units of the primary mass for p."""

    model: str
    backend: str
    spin: float
    inclination: str
    maximum_eccentricity: float
    maximum_mass_ratio: float
    maximum_l: int
    maximum_abs_n: int
    separatrix_distance: float  # the inspiral stops at p = 6 + 2e + this value
    maximum_samples: int
    order: str

    def semilatus_rectum_range(self, eccentricity: float) -> tuple[float, float]:
        """Exclusive lower and inclusive upper limit of the initial p."""
        e = eccentricity
        return (max(6+2*e+self.separatrix_distance, min(10., .1+14*e)), 16+2*e)


SCHWARZSCHILD = WaveformDomain(
    model="FastSchwarzschildEccentricFluxBicubic", backend=f"fastemriwaveforms=={FEW_VERSION}",
    spin=0., inclination="equatorial (any orbital plane, no spin)",
    maximum_eccentricity=.7, maximum_mass_ratio=1e-4, maximum_l=10, maximum_abs_n=30,
    separatrix_distance=.1, maximum_samples=2**24,
    order="adiabatic: first-order dissipative fluxes; no conservative or second-order "
          "self-force, no secondary spin, no plunge or ringdown")


@dataclass(frozen=True)
class WaveformRequest:
    """One source and its sampling.

    The orbit starts at periapsis passage phase ``radial_phase`` and azimuth
    ``azimuthal_phase``. ``theta`` and ``phi`` are the direction to the observer
    in the source frame, whose z axis is the orbital angular momentum.
    """

    masses: MassPair
    semilatus_rectum: float
    eccentricity: float
    redshift: float
    luminosity_distance_gpc: float
    theta: float
    phi: float
    sample_interval_s: float
    duration_s: float
    spin: float = 0.
    azimuthal_phase: float = 0.
    radial_phase: float = 0.

    def check(self, domain: WaveformDomain) -> None:
        for name, value in asdict(self).items():
            if name != "masses" and not isfinite(value):
                raise ValueError(f"{name} must be finite")
        if self.redshift < 0 or self.luminosity_distance_gpc <= 0:
            raise ValueError("nonnegative redshift and positive distance required")
        if self.sample_interval_s <= 0 or self.duration_s < self.sample_interval_s:
            raise ValueError("positive sample interval, not longer than the duration, required")
        if not 0 <= self.theta <= pi:
            raise ValueError("theta must be between 0 and pi")
        if self.spin != domain.spin:
            raise ValueError(f"{domain.model} requires spin {domain.spin}")
        if not 0 <= self.eccentricity <= domain.maximum_eccentricity:
            raise ValueError(f"eccentricity must be between 0 and {domain.maximum_eccentricity}")
        low, high = domain.semilatus_rectum_range(self.eccentricity)
        if not low < self.semilatus_rectum <= high:
            raise ValueError(f"semilatus_rectum must be above {low:.6g} and at most {high:.6g}")
        if self.masses.mass_ratio > domain.maximum_mass_ratio:
            raise ValueError(f"mass ratio must be at most {domain.maximum_mass_ratio}")
        if self.duration_s/self.sample_interval_s > domain.maximum_samples:
            raise ValueError(f"at most {domain.maximum_samples} samples per waveform")


@dataclass(frozen=True)
class Waveform:
    """Strain sampled from t = 0 until the termination.

    The polarization basis is (e_theta, e_phi) of the source frame: seen along
    z, a circular orbit at azimuth 0 has h_plus = -4 (G mu/c^2 d) (v/c)^2 < 0.
    """

    plus: object   # NumPy arrays
    cross: object
    sample_interval_s: float
    end_time_s: float           # observer frame
    termination: str            # "duration" or "separatrix"
    final_semilatus_rectum: float
    final_eccentricity: float
    orbital_phase_rad: float    # accumulated azimuthal phase
    harmonics: tuple            # retained (l, m, n); each includes (l, -m, -n)
    highest_frequency_hz: float
    domain: WaveformDomain


@lru_cache(maxsize=2)
def _backend(data_directory: str, download: bool):
    try:
        installed = version("fastemriwaveforms")
    except PackageNotFoundError:
        raise RuntimeError("no waveform backend: install 'emris[few]'") from None
    if installed != FEW_VERSION:
        raise RuntimeError(f"fastemriwaveforms {FEW_VERSION} required, found {installed}")
    # FEW reads its configuration at first use in a process.
    os.environ.update(FEW_FILE_STORAGE_DIR=data_directory, FEW_FILE_DOWNLOAD_DIR=data_directory,
                      FEW_FILE_ALLOW_DOWNLOAD="true" if download else "false")
    import few
    from few.waveform import FastSchwarzschildEccentricFluxBicubic

    used = Path(few.get_file_manager().storage_dir)
    if used.resolve() != Path(data_directory):
        raise RuntimeError(f"FEW is already configured with the data directory {used}")
    return FastSchwarzschildEccentricFluxBicubic(force_backend="cpu")


def generate(request: WaveformRequest, data_directory, *, download: bool = False,
             mode_threshold: float = 1e-5, trajectory_error: float = 1e-11) -> Waveform:
    """Generate one waveform with FEW on the CPU.

    ``data_directory`` holds the FEW tables (116 MB). They are downloaded only
    with ``download=True``. ``mode_threshold`` is the fraction of power at which
    harmonics are dropped, ``trajectory_error`` the integrator tolerance.
    """
    domain = SCHWARZSCHILD
    request.check(domain)
    if not (0 < mode_threshold < 1 and 0 < trajectory_error < 1):
        raise ValueError("thresholds must be between 0 and 1")
    directory = Path(data_directory).resolve()
    if not directory.is_dir():
        raise ValueError(f"data directory not found: {directory}")
    model = _backend(str(directory), download)
    import numpy as np
    from few.utils.constants import MTSUN_SI, YRSID_SI

    stretch = 1+request.redshift
    # Redshifted masses and the luminosity distance give the observed waveform.
    m1 = request.masses.primary_solar_masses*stretch
    m2 = request.masses.secondary_solar_masses*stretch
    dt, years = request.sample_interval_s, request.duration_s/YRSID_SI
    initial = {"Phi_phi0": request.azimuthal_phase, "Phi_r0": request.radial_phase}
    model.inspiral_kwargs["err"] = trajectory_error
    strain = model(m1, m2, request.semilatus_rectum, request.eccentricity, request.theta,
                   request.phi, dist=request.luminosity_distance_gpc, dt=dt, T=years,
                   mode_selection_threshold=mode_threshold, **initial)
    t, p, e, _, phase, _, _ = model.inspiral_generator(
        m1, m2, 0., request.semilatus_rectum, request.eccentricity, 1., T=years, dt=dt,
        err=trajectory_error, **initial)[:7]
    end = float(t[-1])
    p1, e1 = float(p[-1]), float(e[-1])
    plunged = p1 <= 6+2*e1+domain.separatrix_distance*(1+1e-3)
    if not plunged and abs(end-request.duration_s) > max(dt, 1e-6*request.duration_s):
        raise RuntimeError("the inspiral stopped before the separatrix and the requested duration")
    modes = tuple(sorted((int(a), int(b), int(c))
                         for a, b, c in zip(model.ls, model.ms, model.ns)))
    from few.utils.geodesic import get_fundamental_frequencies

    highest = 0.
    for p2, e2 in ((request.semilatus_rectum, request.eccentricity), (p1, e1)):
        w = get_fundamental_frequencies(0., p2, e2, 1.)
        highest = max(highest, max(abs(m*w[0]+n*w[2]) for _, m, n in modes)
                      / (2*pi*(m1+m2)*MTSUN_SI))
    if highest >= .5/dt:
        raise ValueError(f"sample interval too long: harmonics reach {highest:.3g} Hz, "
                         f"the Nyquist frequency is {.5/dt:.3g} Hz")
    keep = min(len(strain), int(end/dt*(1+1e-12))+1, ceil(request.duration_s/dt))
    # FEW returns -(h_plus - i h_cross) in the basis documented in Waveform.
    strain = np.asarray(strain[:keep])
    return Waveform(-strain.real, strain.imag.copy(), dt, end,
                    "separatrix" if plunged else "duration", p1, e1,
                    float(phase[-1]-phase[0]), modes, highest, domain)
