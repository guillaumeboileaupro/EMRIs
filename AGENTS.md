# EMRIs - Development guide

## Scope

Detector-independent extreme mass-ratio inspiral waveform and population interfaces with optional LISA adapters.

## Ownership and interface boundaries

Own detector-independent EMRI populations, waveform adapters and foreground/residual construction. Optional LISA observations use LISA-TDI and LISA-Noise; inference and detector-specific estimators remain outside the physical library.

## Working on this repository

- Keep domain responsibilities and interface contracts explicit.
- Maintain documented units, parameter conventions, error handling and validation fixtures.
- Add tests for changed behavior and boundary conditions.
- For numerical changes, record reference comparisons and tolerances.
- For optimization changes, compare elapsed time, peak memory and numerical agreement.
- Keep dependency releases and contracts compatible with their documented versions.

## Development sequence

1. Select a task and checkpoint in [TODO.md](TODO.md); read its acceptance criteria in [DEV_PLAN.md](DEV_PLAN.md).
2. Define input/output contracts, units, supported domain, failure states and the smallest independent fixture before implementing behavior.
3. Keep optional backends independently installable. Compare scientifically meaningful outputs using an independently justified tolerance; record runtime and peak memory for performance changes.
4. Extend tests for normal, boundary and invalid cases. Distinguish contract fixtures from physical reference results. Update the matching task only when evidence exists.

## Domain priorities

- EMRI-01.1: Define populations and realizations.
- EMRI-02.1: Compare waveform approximations.
- EMRI-03.1: Develop foreground spectra and time realizations.
- EMRI-04.1: Develop optional LISA observation interface.
- EMRI-05.1: Separate detection, resolution and subtraction states.
- EMRI-05.2: Develop waveform residual accounting.
- EMRI-05.3: Characterize statistical properties.
- EMRI-06.1: Build independent scientific reference comparisons.

## Checks

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

See [requirements](SPECIFICATIONS.md), [architecture](ARCHITECTURE.md) and [validation](docs/VALIDATION.md).

## Native production and shared constants (architecture decision 2026-12-27)

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Implement validated population weighting and residual covariance kernels in Rust; connect C++/GPU waveform libraries through explicit interfaces, preserving separate physical model and subtraction uncertainty.

Use a pinned GW-Constants catalog for production physical literals; do not replace independent reference tests, versioned historical inputs or adjustable model parameters. New numerical production work must include a native path and independent equivalence, resource and deployment checks. Existing Python implementations remain references until corresponding native gates pass.
