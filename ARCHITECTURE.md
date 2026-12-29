# EMRIs - Architecture

## Responsibilities

Detector-independent extreme mass-ratio inspiral waveform and population interfaces with optional LISA adapters.

EMRI source parameter sets, waveform configurations, weighted population data and observation adapters.

## Component boundary

Own detector-independent EMRI populations, waveform adapters and foreground/residual construction. Optional LISA observations use LISA-TDI and LISA-Noise; inference and detector-specific estimators remain outside the physical library.

The scientific or technical implementation owns its domain contracts and exposes tested interfaces. Data formats may vary by workload but shared schema versions, units, axes and provenance remain explicit. Native implementations use stable data interfaces and are independently validated. Release dependencies are versioned only when compatible artifacts exist; the initial integration contracts do not imply that dependencies have already been released.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |
| [GW-Sources](https://github.com/guillaumeboileaupro/GW-Sources) | Planned required integration dependency |
| [LISA-TDI](https://github.com/guillaumeboileaupro/LISA-TDI) | Optional adapter or integration |

```mermaid
flowchart TD
  USER[User workflow] --> API[Public or local interface]
  API --> IMPL[EMRIs implementation]
  IMPL --> OUT[EMRIs results and diagnostics]
  IMPL --> DEP0[GW-Core]
  IMPL --> DEP1[GW-Sources]
  IMPL -. optional .-> OPT0[LISA-TDI]
```

## Execution

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Implement validated population weighting and residual covariance kernels in Rust; connect C++/GPU waveform libraries through explicit interfaces, preserving separate physical model and subtraction uncertainty.

## Versioning

- Independent semantic-versioned releases.
- Version constraints and schema compatibility tests before adding runtime dependencies.
- Native bindings are optional until their platform builds and numerical checks pass.
- No circular dependency between implementation packages.


## Shared physical constants

Consume [GW-Constants](https://github.com/guillaumeboileaupro/GW-Constants) at a pinned compatible catalog version when physical or detector reference values are needed. Do not introduce local duplicates. Keep explicit model parameters, actual orbits, and historical reproduction fixtures distinct from the universal catalog.
