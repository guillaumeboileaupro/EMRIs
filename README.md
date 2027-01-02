# EMRIs

Detector-independent extreme mass-ratio inspiral waveform and population interfaces with optional LISA adapters.

## Scope

EMRI source parameter sets, waveform configurations, weighted population data and observation adapters.

## Development status

`MassPair` validates basic mass ordering and computes a dimensionless mass ratio; this does not establish waveform model validity.

SourcePartition separates detection, resolution and subtraction states. Coherent real-sample residuals and effective contribution counts complement MassPair.

`emris.waveforms` generates waveforms of equatorial inspirals without spin through the optional FastEMRIWaveforms backend, inside a declared domain. See [validation](docs/VALIDATION.md). No astrophysical population or detector response exists here yet.

## Technology

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Implement validated population weighting and residual covariance kernels in Rust; connect C++/GPU waveform libraries through explicit interfaces, preserving separate physical model and subtraction uncertainty.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |
| [GW-Sources](https://github.com/guillaumeboileaupro/GW-Sources) | Planned required integration dependency |
| [LISA-TDI](https://github.com/guillaumeboileaupro/LISA-TDI) | Optional adapter or integration |
| [FastEMRIWaveforms](https://github.com/BlackHolePerturbationToolkit/FastEMRIWaveforms) | Optional waveform backend, `emris[few]` |

## Development

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

- [Requirements](SPECIFICATIONS.md)
- [Architecture](ARCHITECTURE.md)
- [Development plan](DEV_PLAN.md)
- [Tasks](TODO.md)
- [Validation](docs/VALIDATION.md)
- [User workflows](docs/USER_EXPERIENCE.md)
- [Notebook interface](docs/NOTEBOOK_INTERFACE.md)

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).
