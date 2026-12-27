# Validation

`MassPair` validates basic mass ordering and computes a dimensionless mass ratio; this does not establish waveform model validity.

| Qualification | Evidence |
| --- | --- |
| Contract tests | Valid and invalid inputs, units, dimensions and schema compatibility. |
| Numerical checks | Explicit reference equations or calculations, independent fixtures and tolerances. |
| Integration | Versioned dependencies and reproducible end-to-end examples. |
| Performance | Input size, CPU/GPU model, wall time, peak memory, precision and scaling. |
| Release | Linux installation, artifact integrity and documented limitations. |

## Domain-specific checks

- EMRI-01: Specify masses, orbital parameters, spin conventions and population weights without assuming a single waveform model.
- EMRI-02: Implement model adapters with documented admissible parameter domains and independent numerical references.
- EMRI-03: Define sampling, normalization and spectral aggregation with explicit uncertainties.
- EMRI-04: Project waveforms through validated response models and construct reproducible signal and noise fixtures.
- EMRI-05: Specify detection, confusion and residual analysis experiments; distinguish numerical qualification from scientific conclusions.
- EMRI-06: Benchmark memory and runtime on representative populations; release synthetic examples and CLI.

Scientific results and performance targets are not established by documentation or contract tests alone.
