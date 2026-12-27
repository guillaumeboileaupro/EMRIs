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

## Implemented numerical reference and current limitations

- EMRI-05.1: explicit nested source sets, unique identifiers and disjoint partitions are tested on controlled fixtures.
- EMRI-05.2: exact and imperfect waveform subtraction, noise retention, constructive and destructive interference, grid length and finite values are tested.
- EMRI-05.3: the participation ratio is tested on equal, dominant and extremely small positive contributions. All-zero contributions are rejected.
- Limitations: inputs are already aligned real waveforms; this is not an EMRI waveform generator, detection or resolution algorithm, population PSD prediction, PSD/CSD estimator or non-Gaussianity analysis.
