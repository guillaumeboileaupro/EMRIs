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
- Limitations: inputs are already aligned real waveforms; `emris.residuals` is not a detection or resolution algorithm, population PSD prediction, PSD/CSD estimator or non-Gaussianity analysis.

## Populations and realizations (EMRI-01.1)

`emris.realizations` separates four quantities: the plunge rate per observer year, the number in band at one time, the number that plunges during an observation and the number present at any time during it. Masses are in the source frame; rates and durations are in the observer frame. The spin is dimensionless, positive for prograde orbits.

| Check | Separate reference |
| --- | --- |
| Means | Values calculated by hand for two entries |
| Realizations | Poisson mean and variance for the three counts, 1,000 seeds, five standard errors |
| Steady state | The number in band is the same at the start and near the end of the observation |
| Weights | Splitting an entry keeps all means |
| Random streams | Results do not depend on the entry order |
| Schema | JSON round trip; a different frame, weight or field is rejected |

Limits: numerical fixture; steady Poisson population. In-band durations are inputs, they are not computed from an inspiral model. No published EMRI rate is used or tested.

## Waveforms (EMRI-02.1)

`emris.waveforms` calls FastEMRIWaveforms (FEW) 2.2.1.post1, model `FastSchwarzschildEccentricFluxBicubic`. Requests outside this domain are rejected before the backend is called:

| Quantity | Declared domain |
| --- | --- |
| Spin | 0 only; the orbit is then always planar |
| Initial eccentricity | 0 to 0.7 |
| Initial semi-latus rectum p | above max(6.1 + 2e, min(10, 0.1 + 14e)), at most 16 + 2e |
| Mass ratio | at most 1e-4; choice of this project, FEW has no limit |
| Harmonics | l up to 10, abs(n) up to 30; weak ones dropped by `mode_threshold` |
| Duration | at most 2^24 samples |
| Sampling | the highest retained harmonic is below the Nyquist frequency |
| Termination | requested duration, or p = 6 + 2e + 0.1; no plunge or ringdown |
| Order | adiabatic, first-order dissipative fluxes. Conservative and second-order self-force are missing; the phase error is of order one radian for any mass ratio and is not estimated |

`emris.schwarzschild_reference` is the independent calculation. It integrates the Regge-Wheeler equation and the Teukolsky source for a geodesic, and reads no FEW table. Its own tests use the post-Newtonian quadrupole flux, the Newtonian eccentric fluxes, the leading horizon absorption and the quadrupole formula for the polarization sign.

```bash
python -m emris.waveform_evidence waveforms.json --data DIRECTORY --download
```

The command takes about three minutes and 1.8 GB of memory. It uses no random numbers. Limits were set before the evaluation.

| Check | Result | Limit |
| --- | --- | --- |
| Orbital frequencies, relative | 1e-12 | 1e-9 |
| Energy and angular-momentum fluxes, horizon included, relative | 4e-6 | 1e-4 |
| Waveform over 2e4 s, norm of the difference, no alignment | 6e-4 | 1e-3 |
| Phase of a circular inspiral from p = 8 to 6.5, relative | 1.6e-7 (0.013 rad in 84,595 rad) | 1e-5 |
| Default harmonic selection against 1e-9 | 5e-3 | 1e-2 |
| Default trajectory tolerance against 1e-13 | 1e-6 | 1e-3 |
| Redshift: times by 1 + z, strain by (1 + z)/d | 3e-14 | 1e-6 |
| Distance of the end point to the separatrix condition | 3e-17 | 1e-3 |

Frequencies, fluxes and waveforms are compared at (p, e) = (10, 0), (10, 0.3), (12, 0.5) and (7.5, 0.2). The waveform comparison uses a mass ratio of 1e-8, so that the orbit does not change during the samples.

The first version used FEW's default amplitudes, which come from a neural network. Their waveform difference was about 5e-3, above the limit. The adapter therefore uses the tabulated amplitudes; the limit was not changed.

FEW returns -(h_plus - i h_cross) in the (theta, phi) basis of the source frame. The adapter corrects this sign.

Limits: no spin, no inclination; eccentricities between 0.5 and 0.7 are accepted but not compared; an eccentric inspiral is compared through its fluxes, not its accumulated phase. Physical constants are those of FEW's own dependency `lisaconstants`, not GW-Constants.
