# Notebook interface

This page lists the EMRIs interfaces that scientific notebooks can use, the evidence available for them and what remains unqualified. Notebooks call these functions; they do not reimplement them.

**There is no astrophysical population model or detector response in this repository yet.** `emris.waveforms` gives waveforms for equatorial orbits without spin; spinning black holes are not covered. `emris.realizations` turns supplied rates and durations into numbers and realizations. Notebooks that need them are blocked; see the table of open items.

## Installation

EMRIs has no published release and no required dependency outside the Python standard library (Python 3.10 or later). Waveforms need the extra `emris[few]` and Python 3.12 or later. Pin a full commit SHA and record it with the notebook output:

```bash
python -m pip install "emris @ git+https://github.com/guillaumeboileaupro/EMRIs.git@<commit>"
```

## Reproducible evidence

```bash
python -m emris.residual_evidence results/emris --seed 20270101
```

The command creates a new directory, prints the evidence and exits with status 1 if a check fails. It needs no network, about two seconds and 25 MB of memory.

| File | Content |
| --- | --- |
| `evidence.json` | Configuration, seed, software versions, check values with limits, measurements with standard errors, file digests; schema `emris/residual-evidence/1` |
| `catalogue.json` | 40 synthetic sources: `id`, `frequency_hz`, `amplitude_strain`, `snr`, `state` |
| `samples.json` | First realization, 256 samples at 10 s, strain: `data`, `residual`, `noise`, `unsubtracted_signal`, `subtraction_error` |

The sources are constant sinusoids that share six frequencies, so they overlap by construction. The amplitudes are quantiles of N(>A) proportional to A^-3. The source states follow rules fixed in the code: detected from an optimal SNR of 5, resolved if no other detected source has the same frequency, subtracted if resolved, except for the weakest resolved source.

| Check | Limit | Meaning |
| --- | --- | --- |
| Residual closure | 1e-12 relative | Residual = noise + unsubtracted signal + subtraction error, sample by sample |
| Coherent power | 1e-12 relative | The sample power equals the power of the summed source phasors, including cross terms |
| Effective contributors | 1e-12 relative | The participation ratio equals 1/sum(p^2) |
| Unassigned sources | 0 | Every source has exactly one state |
| Unsubtracted power | 5 standard errors | Its mean over 200 random-phase realizations equals the incoherent sum |
| Subtraction error power | 5 standard errors | Its mean equals 2 sigma^2/N per subtracted source |

`measurements` also gives the spread of the coherent to incoherent power ratio. Single realizations differ widely from the incoherent sum, even though the average agrees. Repeated runs in the same environment give identical files; compare values with tolerances between environments.

## Supported interfaces

| Interface | Input | Output |
| --- | --- | --- |
| `emris.realizations.expected_numbers`, `realize` | `PopulationEntry` values with plunge rates per observer year and in-band durations in yr, observation in yr, seed | Four expected numbers; `Source` list with entry and plunge times. `to_document` and `from_document` give JSON, schema `emris/population/1` |
| `emris.waveforms.generate` | `WaveformRequest`: source-frame masses, initial p and e, redshift, luminosity distance in Gpc, source-frame observer direction, observer-frame sampling in s; directory of the FEW tables | `Waveform`: plus and cross strain, end time, termination, retained harmonics. Domain and evidence in [validation](VALIDATION.md) |
| `population.MassPair` | Primary and secondary mass in solar masses | Validated masses and mass ratio |
| `residuals.partition_sources` | Identifiers of all, detected, resolved and subtracted sources | Four disjoint states |
| `residuals.residual_samples` | True and estimated waveforms and noise on one real sample grid | noise + sum(truth) - sum(estimates) |
| `residuals.effective_contributors` | Nonnegative contributions | (sum w)^2 / sum(w^2) |

The caller aligns time, units and response before calling `residual_samples`. Detection and resolution are explicit inputs; they are not inferred from SNR. `effective_contributors` is not a source count or a rate. Invalid input raises `ValueError`.

## Qualification status and blockers

The evidence level is **numerical fixture**. The noise is white, the estimation errors are those of an isolated linear amplitude fit at known frequency, and confusion bias is not simulated. No EMRI rate, foreground level or detectability follows from these numbers. All content is generated under GPL-3.0-only; no external data are used.

| Open item | Consequence for notebooks |
| --- | --- |
| EMRI-01, astrophysical rates | Rates, masses, spins and in-band durations must be supplied; no published population is included |
| EMRI-02.2, waveform backend with spin | Only spin 0 is qualified; no Kerr or inclined orbit |
| EMRI-03.1, foreground spectra | No Omega_GW, strain PSD or characteristic strain is provided |
| EMRI-04.1, EMRI-04.2, LISA observation | No response, TDI projection or instrument SNR is provided |
| EMRI-05.3, statistics | Non-Gaussianity and stationarity are not measured |
| Native production gate | The functions are Python references; no Rust kernel exists |

Machine-learning work on EMRI data stays blocked until the population and waveform items are qualified.
