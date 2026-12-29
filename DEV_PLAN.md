# EMRIs - Development plan

## 1. EMRI-01 - Define model and population contracts

Specify masses, orbital parameters, spin conventions and population weights without assuming a single waveform model.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 2. EMRI-02 - Integrate waveform models

Implement model adapters with documented admissible parameter domains and independent numerical references.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 3. EMRI-03 - Model populations and aggregate spectra

Define sampling, normalization and spectral aggregation with explicit uncertainties.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 4. EMRI-04 - Develop LISA observations

Project waveforms through validated response models and construct reproducible signal and noise fixtures.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 5. EMRI-05 - Study resolvable and unresolved contributions

Specify detection, confusion and residual analysis experiments; distinguish numerical qualification from scientific conclusions.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## 6. EMRI-06 - Qualify performance and user workflows

Benchmark memory and runtime on representative populations; release synthetic examples and CLI.

**Deliverable:** implementation, documented interface, reproducible tests and validation evidence for this capability.

**Completion:** unit and integration checks pass; any applicable numerical accuracy and resource measurements are recorded.

## Release sequence

1. Qualify the initial interface and independent synthetic fixtures.
2. Implement the domain-specific functionality and compare against documented references.
3. Integrate compatible dependency releases with contract tests.
4. Qualify Linux distribution artifacts and document limitations.

## Implementation sequence and acceptance

Own detector-independent EMRI populations, waveform adapters and foreground/residual construction. Optional LISA observations use LISA-TDI and LISA-Noise; inference and detector-specific estimators remain outside the physical library.

Start with contracts and independently runnable synthetic fixtures. Implement model families in isolation; integrate only compatible interfaces. Run scientific reference comparisons separately from software checks.

| Checkpoint | Parent | Work | Acceptance evidence |
| --- | --- | --- | --- |
| EMRI-01.1 | EMRI-01 | Define populations and realizations | Separate event rate, in-band population, compact-object and massive-black-hole parameters, weighted catalogues and discrete realizations. Test normalization and catalogue schema. |
| EMRI-02.1 | EMRI-02 | Compare waveform approximations | Declare spin, eccentricity, harmonic, duration and termination domains of each adapter; compare independently computed waveforms and convergence. |
| EMRI-03.1 | EMRI-03 | Develop foreground spectra and time realizations | Compute Omega_GW, strain PSD and characteristic strain with explicit convention, seeds and source/observer frame. Test aggregation and frequency/harmonic convergence. |
| EMRI-04.1 | EMRI-04 | Develop optional LISA observation interface | Verify single-source response, sampling and SNR with specified instrument/noise models. Compare independent calculation and document approximation limits. |
| EMRI-05.1 | EMRI-05 | Separate detection, resolution and subtraction states | Represent candidate, resolved and subtracted subsets explicitly; validate set inclusion and counts. Use degenerate overlapping-source fixtures rather than assuming high SNR implies resolution. |
| EMRI-05.2 | EMRI-05 | Develop waveform residual accounting | Compute ideal and perturbed subtraction with truth/estimate separated; check time-domain closure and PSD/CSD cross terms. No assumption that residuals dominate. |
| EMRI-05.3 | EMRI-05 | Characterize statistical properties | Measure occupation/effective contribution, non-Gaussianity and stationarity on controlled finite-population and Gaussian fixtures; document sampling uncertainty. |
| EMRI-06.1 | EMRI-06 | Build independent scientific reference comparisons | Recompute selected public reference spectra, counts and figures from model inputs; report convergence and discrepancies, distinguish encoded references from calculations. |

Record the exact test command, input/model versions, expected quantities and tolerance rationale in the validation documentation. Mark a checkpoint complete only when its required evidence exists.

## Native production gate

Rust-first production on Linux; independent C++20 scientific and CUDA/ROCm backends where justified. Python is a reference, notebook/CLI interface or framework-specific adapter, not the sole production engine. PyO3 binds Rust and pybind11 binds C++; common versioned data contracts, parallel CPU and distributed Slurm/HTCondor task design are required from the start. No unconditional CUDA dependency or silent backend fallback.

Implement validated population weighting and residual covariance kernels in Rust; connect C++/GPU waveform libraries through explicit interfaces, preserving separate physical model and subtraction uncertainty.

1. Inventory validated reference kernels and boundary contracts.
2. Implement independent Rust production libraries and C++ scientific/GPU kernels by demonstrated need; expose safe PyO3/pybind11 adapters.
3. Compare against Python/reference physics using versioned constants, data, seeds and tolerances.
4. Measure parallel scaling, memory, deterministic CPU behavior and supported GPU/HPC execution through GW-Compute; preserve Linux-only qualification.

Python-only implementation is not production completion.
