# EMRIs - Backlog

- [ ] **EMRI-01 - Define model and population contracts**: Specify masses, orbital parameters, spin conventions and population weights without assuming a single waveform model.
- [ ] **EMRI-02 - Integrate waveform models**: Implement model adapters with documented admissible parameter domains and independent numerical references.
- [ ] **EMRI-03 - Model populations and aggregate spectra**: Define sampling, normalization and spectral aggregation with explicit uncertainties.
- [ ] **EMRI-04 - Develop LISA observations**: Project waveforms through validated response models and construct reproducible signal and noise fixtures.
- [ ] **EMRI-05 - Study resolvable and unresolved contributions**: Specify detection, confusion and residual analysis experiments; distinguish numerical qualification from scientific conclusions.
- [ ] **EMRI-06 - Qualify performance and user workflows**: Benchmark memory and runtime on representative populations; release synthetic examples and CLI.

## Implementation checkpoints

Complete these checkpoints within their parent tasks; keep the parent open until its acceptance checks are satisfied.

- [x] **EMRI-01.1 - Define populations and realizations**: Separate event rate, in-band population, compact-object and massive-black-hole parameters, weighted catalogues and discrete realizations. Test normalization and catalogue schema.
- [x] **EMRI-02.1 - Compare waveform approximations**: Declare spin, eccentricity, harmonic, duration and termination domains of each adapter; compare independently computed waveforms and convergence.
- [ ] **EMRI-03.1 - Develop foreground spectra and time realizations**: Compute Omega_GW, strain PSD and characteristic strain with explicit convention, seeds and source/observer frame. Test aggregation and frequency/harmonic convergence.
- [ ] **EMRI-04.1 - Develop optional LISA observation interface**: Verify single-source response, sampling and SNR with specified instrument/noise models. Compare independent calculation and document approximation limits.
- [ ] **EMRI-05.1 - Separate detection, resolution and subtraction states**: Represent candidate, resolved and subtracted subsets explicitly; validate set inclusion and counts. Use degenerate overlapping-source fixtures rather than assuming high SNR implies resolution.
- [ ] **EMRI-05.2 - Develop waveform residual accounting**: Compute ideal and perturbed subtraction with truth/estimate separated; check time-domain closure and PSD/CSD cross terms. No assumption that residuals dominate.
- [ ] **EMRI-05.3 - Characterize statistical properties**: Measure occupation/effective contribution, non-Gaussianity and stationarity on controlled finite-population and Gaussian fixtures; document sampling uncertainty.
- [ ] **EMRI-06.1 - Build independent scientific reference comparisons**: Recompute selected public reference spectra, counts and figures from model inputs; report convergence and discrepancies, distinguish encoded references from calculations.

## Current implementation evidence

- EMRI-05.1, EMRI-05.2, EMRI-05.3: SourcePartition separates detection, resolution and subtraction states. Coherent real-sample residuals and effective contribution counts complement MassPair. See [validation](docs/VALIDATION.md). Checkpoints remain open for the outstanding acceptance criteria.

- EMRI-02.1: one adapter, for equatorial orbits without spin. Its frequencies, fluxes, waveforms, circular phase evolution and convergence are compared with a separate perturbative calculation. Spin and inclination belong to EMRI-02.2; the phase evolution of an eccentric inspiral is checked only through its fluxes.

## Observation and spectral qualification checkpoints

- [ ] Validate a single EMRI waveform against an identified independent model within its spin/eccentricity and termination domain; track source/observer time and mass frames.
- [ ] Construct a small independently seeded population with explicit rates versus in-band counts, selected and unresolved partitions, and separate, validated LISA response. Check residual closure before interpreting detectability or aggregate background.

## Next integrated scientific milestones (2026-12-29)

- [ ] **EMRI-02.2**: Choose and version an independent EMRI waveform backend with explicit Kerr spin, eccentricity, inclination, harmonic truncation and termination domain. Check circular/equatorial limits, phase convergence and source/observer time consistency before projecting; a monochromatic pilot is not an EMRI validation.
- [ ] **EMRI-04.2 / EMRI-05.4**: Use the forthcoming broadband LISA-TDI adapter for paired isolated/overlapping EMRI injections and independent secondary noise. Record truth/estimate waveforms and residual auto/CSD including cross terms. Compare detectability, joint resolution, subtraction and resulting SGWB separately; evaluate finite-population nonstationarity over orbital segments.

## Native-first architecture correction

- [ ] **Native production gate**: Implement validated population weighting and residual covariance kernels in Rust; connect C++/GPU waveform libraries through explicit interfaces, preserving separate physical model and subtraction uncertainty. Record owned native API, shared data schema, independent scientific parity, Linux build, parallel CPU and bounded-memory measurements. Qualify CUDA/ROCm and distributed execution by workload; do not close this gate on documentation or Python-only tests.
- [ ] **Constants and configuration gate**: Audit all physical literals and consume versioned GW-Constants where applicable; retain explicit configuration, reference fixtures and historical parameter sets; test unit and binary64 parity.
