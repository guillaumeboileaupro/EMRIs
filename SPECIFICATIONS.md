# EMRIs - Requirements

## Purpose

Detector-independent extreme mass-ratio inspiral waveform and population interfaces with optional LISA adapters.

## Deliverables

EMRI source parameter sets, waveform configurations, weighted population data and observation adapters.

## Functional requirements

### EMRI-01 - Define model and population contracts

Specify masses, orbital parameters, spin conventions and population weights without assuming a single waveform model.

### EMRI-02 - Integrate waveform models

Implement model adapters with documented admissible parameter domains and independent numerical references.

### EMRI-03 - Model populations and aggregate spectra

Define sampling, normalization and spectral aggregation with explicit uncertainties.

### EMRI-04 - Develop LISA observations

Project waveforms through validated response models and construct reproducible signal and noise fixtures.

### EMRI-05 - Study resolvable and unresolved contributions

Specify detection, confusion and residual analysis experiments; distinguish numerical qualification from scientific conclusions.

### EMRI-06 - Qualify performance and user workflows

Benchmark memory and runtime on representative populations; release synthetic examples and CLI.

## Quality requirements

- Inputs, units, conventions and supported parameter domains are documented.
- Invalid inputs fail explicitly rather than producing ambiguous results.
- Public interfaces, configuration schemas and release compatibility are tested.
- Numerical claims require reproducible reference calculations and documented tolerances.
- Performance evidence includes elapsed time, memory use, data size and numerical agreement.
- Linux releases include installation and direct-use examples.

## Operational acceptance

The [implementation sequence](DEV_PLAN.md#implementation-sequence-and-acceptance) defines concrete, independently testable checkpoints for the functional requirements. The [backlog](TODO.md#implementation-checkpoints) tracks the corresponding implementation status.
