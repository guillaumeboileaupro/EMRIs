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
