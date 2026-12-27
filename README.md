# EMRIs

Detector-independent extreme mass-ratio inspiral waveform and population interfaces with optional LISA adapters.

## Scope

EMRI source parameter sets, waveform configurations, weighted population data and observation adapters.

## Development status

`MassPair` validates basic mass ordering and computes a dimensionless mass ratio; this does not establish waveform model validity.

SourcePartition separates detection, resolution and subtraction states. Coherent real-sample residuals and effective contribution counts complement MassPair.

## Technology

Python; optional native kernels. Linux is the target platform. Software releases are distributed through GitHub Releases and applicable Python and Conda package channels.

## Dependencies

| Repository | Integration role |
| --- | --- |
| [GW-Core](https://github.com/guillaumeboileaupro/GW-Core) | Planned required integration dependency |
| [GW-Sources](https://github.com/guillaumeboileaupro/GW-Sources) | Planned required integration dependency |
| [LISA-TDI](https://github.com/guillaumeboileaupro/LISA-TDI) | Optional adapter or integration |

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

## Licence

GPL-3.0-only. See [LICENSE](LICENSE).
