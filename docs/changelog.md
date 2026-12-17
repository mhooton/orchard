# Version history

Versions are git tags on `main`. When the first or second number goes up, the values or the format of the data
products can change, even for nights that had already been processed. When only the third goes up, they do not.
[Versioning](versioning.md) has the rules, and [Data products](data-products.md#which-version-made-this-file) shows how to
find the version that made a file.

## Versions that can change products

| Version | Date | What changed |
|---|---|---|
| **5.3.0** | 27 Nov 2026 | SPIRIT's dark current is measured from the slope over its dark exposures, not from the shortest one |
| **5.2.0** | 27 Nov 2026 | SPIRIT's gain is set by date: 5.06 e⁻/ADU for 2022–23 and 4.77 from 2025. Gains, read noise and dark current in electrons change |
| **5.1.0** | 23 Oct 2026 | Calibration frames come from a [register](calibration-register.md) of every calibration in the archive: one compatible night for each type, never another camera |
| **5.0.0** | 21 Oct 2026 | Calibrated frames are stored as 16-bit integers with lossless compression, `proc*.fits.fz` ([Frame compression](frame-compression.md)) |
| **4.3.0** | 20 Oct 2026 | Frames that fail to plate-solve are tried again from the nearest solved frame, which recovers faint frames in sparse fields |
| **4.2.0** | 20 Oct 2026 | The night's own measurement of the [shutter](shutter-detection.md) decides whether readout smear is removed |
| **4.1.0** | 20 Oct 2026 | A new [plate solver](plate-solving.md) that uses the known plate scale and verifies every solution |
| **4.0.0** | 19 Oct 2026 | The first tagged version. Every FITS file records the version that made it |

## Versions that do not

| Version | Date | What changed |
|---|---|---|
| 5.3.1 | 17 Dec 2026 | Documentation only: a searchable site, a shorter README and the MIT licence |
| 5.1.3 | 10 Nov 2026 | Clearer labels in the operations digest |
| 5.1.2 | 6 Nov 2026 | A configuration without calibrations no longer stops T1; unreadable photometry files are left out |
| 5.1.1 | 29 Oct 2026 | Crash fixes |
| 5.0.2, 5.0.1 | 21–23 Oct 2026 | Documentation |
| 4.3.9 | 21 Oct 2026 | A rerun of the report alone now replaces the published report |
| 4.3.8 | 21 Oct 2026 | A crashed plate-solving worker costs one frame, not the night |
| 4.3.7 | 21 Oct 2026 | Reports on older nights show when the mount stopped tracking |
| 4.3.6 | 21 Oct 2026 | [Detector trends](quality.md#detector-trends) across nights |
| 4.3.5, 4.3.4 | 21 Oct 2026 | One thread per process, which ends a deadlock |
| 4.3.3 | 21 Oct 2026 | Reports include targets with a space in their name |
| 4.3.2 | 21 Oct 2026 | Calibrated frames carry valid checksums |
| 4.3.1 | 21 Oct 2026 | Reports say when the telescope, not the pipeline, lost frames |
| 4.1.4 | 20 Oct 2026 | Published nights can be rerun from a late stage |
| 4.1.3 | 20 Oct 2026 | Valid checksums after plate solving |
| 4.1.2 | 20 Oct 2026 | Tests keep their temporary files on the data disk |
| 4.1.1 | 20 Oct 2026 | Plate solutions are kept in [a cache](wcs-cache.md), and raw frames are never written |
| 4.0.2 | 19 Oct 2026 | Approval rules for publishing nights |
| 4.0.1 | 19 Oct 2026 | Water-vapour downloads have a timeout and log why they fail |

## Before version numbers

**v3.0** (February 2025)
- Complete Python 2.7 → 3.9 migration
- Dockerised deployment
- JSON-based instrument configuration
- Local Gaia DR3 database integration
- NIR camera support (SPIRIT)
- Improved error handling and logging
- Modular architecture for easier maintenance

**v2.0** (historical)
- Production pipeline for SPECULOOS
- Python 2.7 codebase
- Hardcoded instrument parameters
- Online catalogue queries

These are not the folders `v2` and `v3` in the data tree, which say only whether a night has been published.
