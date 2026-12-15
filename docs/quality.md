# Quality monitoring

The pipeline generates comprehensive quality metrics tracked over time:

## Per-Night Metrics

**Calibration Quality:**
- Readout noise (e⁻) - should be stable over time
- Dark current (e⁻/s) - temperature dependent
- Overscan level (ADU) - bias offset stability

**Astrometric Quality:**
- Plate solve success rate (%) - should be >90%
- WCS RMS (arcsec) - typical: 0.1-0.3"
- Number of matched Gaia sources

**Photometric Quality:**
- Seeing (arcsec) - weather dependent
- Zero point (mag) - transparency indicator
- Gaia catalogue match percentage

## Per-Target Metrics

**Light Curve Quality:**
- Point-to-point RMS (%) - unbinned scatter
- Binned RMS (%) - N-minute bins
- Comparison star weights - stability indicator

**Data Completeness:**
- Number of epochs
- Time baseline
- Duty cycle

## Accessing QC Data

`PipelineOutput/v2/{TELESCOPE}/reports/QC` is a per-night table of pass/fail checks written by the report
stage, and `reports/{TELESCOPE}_{NIGHT}.pdf` is each night's report.

## Detector trends

`src/monitoring/monitoring.py` runs from cron on appct every morning at 06:30
(`src/jobqueue/cron/crontab.live`) and rewrites `PipelineOutput/v2/{TELESCOPE}/monitoring/` from every v2 night:

| File | What |
|------|------|
| `monitoring_timeseries.csv` / `.txt` | one row per night: read noise, overscan level, dark current, readout mode, gain and its source, bias level, CCD temperature, PHOT_ZP |
| `readoutnoise_log.pdf`, `readoutnoise_linear.pdf` | read noise (e⁻) from `reduction/readoutnoise.dat` |
| `zeropoint.pdf` | overscan level (ADU) from `overscan.dat` (the name predates PHOT_ZP) |
| `darkcurrent_log.pdf`, `darkcurrent_linear.pdf` | dark current (e⁻/s) from `darkcurrent.dat` |
| `gain.pdf`, `readout_changes.txt` | gain and readout mode of the bias frames from `readout.json`, mode changes, disagreements with `readout.REGIMES` |
| `ccdtemp.pdf`, `photzp.pdf` | median CCD-TEMP and PHOT_ZP (I+z; zYJ on SPIRIT) of the night's `*_5_diff.fits` |
| `missing_data.txt` | nights with a reduction directory but no `.dat` files |

Callisto's files carry `_ANDOR` or `_SPIRIT`, split on the measured SPIRIT spells in `jobqueue/config.py`.
`readout.json` exists only for nights reduced since 2026-10-17, so the gain series fills in as the archive is
rerun. The `_diff.fits` values are cached in `diff_values_cache.json` beside the plots, so a run only opens files
that are new or rewritten. For a trial run, `--out-dir DIR` writes `DIR/{TELESCOPE}/monitoring` instead.
