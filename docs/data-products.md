# Data products

This page is for people using SPECULOOS light curves: which file to open, what is in it, and how to tell which version of
the pipeline made it.

## Which file do I want?

| To… | Open |
|---|---|
| fit a transit or look at one light curve | [`lightcurves/{GAIA_ID}_{filter}_{date}_{aperture}_MCMC`](#the-light-curve-as-text-_mcmc) |
| use the comparison stars, the weights or the flags | [`{GAIA_ID}_{filter}_{date}_{aperture}_diff.fits`](#the-differential-photometry-file-_difffits) |
| do your own differential photometry | [`{GAIA_ID}_{filter}_{date}_output.fits`](#the-photometry-file-_outputfits) |
| judge the night | `reports/{TELESCOPE}_{date}.pdf` |

All of them are in the night's folder for the target, `PipelineOutput/v2/{TELESCOPE}/output/{date}/{TARGET}/`, apart from
the report. `{GAIA_ID}` is the ID the target is listed under, normally its Gaia DR2 ID; a `_diff.fits` file records both the DR2 and
the DR3 ID in its header (`DR2ID`, `DR3ID`).

`{aperture}` runs from 3 to 8 ([sizes in arcseconds](photometry.md#aperture-sizes)). The portal shows aperture 5, and
`lightcurves/*_bestap.txt` gives the one T10 rated best.

## The light curve as text: `_MCMC`

A space-separated table with a header line and one row per frame:

| Column | Meaning |
|---|---|
| `TMID-2450000` | Mid-exposure Julian date (UTC), minus 2,450,000 |
| `BJDMID-2450000` | Barycentric Julian date from the frame's own header, minus 2,450,000 |
| `BJDTDBMID-2450000` | Barycentric Julian date (TDB) computed by the pipeline, minus 2,450,000. **Use this one for timing** |
| `DIFF_FLUX` | The target's differential flux, normalised |
| `ERROR` | Its uncertainty |
| `DIFF_FLUX_PWV` | The same flux corrected for water vapour; NaN where the correction was not made |
| `RA_MOVE`, `DEC_MOVE` | Movement of the field since the previous frame (arcseconds) |
| `FWHM` | Width of the stars (pixels) |
| `PSF_a_5`, `PSF_b_5` | Major and minor axes of the star shape at the centre of the frame |
| `SKYLEVEL` | Sky background (ADU) |
| `AIRMASS`, `EXPOSURE` | Airmass, and exposure time in seconds |
| `SMEAR_FLAG` | 1 where the target's aperture reaches [a saturated star's smear trail](calibration.md#shutterless-frames-readout-smear) |

Files made before `SMEAR_FLAG` was added end at `EXPOSURE`. Bad-weather frames are kept, and are flagged only in the
`_diff.fits` file.

```python
from astropy.io import ascii
lc = ascii.read("2635476908753563008_I+z_20260128_5_MCMC")
time, flux, error = lc["BJDTDBMID-2450000"], lc["DIFF_FLUX"], lc["ERROR"]
```

## The differential photometry file: `_diff.fits`

One file per aperture. `{ap}` is the aperture number, and the first star is the target (`TARGET` is 1 in `CATALOGUE`).

| Extension | Contents |
|---|---|
| `IMAGELIST` | One row per frame: times, airmass, FWHM, sky level, telescope and camera values |
| `CATALOGUE` | One row per star: position, proper motion, Gaia IDs, colours, temperature, magnitudes |
| `WEIGHTS_{ap}` | One row per star: its weight as a comparison star (`W_TOTAL`) and why it was left out (`SATURATED`, `LOWFLUX`, `SMEARED`) |
| `LIGHTCURVE_{ap}` | Differential light curves, one row per star and one column per frame |
| `ERROR_{ap}` | Their uncertainties |
| `PWV_LIGHTCURVE_{ap}` | The same, corrected for water vapour |
| `PWV` | The water-vapour measurements, when there are any |
| `ALC_{ap}` | The artificial comparison star, one value per frame |
| `FLAGS` | One row per frame: `BW_FLAG` (bad weather; `FLAG` is a copy) and `SMEAR_FLAG` |

## The photometry file: `_output.fits`

Every star in every frame, before any comparison: an `IMAGELIST`, a `CATALOGUE`, and one image per quantity (one row per
star, one column per frame), among them `JD`, `BJD`, `CCDX`, `CCDY`, `SKYBKG`, `PEAK` and the flux in each of the 13
apertures (`FLUX_*`).

## Which version made this file?

`ORCHVER` in the primary header is the orchard version that made the file, and `ORCHMOD` the version that last edited it:

```python
from astropy.io import fits
fits.getheader("..._5_diff.fits")["ORCHVER"]     # e.g. 5.3.0
```

A file without `ORCHVER` was made before versions were recorded, in October 2026. When the first or middle number of the version goes
up, products can change, so look at the [version history](changelog.md) before comparing nights made by different versions.
[Versioning](versioning.md) has the details. The text files carry no version; look at the `_diff.fits` file beside them.

The folder names `v2` and `v3` are not versions of the code. `v3` is where a night is processed and `v2` is what has been
[published](reports.md#stage-t12-and-promotion-publishing-a-night).

## Where everything is

Everything lives under one data root, `/data/SPECULOOSPipeline` in the container:

```
/data/SPECULOOSPipeline/
├── Observations/
│   └── {TELESCOPE}/              # e.g., Io, Europa, Artemis
│       └── images/
│           └── {YYYYMMDD}/       # Observation date
│               ├── IMAGE*.fits   # Raw science frames
│               ├── IMAGE*.fts    # Alternative extension
│               └── *.log         # Acquisition logs
│
└── PipelineOutput/
    └── {VERSION}/                # e.g., v2, v3
        └── {TELESCOPE}/
            ├── output/
            │   ├── {YYYYMMDD}/
            │   │   ├── reduction/              # Master calibration frames
            │   │   │   ├── {run}_MasterBias.fits
            │   │   │   ├── {run}_MasterDark*.fits
            │   │   │   ├── {run}_MasterFlat_*.fits
            │   │   │   ├── {run}_BadPixelMap.fits
            │   │   │   ├── readoutnoise.dat
            │   │   │   ├── darkcurrent.dat
            │   │   │   └── *.list              # Image classification lists
            │   │   │
            │   │   └── {TARGET}/               # Per-target processing
            │   │       ├── *_output.fits       # Photometry of every star, all frames
            │   │       ├── *_diff.fits         # Light curves, one file per aperture
            │   │       ├── lightcurves/        # Light curves as text, and plots
            │   │       └── {run}/              # The run name, 1 in production
            │   │           ├── proc*.fits.fz   # Calibrated science frames
            │   │           ├── *_processed.dat # Frame lists by filter
            │   │           └── *.phot          # Photometry of each frame
            │   │
            │   └── StackImages/                # Reference catalogues
            │       ├── {GAIA_ID}_outstack_*.fits
            │       └── {GAIA_ID}_stack_catalogue_*.fits
            │
            ├── reports/                        # Quality control reports
            │   └── QC/
            │
            └── logs/                           # Pipeline execution logs
                └── {YYYYMMDD}_*.log
```

### Key directories

- **`Observations/{TELESCOPE}/images/{DATE}/`**: Raw data from telescopes (read-only during processing)
- **`PipelineOutput/{VERSION}/{TELESCOPE}/output/`**: All pipeline products
- **`StackImages/`**: Deep reference images and source catalogues (reused across nights)
- **`reports/QC/`**: Time-series quality metrics (readout noise, zero point, dark current, etc.)
