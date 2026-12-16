# Development

## Where the code is

```
src/
├── main/                      # Pipeline orchestration
│   ├── ZLP_pipeline.sh        # Main pipeline script
│   └── createlists.py         # T1: sorts the frames
│
├── calibration/               # Calibration stages (T2–T6)
│   ├── instrument_config.json # Telescope and camera parameters
│   ├── calregister.py         # Register of every calibration frame
│   ├── calselect.py           # Chooses a night's calibrations from it
│   ├── pipebias.py            # T2: master bias
│   ├── pipedark.py            # T3: master dark
│   ├── pipeflat.py            # T4: master flat
│   ├── pipebadpixel.py        # T5: bad-pixel map
│   ├── pipered.py             # T6: science reduction
│   ├── pipeutils.py           # Shared calibration utilities
│   ├── readout.py             # Read noise, gain and readout mode per night
│   ├── smear.py               # Readout-smear correction for shutterless frames
│   └── shutter_detect.py      # Was the shutter working?
│
├── astrom/                    # Astrometry (T7)
│   ├── astrometry.py          # Runs the solver over a night
│   ├── pointer_wcs.py         # Solves one frame
│   ├── known_scale.py         # The known-scale solver and its verification
│   ├── frame_pool.py          # Worker processes that survive a crash
│   ├── wcs_cache.py           # Each night's solutions, kept for reruns
│   ├── proper_motion.py       # Moves catalogue stars to the night's date (T9)
│   └── twirl_speculoos.py     # The fallback solver
│
├── photometry/                # Stack, catalogue and photometry (T8–T9)
│   ├── catalogue_fov.py       # T8: stack, star catalogue and target
│   ├── gaia_dr2_test.py       # Gaia cross-matching
│   ├── ZLP_app_photom.py      # T9: aperture photometry over a night
│   ├── wcs_photom.py          # Forced photometry of one frame
│   ├── casutools.py           # Wrappers for the CASU tools
│   └── photom_quality_checks.py  # Image quality measurements
│
├── condense/                  # T9: gathers a night's photometry into one file
├── diff_photometry/           # T10: SPlightcurve.py makes the light curves
├── water_vapour/              # T10: water-vapour correction
├── reporting/                 # T11: PDF report, and quality tables
├── monitoring/                # Detector trends across nights
├── download/                  # Fetches raw frames from the ESO archive
├── jobqueue/                  # The production job queue
├── utils/                     # Targets, versions, compression, promotion, reruns
└── tests/                     # Tests, with more in jobqueue/tests
```

## Contributing

Orchard is maintained in Cambridge for SPECULOOS operations. If you work with SPECULOOS data and something looks wrong,
please open an [issue](https://github.com/mhooton/orchard/issues) with the telescope, the night and the target.

To change the code:

1. Create a branch from `main`.
2. Make the change, and add or update a test in `src/tests/`.
3. Run the affected stages on a real night, into a scratch data root, and compare the products with the ones you had.
4. Open a pull request. Say whether light curves change, because that decides the [version number](versioning.md).

Merging to `main` changes nothing in production. Nights are processed by numbered releases, which are deployed
separately.

## Building this site

```bash
pip install -r docs/requirements.txt
python -m sphinx -W -b html docs docs/_build
```

The pages are Markdown files in `docs/`, and can also be read on GitHub. `-W` turns warnings, such as a broken link
between pages, into errors, as Read the Docs does. The server operations notes are kept in the same folder but left out
of the site: `docs/conf.py` lists them, and turns links to them into links to GitHub.
