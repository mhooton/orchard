# The pipeline at a glance

A SPECULOOS telescope spends a night taking hundreds to thousands of images of one or a few stars. Orchard turns those
images into light curves in twelve stages, T1 to T12.

![The four groups of stages. Calibrate, T1 to T6. Locate, T7 and T8. Measure, T9 and T10. Publish, T11 and T12.](_static/stages.svg)

| Stage | What it does | Main product |
|---|---|---|
| [T1](calibration.md#stage-t1-image-classification) | Sorts the night's frames and chooses its calibration frames | Lists of frames |
| [T2](calibration.md#stage-t2-master-bias-creation) | Master bias, read noise and gain | `1_MasterBias.fits` |
| [T3](calibration.md#stage-t3-master-dark-creation) | Master dark | `1_MasterDark*.fits` |
| [T4](calibration.md#stage-t4-master-flat-creation) | Master flat for each filter | `1_MasterFlat_{filter}.fits` |
| [T5](calibration.md#stage-t5-bad-pixel-map-creation) | Bad-pixel map (SPIRIT) and dark current | `1_BadPixelMap.fits` |
| [T6](calibration.md#stage-t6-science-image-reduction) | Calibrates every science frame | `proc*.fits.fz` |
| [T7](astrometry.md#stage-t7-astrometric-calibration) | Works out where each frame points | WCS in each frame's header |
| [T8](astrometry.md#stage-t8-stack-image-and-catalogue-creation) | Stacks frames, detects stars, matches them to Gaia, finds the target | Stack and star catalogue |
| [T9](photometry.md#stage-t9-aperture-photometry) | Measures every star in every frame | `*_output.fits` |
| [T10](photometry.md#stage-t10-differential-photometry) | Compares the target with the other stars, corrects for water vapour | `*_diff.fits`, `*_MCMC` |
| [T11](reports.md#stage-t11-pdf-report-generation) | Reports on the night | `{telescope}_{night}.pdf` |
| [T12](reports.md#stage-t12-and-promotion-publishing-a-night) | Publishes the night; replaced in production by a promotion step that checks it first | The `v2` folder |

Each stage can be run or skipped by itself, so a night can be picked up after a failure or reprocessed from the stage
that changed. The pipeline is designed for real nights, with clouds, tracking errors, focus problems and the occasional
corrupted frame: a frame or target that fails is reported and left out, and the rest of the night carries on.

## What it is built from

- **Python 3.9** in a Docker container, with `ZLP_pipeline.sh` running the stages.
- [**CASU tools**](http://casu.ast.cam.ac.uk/surveys-projects/software-release): source detection, stacking, astrometric
  refits and aperture photometry.
- [**Astropy**](https://www.astropy.org), [**photutils**](https://photutils.readthedocs.io) and `fitsio`.
- [**twirl**](https://github.com/lgrcia/twirl): the fallback plate solver.
- **A local database of Gaia DR3 and 2MASS stars**, about 41 GB, so that no stage waits for an online catalogue. [How it
  is built](targets.md#local-gaia-database).
