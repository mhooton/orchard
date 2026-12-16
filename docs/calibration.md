# Calibration (T1–T6)

The first six stages turn a night of raw images into calibrated science frames. T1 sorts the frames, T2 to T5 build
the master calibrations, and T6 applies them.

## Stage T1: Image Classification

**Module:** `src/main/createlists.py`

Sorts raw nightly observations into science targets and calibration frames based on FITS header keywords (`IMAGETYP`, `EXPTIME`). Creates organised file lists that drive subsequent processing.

**Output:**
```
{run}_image_{target}.list    # Science frames per target
{run}_bias.list              # Bias frames
{run}_dark.list              # Dark frames
{run}_flat_{filter}.list     # Flat fields per filter
{run}_calib_selection.json   # Which night each calibration came from, and why
```

**Handles:** Multiple image extensions (.fits, .fts, .fz, .bz2), target name sanitisation, filter-specific organisation.

**Calibration frames** come from the calibration register (`src/calibration/calregister.py`, one SQLite
file under the data root): for each type the nearest compatible night on either side, never another
camera, configuration or readout mode, never several nights combined (`src/calibration/calselect.py`).
T1 registers its own night first and stops with an error when nothing can calibrate the night. See
[the calibration register](calibration-register.md).

## Stage T2: Master Bias Creation

**Module:** `src/calibration/pipebias.py`

Creates master bias frames through sigma-clipped median combination of bias exposures. Computes readout noise from consecutive bias frames and measures overscan levels.

**Process:**
1. Load all bias frames
2. Apply overscan correction to each frame
3. Sigma-clipped median combination (removes cosmic rays)
4. Measure the night's read noise and gain per readout mode from its own bias and flat pairs
   (`readout.py`, see [Gain, Read Noise and Saturation per Night](instruments.md#gain-read-noise-and-saturation-per-night))
5. Write master bias and metrics

**Output:**
- `{run}_MasterBias.fits`
- `readout.json` (the night's read noise and gain per readout mode, and how they were found)
- `readoutnoise.dat` (in electrons, for the mode of the night's bias frames)
- `overscan.dat` (median level in ADU)

**Quality Metrics:** Typical readout noise: 5-15 e⁻ for ANDOR, 15-25 e⁻ for SPIRIT

## Stage T3: Master Dark Creation

**Module:** `src/calibration/pipedark.py`

Creates master dark frames to correct for thermal current. Supports two modes depending on instrument configuration:

**Combined Mode (ANDOR):**
- Combines all dark exposures into single master
- Scales to ADU/s for flexible exposure time matching
- Assumes linear dark current

**Exposure-Matched Mode (SPIRIT):**
- Creates separate master darks for each exposure time
- Better handles non-linear dark behaviour in NIR detectors
- Automatically selects appropriate dark during reduction

**Process:**
1. Load all dark frames
2. Apply overscan and bias correction
3. Normalise by exposure time (or group by exposure)
4. Sigma-clipped median combination
5. Calculate dark current: `DC = gain × median(dark)`, with the night's gain

**Output:**
- `{run}_MasterDark.fits` (combined mode)
- `{run}_MasterDark_{exptime}s.fits` (matched mode)
- `darkcurrent.dat` (in e⁻/s)

**Quality Metrics:** Typical dark current: 0.1-0.5 e⁻/s for ANDOR; for SPIRIT about 85 e⁻/s at −60 °C, 110 at
−55 °C and 110-135 at −50 °C (measured 2026-11 over 2022-2026). The `darkcurrent.dat` value comes from T5, below.

## Stage T4: Master Flat Creation

**Module:** `src/calibration/pipeflat.py`

Creates normalised master flat fields from dome or twilight flats. Processes flats separately per filter, applying bias and dark corrections before combining.

**Process:**
1. Apply overscan, bias, and dark corrections to each flat
2. De-smear flats taken without the shutter (see [Shutterless frames](#shutterless-frames-readout-smear)); the master records how many in `NSMEARED`
3. Normalise each flat by its median flux
4. Sigma-clipped median combination (rejects cosmic rays)
5. Normalise master to unity mean
6. With `--save-flat-products` only: write each calibrated flat and the per-pixel standard deviation and variance across the flats

**Output:**
- `{run}_MasterFlat_{filter}.fits` (one per filter)
- With `--save-flat-products`: `flats/proc*` (each calibrated flat), `std.fts` and `variance.fts`. They are off by default because nothing reads them; together they took 3.8 TB of PipelineOutput by October 2026

**Purpose:** Corrects for pixel sensitivity variations, vignetting, and dust shadows.

## Stage T5: Bad Pixel Map Creation

**Module:** `src/calibration/pipebadpixel.py`

Identifies and maps bad pixels for interpolation during reduction. Currently only used for SPIRIT NIR camera where hot pixels significantly impact source detection.

**Detection Methods:**

1. **Hot Pixels:** Dark > median + 5σ
2. **Cold Pixels:** Dark < median - 5σ  
3. **Flatbad Pixels:** Flat < 0.1 (low sensitivity)

**Process:**
1. Load shortest-exposure master dark
2. Detect hot/cold pixels via sigma thresholding
3. Detect flatbad pixels from normalised master flat
4. Combine all maps (logical OR)
5. Calculate the dark current (e⁻/s, the night's gain × a rate in ADU/s):
   - **two or more exposure-matched masters (SPIRIT):** the slope of median × t against t over the masters,
     bad pixels left out (`exposure_fit_rate`). Each master is stored per second, (dark − bias) / t, and a SPIRIT
     dark sits at an offset from the master bias (no overscan removes it; median 21 ADU, 14–31 for most nights,
     −12 to +180 over all 595 SPIRIT nights in v2), so a master's median is r + offset / t and the shortest one
     overstates r. Until v5.3.0 T5 took the shortest master: a median 14% high over those 595 nights, at least
     1.5× on 22% of them and up to 2.7× (Callisto 20251212: 186 e⁻/s from the 2 s master against a fitted 114). The slope is a Theil–Sen estimate, so one bad master does not move it; a slope that is not
     positive gives the longest master's median.
   - **one master (every Andor night, one combined master):** its median, cleaned of bad pixels when the map is made.

   The value goes into `DARKCUR` in the frames, the `DARK` column of the light-curve products, the T11 report and
   the portal. The light-curve noise model does not use it.

**Output:**
- `{run}_BadPixelMap.fits` (boolean mask)
- `hot_pixel_map.fits`, `cold_pixel_map.fits`, `flatbad_pixel_map.fits`
- Updated `darkcurrent.dat` (in e⁻/s)

**Statistics:** Typical bad pixel fractions: <0.1% for ANDOR, 1-3% for SPIRIT

## Stage T6: Science Image Reduction

**Module:** `src/calibration/pipered.py`

Applies all calibration corrections to science frames, producing reduced images ready for astrometry and photometry.

**Corrections Applied:**
1. Overscan subtraction (sigma-clipped median)
2. Bias subtraction
3. Dark subtraction (exposure-time scaled or matched)
4. Readout-smear removal for frames taken without the shutter (SSO ANDORs only)
5. Flat field division (filter-specific)
6. Bad pixel interpolation (SPIRIT only)
7. CRPIX adjustment for trimming

**Process:**
```text
signal = raw - overscan - bias - dark × exptime
signal = desmear(signal) if shutterless else signal   # before the flat
reduced = signal / flat
reduced = interpolate_bad_pixels(reduced, bad_pixel_map)
```

**Output:**
- `proc{image}.fits` for each science frame
- `{filter}_processed.dat` lists of successfully reduced images
- FITS headers updated with calibration history, and with the frame's own readout values:
  `GAIN` (e⁻/ADU), `RDNOISE` and `RON` (e⁻), `SATURATE` (ADU in the calibrated frame, i.e. raw
  saturation minus the overscan and bias level), `READMODE`, `GAINSRC` (`night`, `table`,
  `estimate` or `config`) and `OSNOISE` (overscan noise of the raw frame, ADU).
  CASU reads `GAIN` for every flux error; condense copies the values into `output.fits`
  and T10 uses them for the noise model, the I+z magnitudes and the saturation flags.

**Parallel Processing:** Supports multiprocessing for faster execution on multi-core systems.

### Shutterless frames (readout smear)

**Module:** `src/calibration/smear.py`

Without a mechanical shutter the CCD keeps integrating while it is read out, so every source leaves a one-sided trail along the readout axis: each pixel downstream of a source receives `t_read / (N × t_exp)` of that source's flux in the same row. On the SSO ANDORs the trail runs along +x (NAXIS1), `t_read` = 4.33 s and N = 2048, so the trail is 1.1×10⁻⁴ of the source per pixel at 20 s and the sky picks up a ramp reaching ~22% of the sky level at the far edge. `desmear()` inverts this exactly, row by row, after bias/dark subtraction and **before** the flat (the trail charge was collected by the upstream pixels, with their sensitivity).

Whether a frame was shutterless is decided per frame, after the night as a whole has been measured (see [Shutter detection](shutter-detection.md)):
1. a row in `src/calibration/shutter_overrides.csv` for that `TELESCOP` whose UTC window holds `DATE-OBS`, else
2. the `CAMSHUTT` header (written by Astra on all ANDORs since 2026-07-17, but set by hand, so it can be wrong; a value that is not a recognisable true/false is reported and taken as shutter used), else
3. shutter used.

The readout time of a shutterless frame comes from, in order: the override window, if the row sets `readout_time`; Astra's `READOUTM` card, written on every Andor frame since 2026-10-18 (Astra 1.3), an index into 5 MHz / 3 MHz / 1 MHz / 0.05 MHz looked up in `"readout_rate_time"` under `"smear"` in `instrument_config.json` (1 MHz 4.33 s, 3 MHz 1.5 s); else the readout mode T6 infers from the overscan, `READMODE`, looked up in `"readout_time"` (`NORMAL` 4.33 s, `FAST` 1.5 s, the 3 MHz readout of Ganymede 2026-02-27 to 03-01). A frame whose `READOUTM` names 5 or 0.05 MHz (never measured; the pixel-clock arithmetic predicts ~0.94 s and ~86 s), or a shutterless frame in any other `READMODE` (`PED7500`, `GAIN3.8`, `UNKNOWN`, …), is **not** de-smeared, because a wrong `t_read` would add a ramp of its own: it gets `SMEARCOR = F` and the reason in `SMEARERR`, and T4/T6 print a warning. Add a measured readout time to the config (or to the override window) before reprocessing such a night. T4 does the same for flats, and a master flat counts the shutterless inputs it could not de-smear in `NSMRLEFT`.

Every T6 product of an instrument with smear parameters records the decision: `SMEARCOR` (T/F), and when corrected `SMEARTRD` (t_read used; the comment says whether from the override or `READMODE`), `SMEARTAU`, `SMEARSRC` (override/CAMSHUTT), `SMSATLEV` and `SMSATROW` (rows containing a clipped pixel). A pixel counts as clipped at the frame's own saturation level, `SATURATE` plus the pedestal T6 subtracted (overscan + master-bias median), which is far below 62,000 ADU in Ganymede's fast and 7,500-pedestal modes; frames without `SATURATE` use the config's `saturation_threshold`. Shuttered frames gain only `SMEARCOR = F`; their pixels are unchanged.

**Known limit, flagged rather than corrected:** a saturated pixel's lost charge is not recorded, so its trail is under-corrected in every pixel downstream of it in that row. T6 records those rows in the frame header rather than storing a mask: `SMTRAXIS`/`SMTRDIR` give the geometry and `SMTR0001`, `SMTR0002`, … hold runs of consecutive rows as `'L:P,P,…'` (first row of the run, then the x of the first clipped pixel in each row, 1-based). That is a few cards per saturated star. T9 (`condense_photometry.py`) turns these into `SMEAR_AP` in `output.fits`, one int16 per star and frame: the smallest of the 13 apertures that overlaps a trail pixel. It is 0 if none does and −1 if not assessed, so a star is affected at aperture *j* when `0 < SMEAR_AP <= j`. T10 never uses a star that is affected in any frame as a comparison star (`SMEARED` in the weights table). It marks the target's affected frames in `SMEAR_FLAG` (the `FLAGS` table and the last column of the `_MCMC` file) and keeps them in the light curve. When choosing the best aperture, it never picks one where the target is on a trail if another aperture is clear; `*_bestap.txt` gains a third field, 1 when the chosen aperture is on a trail. How big the residual is, measured on Ganymede 20250408: behind a G = 8.8 star it is ~300 ADU per pixel across its 12–14 clipped rows, 17× the sky noise. Nothing shows upstream, or in the same rows on the shuttered night before. That puts 2–10% into TOI-1227's apertures 7–8.

**Checking a night:** `src/calibration/smear_check.py` measures the trail behind bright isolated stars (or the ramp across a flat) and says whether frames were shutterless and what `t_read` they imply. Use it before adding an override window — a wrong window de-smears shuttered frames, and on a 7 s flat that puts a ~60% ramp into the master flat:

```bash
python calibration/smear_check.py @frames.txt --desmear
```

An asymmetric PSF fakes a small trail (+0.3 s on Ganymede at 20 s, −1.5 s on Io at 39 s with the default windows), which is negligible for telling shutterless from shuttered but matters when measuring `t_read` itself.
