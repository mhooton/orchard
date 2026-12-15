# Photometry and light curves (T9–T10)

T9 measures the brightness of every star in every frame. T10 turns the target's measurements into a light curve by
comparing it with the other stars in the field.

## Stage T9: Aperture Photometry

**Modules:** `src/photometry/ZLP_app_photom.py`, `src/photometry/wcs_photom.py`, `src/astrom/proper_motion.py`

Performs forced aperture photometry at catalogue positions across all science frames. Applies proper motion corrections and measures image quality metrics.

**Process:**

1. **Proper Motion Correction:**
   - Loads stack catalogue with Gaia cross-match
   - Calculates new RA/Dec for each star from Gaia epoch (J2016.0) to observation date
   - Formula: `new_ra = ra + (pmra/cos(dec)) × Δt`, where Δt in years
   - Creates PM-corrected catalogue for photometry

   **Why Critical:** High proper motion stars (>50 mas/yr) shift by >0.5 pixels over 3 years. Without correction, apertures miss star centres causing flux loss and systematic errors.

2. **Forced Photometry:**
   - Uses `casutools.imcore_list` for aperture photometry at fixed positions
   - Places apertures at PM-corrected catalogue coordinates
   - Extracts flux in 13 circular apertures, whose radii are multiples of a core radius of 4 pixels
     (see [Aperture sizes](#aperture-sizes))
   - Measures local background and applies aperture corrections
   - Parallel processing supported (default: 20 cores)

3. **Image Quality Assessment:**
   
   **PSF Measurements:**
   - Divides image into 3×3 grid
   - Fits 2D Gaussian PSF to bright stars in each region
   - Extracts FWHM semi-major axis (PSF_a), semi-minor axis (PSF_b), rotation angle (PSF_t)
   - Detects focus gradients and field aberrations

   **Seeing Calculation:**
   - Median FWHM across all detected stars
   - Converted to arcseconds with one plate scale, 0.35"/pixel, for every camera. The real scales are 0.34"/pixel for
     the Andors and 0.31"/pixel for SPIRIT, so SPIRIT's `SEEING` reads about 13% high; `FWHM` in pixels does not
   - Written to FITS header as `SEEING` keyword

   **Cloud Detection:**
   - Bulk image structure metric (S/N of large-scale features)
   - Flags high-variance intervals for quality filtering
   - Stored as `CLOUD_S` header keyword

4. **Frame Tracking Monitoring:**
   - Calculates RA/Dec shift from previous frame
   - Identifies telescope tracking errors or guiding issues
   - Headers: `RA_MOVE`, `DEC_MOVE` (arcseconds), `SKY_MOVE` (total shift)

**Output:**
- `{image}.phot` files for each science frame (FITS tables)
  - Extension 1: Photometry table with aperture fluxes (13 apertures per source)
  - Headers: SEEING, FWHM, CLOUD_S, PSF parameters, frame shifts
- `{filelist}_phot` - List of successfully processed frames
- `{GAIA_ID}_stack_catalogue_pm.fits` - PM-corrected reference catalogue
- `{GAIA_ID}_{filter}_{date}_output.fits` (condensed by `condense_photometry.py`): per-star, per-frame fluxes in 13 apertures, positions, peaks, and `SMEAR_AP` (stars on a saturated smear trail; see [Shutterless frames](calibration.md#shutterless-frames-readout-smear))

**Parameters:**
- `--apsize`: Core radius in pixels (default: 4)
- `--nproc`: Parallel processes (default: 1 for debugging, 8-20 for production)
- `--norunwcs`: Skip WCS refinement (use existing solutions)

**Quality Validation:**
- Removes frames with failed WCS
- Logs frames with unusual PSF or tracking anomalies
- All metrics available for downstream filtering

## Stage T10: Differential Photometry

**Module:** `src/diff_photometry/SPlightcurve.py`

Generates final calibrated light curves through differential photometry. Selects optimal comparison stars, performs iterative weighting, and applies atmospheric corrections.

**Process:**

1. **Target Identification:**
   - Matches the target's Gaia DR2 or DR3 source ID (from the output filename) to the catalogue
   - Retrieves effective temperature from Filippazzo catalogue or FITS header
   - Locates target in photometry catalogues

2. **Comparison Star Selection** (`stable_weights`, the default; `--alc legacy` restores the pre-2026-10 chain):
   - Candidates: every star that is not saturated, not low-flux, not on a saturated star's smear trail in any frame
     (shutterless frames; see [Shutterless frames](calibration.md#shutterless-frames-readout-smear)) and no more than 3 mag fainter
     than the target
   - `preclean` drops stars that disagree with the rest of the field in more than 20% of frames
   - A smooth distance kernel, `1 / (1 + (sep / STABLE_KERNEL_ARCMIN)²)`, favours stars near the target
   - There is no magnitude-threshold search, no top-N cut and no reset, so a small change in the photometry gives a
     small change in the weights. The legacy chain could swap its whole ensemble on a 0.3% flux change.

3. **Iterative Differential Photometry:**
   - Creates weighted artificial comparison: `C(t) = Σ wᵢ × Fᵢ(t)`
   - Computes differential flux: `flux_diff = F_target / C(t)`
   - Weights are inverse variances, `wᵢ ∝ kernelᵢ / σᵢ²`. Each star's σᵢ is measured against the ALC of all the
     *other* stars (leave-one-out), so no star can lower its own σ by dominating the ALC.
   - The weights are iterated to convergence, usually in a few iterations
   - `WEIGHTS_<ap>`: W1 = 1/σ², W2 = distance kernel, W3 = eligibility (0/1), W_TOTAL = their normalised product

4. **PWV Atmospheric Correction** (optional):
   - Only for telescopes at Paranal, and only when the target's Teff is known and at least 2000 K. Above 3200 K the
     correction is still made, with a warning in the log
   - Loads pre-computed atmospheric model grid
   - Interpolates correction using:
     - Real-time PWV from ESO monitor
     - Observation airmass
     - Target/comparison Teff differential
   - Applies correction: `flux_corr = flux_diff × correction_factor`
   - Most significant in I+z filter where H₂O bands overlap
   - Effects: 0.1-1% depending on PWV conditions

5. **Bad Weather Masking:**
   - Identifies high-variance intervals (clouds, seeing variations)
   - Automatically flags suspect data points
   - Quality flags propagated to output

6. **Time Binning:**
   - Bins light curve to specified interval (default: 5 minutes)
   - Uses median for robustness against outliers
   - Calculates binned uncertainties

**Output:**

**FITS Files:**
- `{GAIA_ID}_{filter}_{date}_{aperture}_diff.fits` (extension by extension in
  [Data products](data-products.md#the-differential-photometry-file-_difffits)) containing:
  - Target differential light curve
  - PWV-corrected light curve (if applicable)
  - Artificial comparison light curve
  - Individual comparison star light curves
  - Stellar catalogue (Gaia parameters, Teff, colours)
  - Image metadata (airmass, FWHM, seeing, etc.)
  - Quality flags and weights (`FLAGS`: `BW_FLAG` bad weather, read by the promotion check; `FLAG` the same bad-weather flag, read by the portal ingest; `SMEAR_FLAG` target aperture on a saturated smear trail. `WEIGHTS_{ap}`: `SATURATED`, `LOWFLUX`, `SMEARED`)

**ASCII Files:**
- `lightcurves/{GAIA_ID}_{filter}_{date}_{aperture}_MCMC`: the target's light curve with the quantities used to detrend
  it, ready for transit modelling. [Data products](data-products.md#the-light-curve-as-text-_mcmc) lists the columns.

**Plots:**
- Unbinned and binned light curves
- PWV-corrected light curves
- Multi-night stitched light curves
- Diagnostic plots: airmass vs flux, FWHM vs flux, background trends
- PWV comparison (original/processed/interpolated)
- RMS vs magnitude for comparison star quality assessment

**Parameters:**
- `--ap`: Aperture number (3-8, corresponding to different radii)
- `--bin`: Time binning in minutes (the pipeline uses 5)
- `--teff`: Target effective temperature (auto-retrieved if not provided)

**Quality Metrics:**
- Point-to-point scatter (unbinned RMS)
- Binned RMS (typically 0.1-0.5% for bright targets)
- Comparison star weights
- PWV correction effectiveness (RMS before/after)

## Aperture sizes

T9 measures 13 apertures and T10 makes light curves for numbers 3 to 8. The radius is a multiple of the 4-pixel core
radius:

| Aperture | Radius (pixels) | Andor, 0.34"/pixel | SPIRIT, 0.31"/pixel |
|---|---|---|---|
| 3 | 4.0 | 1.4" | 1.2" |
| 4 | 5.7 | 1.9" | 1.8" |
| 5 | 8.0 | 2.7" | 2.5" |
| 6 | 11.3 | 3.8" | 3.5" |
| 7 | 16.0 | 5.4" | 5.0" |
| 8 | 20.0 | 6.8" | 6.2" |

The SPECULOOS portal shows aperture 5. T10 also records the aperture it rates best for each target in
`lightcurves/*_bestap.txt`: the one with the smallest product of scatter and mean error in the 5-minute bins, passing
over any aperture that reaches a saturated star's smear trail while another is clear.
