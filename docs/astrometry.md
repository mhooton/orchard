# Astrometry and the reference catalogue (T7–T8)

T7 works out exactly where on the sky every frame points. T8 stacks the best frames, detects the stars in the stack,
matches them to Gaia and picks out the target.

## Stage T7: Astrometric Calibration

**Modules:** `src/astrom/astrometry.py`, `src/astrom/pointer_wcs.py`

Performs plate solving to establish World Coordinate System (WCS) solutions for each reduced science frame. Uses local Gaia DR3 database for fast, offline astrometric calibration.

**Why After Reduction for SPIRIT:**  
NIR images are noisy with many hot pixels. Calibration removes these false sources, dramatically improving plate solve success rates.

**Process:**

1. **Source detection**: cleans the image, detects sources at several smoothing scales and ranks them by brightness.

2. **Catalogue query**: reads the stars around the header pointing from the local Gaia database, in a box twice the
   field of view, with proper motions applied to the observation date.

3. **Solving**: the plate scale is known to about 1%, so only a rotation, a parity and a shift are left to find. Pairs
   of stars vote for the rotation, and the best candidate is refined by cross-matching. `twirl`'s pattern matching, the
   solver until October 2026, is the fallback. A frame that fails is tried again from the solution of the frame
   nearest to it in time.

   Every solution has to pass the same check before it is written: at least 6 detections within 3 pixels of a catalogue
   star (5 in sparse fields, if nearly complete), too many to be chance. [Plate solving](plate-solving.md) has the
   method, the thresholds and how to read a failure.

4. **WCS Output:**
   - Writes the WCS keywords to the calibrated frame's header (never to the raw frame)
   - Keeps the night's solutions in the WCS cache, `<BASEDIR>/PipelineOutput/wcs_cache/<TEL>/<night>.ecsv`

**WCS cache** ([wcs-cache.md](wcs-cache.md)): before solving, T7 applies the solution an earlier run kept
for a frame, header only, when the raw frame, the calibrated frame's shape, the solver (`SOLVER_EPOCH`), the Gaia
database and astropy/twirl are unchanged and a code release or the running commit wrote it. Only the other frames
are solved; their solutions are added to the table afterwards. A WCS already in a frame's header (Astra's,
PinPoint's, ESO's) never counts as solved. Failed frames are not kept, and any fault in the cache only means the
frame is solved.

**Output:**
- Updated FITS headers with WCS keywords (CRVAL, CRPIX, PC matrix), and HISTORY `T7: WCS solved` or
  `T7: WCS from cache`
- The night's WCS cache table
- Plate solve success/failure logged to console, with a `WCS cache:` line for frames taken from the cache
- Diagnostic plots (if verbose mode enabled)

**Parameters:**
- `--force-platesolve`: ignore the WCS cache, solve every frame and refresh its rows (SSO pipeline jobs pass it
  until the cache is validated: `force_platesolve` in `jobqueue/config.py`)
- `--timeout`: Maximum time per image (default: 60s)
- `--cores`: Number of parallel processes
- `WCS_CACHE_DIR` (environment): keep the cache tables under this directory instead

**Performance:** Typical plate solve time: 2-5s per image with local database, ~60s timeout handles difficult fields.

**Success Rates:** >95% for ANDOR (optical), >85% for SPIRIT (NIR after reduction).

## Stage T8: Stack Image and Catalogue Creation

**Module:** `src/photometry/catalogue_fov.py`

Creates deep stacked images from multiple science frames and generates source catalogues for photometric reference. Essential for establishing the field star catalogue used in differential photometry.

**Process:**

1. **Frame selection:**
   - Works outwards from the middle of the night, where the sky background is lowest
   - Takes enough frames for 1,200 s of exposure: at least 40 and at most 400, or every frame if there are fewer
   - Leaves out frames without a WCS

2. **Image stacking:**
   - Refits each selected frame's WCS, and drops those that fail
   - Stacks the rest on their WCS with CASU's `imstack`

3. **Source Detection:**
   - Runs `casutools.imcore` on stacked image
   - Detection threshold set by the `c_thresh` argument (8σ in production)
   - Detects ~100-1000 sources per field depending on crowding

4. **Gaia Cross-Matching:**
   - Matches detected sources to Gaia DR3 from the local database (`GAIADATABASEPATH`),
     propagating every catalogue position from J2016.0 to the night with its proper motion
   - Retrieves proper motions, parallaxes, G-band magnitudes
   - Stores cross-match in `Gaia_Crossmatch` FITS extension (both `GAIA_DR2_ID` and `GAIA_DR3_ID`)
   - Also returns hand-added objects from the database's `custom_sources` table (see [Targets missing from Gaia](#targets-missing-from-gaia-or-from-the-local-database))
   - Reports match percentage for quality assessment

5. **Target Identification** (`utils/target_management.py`):
   - Reads the primary target's Gaia ID from the night's schedule plan file, then applies
     `calibration/target_id_aliases.csv` for plan files known to carry a wrong ID
   - Matches that ID against **either** `GAIA_DR2_ID` or `GAIA_DR3_ID` of the crossmatch
   - If nothing matches, looks the ID up directly in the local database and logs one of two
     distinct statuses: `PRIMARY_NOT_IN_DB` (the star is missing from our database, a build
     problem that will fail on every night) or `PRIMARY_NOT_IN_FOV` (the star is in the
     database but not in tonight's catalogue)
   - Coordinate fallback: propagates the star's position to the night with its proper motion
     (from the database, else the plan-file J2000 position without proper motion) and accepts
     the nearest detection within 2 arcsec, provided it carries no conflicting Gaia ID. The
     schedule ID and any database astrometry/photometry are then injected into that catalogue
     row so every later stage keys on it as usual
   - Falls back to the TOI table for `TOI-*` names, and always adds 40 pc target-list stars
     in the field as secondary targets
   - Records `PRIM_HOW`, `PRIM_ST`, `PRIM_ID` and `SCHED_ID` in the `Gaia_Crossmatch` header
     so the method used on each night is auditable

6. **Backup System:**
   - Preserves best stack catalogue when subsequent runs fail
   - Automatically restores backup if current run produces poor results
   - A backup is validated by content (the target must be in it, by DR2 or DR3 ID) and is
     rejected when more than 30 days old for a target without proper motion, because catalogue
     positions are propagated to the night and a row without proper motion stays put
   - Useful for nights with degraded data quality

### Targets missing from Gaia or from the local database

Wolf 359 (Sp1056+0700) is the cautionary example: it has no Gaia DR2 entry, so the scheduler
wrote the ID of a G=16 neighbour into its 2021 to 2022 plan files, and the database build
dropped it because it required a DR2 counterpart. Every product from four years of data was
either the neighbour's light curve or no photometry at all. Four cases are handled:

- *In DR3 but not DR2* (bright, very high proper-motion nearby stars): keep the database
  built with `gaia-tmass-sqlite/db_maker.py` at or after the `g_cut_dr3_only` change, or run
  `augment_dr3_only.py` on an existing database. Nothing else is needed.
- *Name resolves to no ID* (missing from schedule, TOI table and target list): the coordinate
  fallback above finds it. 59 rows of `ml_40pc.txt` carry a zero ID;
  `utils/resolve_master_list_gaia_ids.py` identifies them in DR3 and its report feeds the
  generated table (see [The 40 pc Target Table](targets.md#the-40-pc-target-table)). Its 12 *weak*
  matches — neither a proper motion nor a 2MASS counterpart, so a neighbour is as likely as
  the target — are recorded but deliberately left unidentified; `--allow-weak` overrides that
  once a human has reviewed them.
- *Not in Gaia at all* (faint T/Y dwarfs): add a row to
  `calibration/supplementary_sources.csv` with a synthetic numeric ID above 9e18 and load it
  with `python -m utils.supplementary_sources load`. Estimate G and colours from the spectral
  type; Teff feeds the PWV correction.
- *In Gaia DR2 and DR3 but left out by the database build* (no DR2 2MASS match, or a DR2/DR3
  strip boundary; T8 logs `PRIMARY_NOT_IN_DB`): add the row the build would have written to
  `calibration/gaia_db_manual_rows.csv` and run `python -m utils.gaia_db_manual_rows apply`
  (see [Local Gaia Database](targets.md#local-gaia-database)). The CSV's header defines a code for each
  non-standard choice (proper motion from DR2 for a 2-parameter DR3 solution, from 2MASS when
  Gaia has none, and so on), and every row lists its codes and sources.

For a coordinate fallback to work on a fast-moving star the proper motion must be known, so
put the star in the database or the supplementary table rather than relying on plan-file
coordinates alone.

**Output:**
- `{GAIA_ID}_outstack_{filter}.fits` - Deep stacked image 
- `{GAIA_ID}_stack_catalogue_{filter}.fits` - Source catalogue with:
  - Image coordinates (X, Y pixels)
  - Equatorial coordinates (RA, Dec)
  - Aperture photometry (13 apertures)
  - Gaia DR3 cross-match (proper motions, G-mags, source IDs)
- `{filter}_stacked.dat` - List of images included in stack

**Quality Metrics:**
- Number of detected sources
- Gaia cross-match percentage (typically >80% for good fields)
- Stack depth (number of contributing frames)

**Reuse:** Stack catalogues are stored in `StackImages/` and reused across nights for the same target, avoiding repeated stacking.
