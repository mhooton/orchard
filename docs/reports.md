# Reports and publishing (T11–T12)

T11 writes a PDF report on the night. The calibrated frames are then compressed, and the night's products are checked
and published.

## Stage T11: PDF Report Generation

**Module:** `src/reporting/pdf_report_catriona.py`

Generates comprehensive PDF reports summarising nightly processing results, data quality, and light curve characteristics.

**Contents:**
- Pipeline execution summary
- Master calibration frame statistics
- Per-target photometry quality metrics
- Light curve thumbnails
- Data completeness assessment

**Output:**
- `reports/{TELESCOPE}_{DATE}.pdf`

A night with no reduced targets - no science images at all, or every scheduled
target failing before T10 - still produces a report; the target overview page
carries a note in place of the per-target columns.

**Frames lost to the telescope** (`src/utils/telescope_faults.py`, [design note](telescope-faults.md)): page 2's
*Special Events* table says, beside the weather alert, whether the mount stopped tracking (Astra's `TRACKING`
keyword; for MaxIm DL frames, the mount's own position log, `technical_logs/<YYYY-MM-DD>/<TEL>_pos.csv`; or T7's
`Sources trailed`) and whether the pointing walked off (each solved frame's WCS), with a line per
episode: target, UT range, frames. T11 also leaves the result in
`reports/telescope_faults/<date>.json` for the queue's morning digest.

**Resource use:**
- `--nproc` sets the worker count for the image alignment behind the stack image.
  `ZLP_pipeline.sh` passes the pipeline's `CORES` budget; the default is 1.
- `--align-timeout` bounds one target's alignment (default 1800 s). On expiry the
  stack panel is dropped and the rest of the report is still produced.
- The module pins `OMP_NUM_THREADS` and friends to 1 unless the caller sets them,
  so the alignment workers do not each spawn a thread per host core.
- `ZLP_pipeline.sh` runs the whole stage under `timeout ${PDF_REPORT_TIMEOUT}`
  (default 3600 s) and treats a failure as a warning, so the report can never
  hold up T12.

## After T11: Frame Packing

**Implementation:** `pack_frames` in `ZLP_pipeline.sh`, calling `utils/framepack.py`

Calibrated frames (`<target>/1/proc*.fits`) are 85% of PipelineOutput. T6 writes
them as float32; nothing in a normal run reads them after T11, so before T12 moves
them to v2 they are rewritten according to `--frame-format`:

- `rice` (default): whole ADU in 16-bit integers with a per-frame BZERO, then lossless RICE_1 compression, renamed
  `proc*.fits.fz`. No pixel moves by more than 0.5 ADU except saturated cores beyond the frame's 65,534 ADU window, and
  non-finite pixels are stored as BLANK (read back as NaN). A rerun from T7, T8 or T9 decompresses the frames first.
- `int16`: the same integers without the compression. Readers that apply the scaling (astropy, fitsio, CASU) see float
  values as before.
- `float32`: leave the frames as T6 wrote them.

Every file is written to a hidden temporary file, read back and checked, then
renamed into place with the original's mode and modification time. A frame that
fails a check is left untouched, and a failure never stops the night. Each run
appends one row per frame to `logs/framepack_<DATE>_<RUNNAME>.csv`. The stage is
skipped when the run did not make or touch frames (`--only_T12`, for instance).

`framepack.py` also converts frames outside a pipeline run, for example:

```bash
python utils/framepack.py int16 <night>/<target>/1 --workers 8 --manifest framepack.csv
python utils/framepack.py decompress <night>/<target>/1
```

Never run it on a night the pipeline is working on.

[Frame compression](frame-compression.md) covers how to read a compressed frame, and the raw frames.

## Stage T12 and promotion: publishing a night

**Implementation:** Handled in `ZLP_pipeline.sh`

Manages migration of successful processing results from development version (v3) to production version (v2). Only migrates nights where differential photometry completed successfully.

**Process:**
1. Checks each target for a `*4_diff.fits` file, a sign that T10 ran
2. If found:
   - Moves v2 data to v2_old (backup)
   - Copies v3 results to v2 (production)
   - Moves calibration frames, reduced data, reports, logs
3. If not found:
   - Leaves v2 unchanged
   - v3 results remain in development tree

**Purpose:** A night is processed in v3 while v2, which the SPECULOOS portal reads, stays as it was.

**In production a separate promotion step has replaced T12.** T12 looks at nothing but whether the file exists, so it could
publish a worse light curve than the one it replaced. Pipeline jobs now run with `--no_T12`, and
`src/utils/promote.py` then compares every light curve with what v2 already has: the star's identity, the number of
points, the scatter and the water-vapour correction. It publishes what is fit to replace it and holds the rest. The
checks and their thresholds are in the [promotion design note](promotion.md).
