# Running the pipeline

Orchard needs the CASU tools, a local Gaia database and the SPECULOOS data directories, so it is only practical to run
it where SPECULOOS data are processed. In production nobody types these commands: a
[job queue](job-queue.md) downloads and processes each night. To process a night there by hand, queue it with
`q add` instead of running the script, so that it cannot collide with another job and it appears in the daily digest.

## Docker Setup

The pipeline runs inside a Docker container for reproducibility and portability.

**Starting the Container:**

```bash
docker-compose -f /appct/data/speculoos/orchard/docker/docker-compose.server.yml up -d
```

This starts the `orchard-server` container with:
- Source code mounted from `/appct/data/speculoos/orchard/src`
- Data access to `/export/data/SPECULOOSPipeline`
- Gaia database mounted at `/gaia_database`
- Environment variables: `N_CORES=20`, `GAIADATABASEPATH`, etc.

**Entering the Container:**

```bash
docker exec -it orchard-server bash
```

**Example with Pipeline Execution:**

```bash
docker exec orchard-server bash -c "./main/ZLP_pipeline.sh --force-platesolve 1 /data/SPECULOOSPipeline 20260128 8 2 Io"
```

**Note:** All subsequent commands assume you're running inside the container. The `docker exec orchard-server bash -c` prefix is omitted for clarity.

## Basic Usage

The main pipeline script is `ZLP_pipeline.sh` located in `src/main/`.

**Syntax:**

```bash
./main/ZLP_pipeline.sh [OPTIONS] <runname> <root-directory> <dates> <c_thresh> <s_thresh> <telescope> [input_targets]
```

**Mandatory Positional Arguments:**

| Argument | Description | Example |
|----------|-------------|---------|
| `runname` | Identifier for this pipeline run | `1` |
| `root-directory` | Base directory containing Observations and PipelineOutput | `/data/SPECULOOSPipeline` |
| `dates` | Space-separated observation dates (YYYYMMDD format) | `20260128` or `20260128 20260129 20260130` |
| `c_thresh` | Detection threshold in the stacked image, T8 (σ) | `8`, as in production |
| `s_thresh` | Detection threshold when T8 and T9 refit each frame's WCS (σ) | `2`, as in production |
| `telescope` | Telescope name | `Io`, `Europa`, `Ganymede`, `Callisto`, `Artemis` |
| `input_targets` | Optional: specific targets to process | Target names (space-separated) |

**Optional Parameters:**

| Flag | Description | Default |
|------|-------------|---------|
| `--cores N` | Number of parallel processes | `N_CORES` env var (20), or 1 |
| `--force-platesolve` | T7: ignore the night's WCS cache, solve every frame and refresh its cache rows ([wcs-cache.md](wcs-cache.md)) | Disabled |
| `--save-flat-products` | T4: also write each calibrated flat (`reduction/flats/proc*`), `std.fts` and `variance.fts`. Nothing in the pipeline reads them | Disabled |
| `--frame-format F` | After T11, store the night's calibrated frames as `rice` (whole ADU, lossless Rice compression, `proc*.fits.fz`), `int16` (the same without compression) or `float32` (as T6 wrote them) | `rice` |
| `--no_T1` through `--no_T12` | Skip specific pipeline stage | All enabled |
| `--only_T1` through `--only_T12` | Run only specific stage | All enabled |
| `--from_T1` through `--from_T12` | Run from this stage on; the earlier stages' products must be there already | T1 |
| `--use-existing-calibrations` | Keep master calibrations that are already there | Disabled |

## Common Workflows

### 1. Process Single Night (Full Pipeline)

Process all targets observed on 2026-01-28 with Io telescope:

```bash
./main/ZLP_pipeline.sh 1 /data/SPECULOOSPipeline 20260128 8 2 Io
```

**What Happens:**
- T1: Classifies all images from `Observations/Io/images/20260128/`
- T2-T5: Creates master calibration frames
- T6: Reduces all science images
- T7: Plate solves reduced images
- T8: Creates the stack and its catalogue for each target
- T9: Performs aperture photometry (apertures 3-8)
- T10: Generates differential photometry light curves
- T11: Creates PDF report
- T12: Migrates successful results to production

**Output:** Complete processing for all targets, ready for science analysis.

### 2. Process Date Range

Process three consecutive nights:

```bash
./main/ZLP_pipeline.sh 1 /data/SPECULOOSPipeline "20260128 20260129 20260130" 8 2 Europa
```

The pipeline loops over each date sequentially.

### 3. Process Specific Targets

Process only two targets from a night's observations:

```bash
./main/ZLP_pipeline.sh 1 /data/SPECULOOSPipeline 20260128 8 2 Ganymede "TRAPPIST-1 TOI-1234"
```

**Note:** Target names with spaces must use double hyphens in file lists (handled automatically by `createlists.py`).

### 4. Reprocess with Forced Plate Solving

Re-run plate solving even for images with existing WCS solutions:

```bash
./main/ZLP_pipeline.sh --force-platesolve 1 /data/SPECULOOSPipeline 20260128 8 2 Callisto
```

**Use Case:** After Gaia database updates, plate scale changes, or debugging WCS issues.

### 5. Skip Calibration (Reprocess Photometry Only)

Reprocess photometry using existing calibration frames:

```bash
./main/ZLP_pipeline.sh --no_T1 --no_T2 --no_T3 --no_T4 --no_T5 1 /data/SPECULOOSPipeline 20260128 8 2 Io
```

Runs T6 onward, using existing master bias/dark/flat from previous run. `--from_T6` does the same.

### 6. Run Single Stage (Debugging)

Create stack catalogues only (useful for testing catalogue matching):

```bash
./main/ZLP_pipeline.sh --only_T8 1 /data/SPECULOOSPipeline 20260128 8 2 Artemis
```

**Available Stages:**
- `--only_T1`: Image classification
- `--only_T6`: Science reduction
- `--only_T7`: Plate solving
- `--only_T8`: Stack creation
- `--only_T9`: Aperture photometry
- `--only_T10`: Differential photometry

### 7. Serial Processing (Debugging)

Run with single core for clearer error messages:

```bash
./main/ZLP_pipeline.sh --cores 1 1 /data/SPECULOOSPipeline 20260128 8 2 Europa
```

**Recommendation:** Always debug with `--cores 1` to avoid interleaved log output from parallel processes.

### 8. Multi-Core Production Run

Process with maximum parallelisation:

```bash
./main/ZLP_pipeline.sh --cores 20 1 /data/SPECULOOSPipeline 20260128 8 2 Io
```

Significant speedup for:
- T6: Science reduction (parallel processing of frames)
- T7: Plate solving (parallel WCS fitting)
- T8: WCS solving during stack creation
- T9: Aperture photometry (parallel processing)

[How long a night takes](#how-long-a-night-takes) has the timings.

## Single steps

### One aperture only

The pipeline makes light curves for [apertures 3 to 8](photometry.md#aperture-sizes). To make one of them again from a
night's `_output.fits`, call T10's script as `ZLP_pipeline.sh` does:

```bash
cd /opt/orchard/src
OUT=/data/SPECULOOSPipeline/PipelineOutput/v3/Io/output
python diff_photometry/SPlightcurve.py \
  $OUT/20260128/{TARGET}/{GAIA_ID}_I+z_20260128_output.fits \
  -o $OUT \
  -l $OUT/20260128/{TARGET}/lightcurves \
  -f I+z -b 5 -d 20260128 -a 6 -v v3 \
  -targ /data/SPECULOOSPipeline/ml_40pc_v2.csv \
  --imagelist $OUT/20260128/reduction/1_image_{TARGET}.list
```

### PWV Correction (Paranal Only)

Apply water vapour correction to cool star observations:

```bash
cd /opt/orchard/src
python water_vapour/water_vapour.py \
  /data/SPECULOOSPipeline/PipelineOutput/v3/Io/output/20260128/1234567890123456789/ \
  --filt I+z \
  --ap 6 \
  --targname TRAPPIST-1 \
  --targ_teff 2600 \
  --sp_id SP1234567 \
  --date 20260128
```

**Requirements:**
- Target Teff of at least 2000 K
- ESO PWV data available for observation date
- Pre-computed atmospheric model grid for filter

**Effect:** Typically reduces RMS by 5-20% for I+z observations under variable PWV conditions.

## Environment Variables

Key variables defined in `docker-compose.server.yml`:

| Variable | Purpose | Default |
|----------|---------|---------|
| `ORCHARD_PATH` | Pipeline source code location | `/opt/orchard/src` |
| `PYTHONPATH` | Python module search path | `/opt/orchard/src` |
| `N_CORES` | Default parallelisation level | `20` |
| `TARGET_LIST` | Target table to use instead of the one in the data root | not set |
| `GAIADATABASEPATH` | Local Gaia catalogue database | `/gaia_database/gaia_dr3_unified_16jcut.db` |

Override defaults via `--cores` flag or by modifying docker-compose file.

## How long a night takes

In production in 2026, with 20 cores, the median is about 70 minutes per 1,000 frames for the Andor cameras and about 20
for SPIRIT. T6 (reduction), T7 (plate solving) and T9 (photometry) work frame by frame and gain most from more cores.
T2 to T5 combine large arrays in memory and gain little, and T10 runs one target at a time.
