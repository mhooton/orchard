# Troubleshooting

## Common Issues

### 1. Plate Solving Failures

**Symptoms:** Many images with "FAILED" in plate solve logs. [Reading a failure](plate-solving.md#reading-a-failure)
explains each message.

**Causes:**
- Poor image quality (clouds, out of focus)
- Incorrect telescope/filter in FITS headers
- Hot pixels (SPIRIT without bad pixel correction)
- Wrong plate scale in configuration

**Solutions:**
```bash
# Check plate solve logs
grep "FAILED" logs/20260128_1_v3.log

# Solve every frame again, ignoring the cached solutions
./main/ZLP_pipeline.sh --force-platesolve --only_T7 1 /data/SPECULOOSPipeline 20260128 8 2 Io

# Verify WCS keywords in failed images
fitsheader {failed_image}.fits | grep -E "RA|DEC|CRVAL|CRPIX"
```

### 2. No Comparison Stars Found

**Symptoms:** Light curve generation fails with "insufficient comparison stars" error.

**Causes:**
- Sparse field (few stars)
- Target very bright or very faint
- Poor Gaia cross-match (<50%)

**Solutions:**
```bash
# Check stack catalogue quality
fitsheader {stack_catalogue}.fits | grep NAXIS2  # Number of sources

# Examine Gaia cross-match
fitsheader {stack_catalogue}.fits | grep -i gaia

# Adjust comparison star selection criteria in SPlightcurve.py
# - Relax magnitude range
# - Accept more distant comparison stars
```

### 3. Memory Errors During Stacking

**Symptoms:** Pipeline crashes at T8 with memory allocation errors.

**Causes:**
- Too many input frames (>100)
- Large image dimensions
- Insufficient RAM

**Solutions:**
```bash
# Process serially to reduce memory pressure
./main/ZLP_pipeline.sh --cores 1 --only_T8 1 /data/SPECULOOSPipeline 20260128 8 2 Io
```

### 4. Catastrophic WCS Failures

**Symptoms:** All images in a night fail plate solving.

**Causes:**
- Telescope not pointing at header coordinates
- Wrong telescope in FITS header
- Corrupted Gaia database

**Solutions:**
```bash
# Verify FITS headers
fitsheader {image}.fits | grep -E "TELESCOP|RA|DEC"

# Test Gaia database access
python -c "import sqlite3; conn = sqlite3.connect('/gaia_database/gaia_dr3_unified_16jcut.db'); print('DB OK')"

# Run plate solving in verbose mode
# Edit astrometry.py: verbose=True
./main/ZLP_pipeline.sh --only_T7 --cores 1 1 /data/SPECULOOSPipeline 20260128 8 2 Io
```

### 5. PWV Correction Failures

**Symptoms:** `water_vapour.py` crashes or produces corrupted light curves.

**Causes:**
- PWV data unavailable for observation date
- Target temperature outside grid range
- Corrupted atmospheric model files

**Solutions:**
```bash
# Check PWV data availability
ls /data/SPECULOOSPipeline/water_grid_I+z_*.npy

# Verify target temperature
fitsheader {diff_file}.fits | grep TEFF

# Skip PWV correction if not critical
# Comment out PWV correction call in SPlightcurve.py
```

## Log File Locations

| Log Type | Path | Contents |
|----------|------|----------|
| Pipeline execution | `PipelineOutput/{VERSION}/{TELESCOPE}/logs/{DATE}_*.log` | Complete stdout/stderr |
| Plate solve summary | Embedded in pipeline log | Success/failure per image |
| Photometry errors | Embedded in pipeline log | Failed frames, quality issues |
| Docker logs | `docker logs orchard-server` | Container startup/errors |

The pipeline's log for a night holds every stage, and the next run of that night overwrites it. To follow it, and to count
the frames that plate-solved and list those that did not:

```bash
tail -f /data/SPECULOOSPipeline/PipelineOutput/v3/Io/logs/20260128_1_v3.log
grep -c SUCCESS /data/SPECULOOSPipeline/PipelineOutput/v3/Io/logs/20260128_1_v3.log
grep FAILED /data/SPECULOOSPipeline/PipelineOutput/v3/Io/logs/20260128_1_v3.log
```

On the production server each job also keeps its own log, which is never overwritten (see
[the job queue](job-queue.md#commands)).

## Getting Help

**Check Logs First:**

```bash
# View most recent log
ls -lt /data/SPECULOOSPipeline/PipelineOutput/v3/*/logs/*.log | head -1 | xargs tail -100

# Search for errors
grep -i "error\|exception\|failed" /data/SPECULOOSPipeline/PipelineOutput/v3/Io/logs/20260128_*.log
```

**Validate Setup:**

```bash
# Check Docker container
docker ps | grep orchard

# Verify mounts
docker exec orchard-server ls /data/SPECULOOSPipeline
docker exec orchard-server ls /gaia_database

# Test Python environment
docker exec orchard-server python -c "import astropy, photutils, fitsio; print('Environment OK')"
```
