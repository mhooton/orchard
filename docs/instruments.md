# Telescopes and cameras

Telescope and instrument parameters are defined in `src/calibration/instrument_config.json`. This centralised configuration drives all instrument-specific processing including:

- Gain and saturation levels
- CCD geometry (overscan, trim regions)
- Dark frame handling (exposure-matched vs combined)
- Bad pixel detection thresholds
- Header keyword mappings

## Example Configuration

```json
{
  "telescopes": {
    "SPECULOOS-CALLISTO": {
      "andor": {
        "gain": 1.0029,
        "saturation_threshold": 62000,
        "naxis2": 2088,
        "dark_matching_exptime": false,
        "overscan": {
          "top_row": -15,
          "bottom_row": null,
          "left_col": 4,
          "right_col": null
        },
        "trim": {
          "top_row": 22,
          "bottom_row": 2066,
          "left_col": 2,
          "right_col": 2048
        }
      },
      "spirit": {
        "gain": 4.77,
        "gain_epochs": [
          {"from": "2022-01-01T12:00:00", "gain": 5.06},
          {"from": "2024-01-01T12:00:00", "gain": 4.77}
        ],
        "saturation_threshold": 11000,
        "naxis2": 1280,
        "dark_matching_exptime": true,
        "bad_pixel_correction": {
          "preferred_flat_filter": "zYJ",
          "hot_sigma_threshold": 5,
          "cold_sigma_threshold": 5,
          "flat_threshold": 0.1
        }
      }
    }
  }
}
```

## Telescope Name Aliases

Settings are looked up by the frame's `TELESCOP` header. A frame that names its
telescope differently from the configuration is mapped on by `telescope_aliases`:

```json
"telescope_aliases": {
  "ACP->Artemis": "Artemis"
}
```

Artemis frames say `ACP->Artemis` from the start of the survey until 2022-06-15
(ACP's telescope hub was in the chain) and `Artemis` from 2022-06-16. It is the same
camera either side: the flat-field pixel response correlates at 0.92 across the change,
as it does between neighbouring nights. Without the alias, older frames fall back to
generic defaults (no trim or overscan, no plate scale) and T8 stops at the WCS check.

## Gain, Read Noise and Saturation per Night

For the Andors, `gain` and `saturation_threshold` above are only the last fallback. No raw
header records the readout mode, and the cameras have been read out in several (measured
October 2026):

| Mode | Gain (e⁻/ADU) | Bias noise (ADU) | Saturation used (raw ADU) | Nights |
|------|---------------|------------------|---------------------------|--------|
| `NORMAL` | 0.97–1.13, by telescope and date | 5.7–6.9 | 62,000 | most |
| `GAIN3.8` | 3.6–3.9 | 2.4–2.6 | Europa 34,000; Artemis 37,300 | Europa 2019-07-25 to 10-26; Artemis 2020-08-06/07 and from 2025-10-29 |
| `FAST` | 1.19 | 9.0 | 59,500 | Ganymede 2026-02-27 to 03-01 |
| `PED7500` | 1.32 | 17.6, bias level 7,546 | 39,500 | Ganymede 2026-03-02/03 |
| `PED2900` | ~6.5, estimated | 6.3, bias level ~2,900 | 22,800 | Artemis 2026-08-06/07 |

`src/calibration/readout.py` gives each calibrated frame its own values:

1. its mode, from the noise and level of its own overscan strip (the mode can change
   during a night);
2. that mode's read noise and gain, measured from the night's own bias pairs and
   twilight-flat pairs (frames borrowed from other nights are not used);
3. failing that, the dated table `REGIMES` in `readout.py`, and only then this configuration.

T2 writes the night's measurements to `reduction/readout.json`.
`python -m calibration.readout <reduction dir>` prints them for any night without writing
anything. Instruments without an overscan (SPIRIT, MOANA) keep the configured values.

## Dated gains (`gain_epochs`)

An instrument whose gain is known to have changed lists it by date, and
`get_instrument_parameters()` gives each frame the gain of the epoch its `DATE-OBS`
falls in (`JD-OBS`/`JD` if there is no `DATE-OBS`). Each epoch runs from its `"from"`
(UTC) to the next one; boundaries sit at midday UTC so a night is never split. A frame
with no usable date, or earlier than every epoch, keeps the plain `"gain"`, which is set
to the latest epoch. T2 (read noise), T3/T5 (dark current) and T6 (`GAIN` in the frames)
all take this value, so a night has to be reduced again from T1 to pick up a change.

SPIRIT on Callisto (measured November 2026 from consecutive twilight-flat pairs of 2 s
or less, so the dark current's own shot noise does not pull the gain down; longer pairs
read up to 4% low):

| Spell | Gain (e⁻/ADU) | Read noise | Nights measured |
|-------|---------------|------------|-----------------|
| 2022-01 to 2023-03 (MaxIm; −60 °C, −55 °C from 2023-02-13) | 5.06 (night to night 4.99–5.12) | 16.1 ADU, 82 e⁻ | 83 |
| 2025-02 onwards (Astra; −50 °C, −60 °C 2025-03-17 to 04-27) | 4.77 (4.72–4.80) | 15.7 ADU, 75 e⁻ | 65 |

The change is between the two spells, not with the set point: spell-2 nights at −60 °C
give the same 4.78 as those at −50 °C. Before 2025-12-17 the configuration gave SPIRIT
1.1 (from 2025-12-05) and, in older code, 1.0029: 116 nights reduced in 2025 carry those.

`src/monitoring/monitoring.py` collects each night's mode, gain and bias level from `readout.json`
every night (see [Detector trends](quality.md#detector-trends)) and lists mode changes and nights that disagree
with `REGIMES`. Still to do from [#31](https://github.com/mhooton/orchard/issues/31): flagging a change
in the daily digest or the night's email, and showing the series on the portal.

## Instrument-Specific Features

**ANDOR (Optical):**
- Combined dark frame (scaled by exposure time)
- Overscan correction with sigma clipping
- Overscan trimmed off
- No bad pixel correction
- Readout-smear removal for shutterless frames (SSO ANDORs, `"smear"` block: readout `axis`, trail `direction`, `readout_time` in s, `n_shifts`)

**SPIRIT (NIR):**
- Exposure-matched dark frames
- Hot/cold/flatbad pixel detection and interpolation
- 1024×1280 pixel output
- Essential for source detection in noisy NIR images

## Adding a New Telescope

1. **Add instrument configuration** to `src/calibration/instrument_config.json`:

```json
{
  "telescopes": {
    "NEW-TELESCOPE": {
      "camera_type": {
        "gain": 1.0,
        "saturation_threshold": 60000,
        "naxis2": 2048,
        "dark_matching_exptime": false,
        "overscan": {
          "top_row": null,
          "bottom_row": null,
          "left_col": null,
          "right_col": null
        },
        "trim": {
          "top_row": 1,
          "bottom_row": -1,
          "left_col": 1,
          "right_col": -1
        }
      }
    }
  }
}
```

2. **Create data directories:**

```bash
mkdir -p /data/SPECULOOSPipeline/Observations/NEW-TELESCOPE/images
mkdir -p /data/SPECULOOSPipeline/PipelineOutput/v3/NEW-TELESCOPE/output
mkdir -p /data/SPECULOOSPipeline/PipelineOutput/v3/NEW-TELESCOPE/reports
mkdir -p /data/SPECULOOSPipeline/PipelineOutput/v3/NEW-TELESCOPE/logs
```

3. **Test with sample data:**

```bash
./main/ZLP_pipeline.sh --cores 1 1 /data/SPECULOOSPipeline {DATE} 2 20 NEW-TELESCOPE
```

4. **Calibrate plate scale** using field with known astrometry.
