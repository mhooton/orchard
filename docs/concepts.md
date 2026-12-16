# The ideas behind the pipeline

Four ideas that the stages rely on, for anyone new to ground-based transit photometry.

## Differential Photometry

Dividing target flux by weighted combination of comparison stars cancels systematic effects:

```
flux_diff(t) = F_target(t) / Σ[wᵢ × Fᵢ(t)]
```

**Removes:**
- Atmospheric extinction variations
- Telescope throughput changes
- Detector sensitivity drifts
- Guiding errors (if field rotates)

**Requirements:**
- Stable comparison stars (low intrinsic variability)
- Similar brightness to target (±2 mag)
- Spatially distributed across field

**Typical Performance:**
- Bright targets (I < 12 mag): 0.1-0.3% precision (5-min bins)
- Faint targets (I > 14 mag): 0.5-1.0% precision

## Proper Motion Correction

Stars move across the sky due to transverse velocities. Without correction:

| PM (mas/yr) | Δt (years) | Pixel shift (0.35"/pix) | Impact |
|-------------|------------|------------------------|--------|
| 10 | 3 | 0.09 | Negligible |
| 50 | 3 | 0.43 | Centroiding error |
| 100 | 3 | 0.86 | Significant flux loss |
| 500 | 3 | 4.3 | Star leaves aperture |

The pipeline automatically corrects catalogue positions from Gaia epoch (J2016.0) to observation date using Gaia-measured proper motions.

## Bad Pixel Handling

**ANDOR (Optical):**  
Hot pixels are rare (<0.1%) and don't significantly impact source detection. No correction applied.

**SPIRIT (NIR):**  
Hot pixels are common (1-3%) and comparable in brightness to faint stars. Three-step correction:

1. **Detection:** Sigma-based thresholding in darks and flats
2. **Masking:** Set bad pixels to NaN
3. **Interpolation:** Replace with median of surrounding 8 pixels

**Impact on Plate Solving:**  
Without correction, hot pixels are detected as "stars" by source finder, causing false pattern matches and WCS failures. With correction, plate solve success rate improves from ~60% to >85% for SPIRIT.

## PWV Atmospheric Correction

Water vapour in Earth's atmosphere absorbs starlight, particularly in near-infrared bands. The absorption varies with:
- **PWV amount** (mm of precipitable water)
- **Airmass** (path length through atmosphere)
- **Stellar temperature** (spectral shape affects overlap with H₂O bands)

**Effect in I+z filter:**
- Cool stars (2600K): Strong absorption in H₂O bands
- Hot stars (5000K): Minimal absorption (different spectral shape)
- Differential effect: 0.1-1% depending on PWV

**Correction Method:**
1. Pre-compute atmospheric transmission models for grid of (PWV, airmass, Teff)
2. Query real-time PWV from ESO monitor at Paranal
3. Interpolate correction factor for target/comparison temperature difference
4. Apply to differential light curve

**Applicability:**
- Only Paranal observations (ESO PWV data available)
- Only targets with a known temperature of at least 2000 K; the effect matters below about 3200 K
- Only optical filters with H₂O band overlap (I+z, z')
