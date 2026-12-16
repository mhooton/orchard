---
myst:
  html_meta:
    description: Orchard is the photometry pipeline of the SPECULOOS telescopes. It turns each night's raw images into light curves of nearby ultracool dwarf stars.
---

# Orchard

**The photometry pipeline of the [SPECULOOS](https://www.speculoos.uliege.be/) telescopes.** Orchard turns each night's
raw images into light curves of small, cool, nearby stars, which are searched for transiting planets.

![The four groups of stages. Calibrate, T1 to T6. Locate, T7 and T8. Measure, T9 and T10. Publish, T11 and T12.](_static/stages.svg)

![Brightness of the star SPECULOOS-3 over nine hours. It dips by about half a per cent for 27 minutes, inside the shaded band that marks the expected transit.](_static/example_lightcurve.png)

The light curve of SPECULOOS-3 from Artemis on 2 August 2023, as orchard 5.1.1 made it. The small planet SPECULOOS-3 b
crosses the star once. The shaded band marks when the paper that announced the planet says it should
([Gillon et al. 2024](https://arxiv.org/abs/2406.00794)).

## Where to start

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} I have a light curve
:link: data-products
:link-type: doc

Which file to open, what each column means, and which version of the pipeline made it.
:::

:::{grid-item-card} I want to know how it works
:link: pipeline
:link-type: doc

The twelve stages, from raw frames to a published light curve, and the ideas behind them.
:::

:::{grid-item-card} My night looks odd
:link: troubleshooting
:link-type: doc

Failed plate solutions, missing comparison stars, missing water-vapour corrections, and where the logs are.
:::

:::{grid-item-card} I need to run or change it
:link: running
:link-type: doc

Commands and options, telescope and camera settings, and how the code is laid out.
:::
::::

## Telescopes

| Observatory | Telescopes |
|---|---|
| SPECULOOS Southern Observatory, Paranal, Chile | Io, Europa, Ganymede, Callisto |
| SPECULOOS Northern Observatory, Tenerife, Spain | Artemis |
| SAINT-EX, San Pedro Mártir, Mexico | SAINT-EX |

Callisto has carried both an optical Andor camera and the near-infrared SPIRIT camera.
[Telescopes and cameras](instruments.md) has the settings.

Orchard is written for these telescopes, and for the servers where their data are processed. The code is public so that
anyone using SPECULOOS light curves can see how they were made.

```{toctree}
:hidden:
:caption: Using the data

data-products
quality
changelog
```

```{toctree}
:hidden:
:caption: How it works

pipeline
calibration
astrometry
photometry
reports
concepts
targets
```

```{toctree}
:hidden:
:caption: Running and changing it

running
instruments
troubleshooting
development
```

```{toctree}
:hidden:
:caption: Design notes

plate-solving
wcs-cache
calibration-register
shutter-detection
frame-compression
versioning
```
