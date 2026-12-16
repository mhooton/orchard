# Orchard

<p align="center">
  <img src="orchard.png" width="460"
       alt="A constellation of a centaur aiming an arrow at a glowing red star, drawn as an apple on a boy's head">
</p>

**The photometry pipeline of the [SPECULOOS](https://www.speculoos.uliege.be/) telescopes.** Orchard turns each night's
raw images into light curves of small, cool, nearby stars, which are searched for transiting planets.

**Documentation: [orchard.readthedocs.io](https://orchard.readthedocs.io)**

<p align="center">
  <img src="docs/_static/stages.svg" width="860"
       alt="The four groups of stages. Calibrate, T1 to T6. Locate, T7 and T8. Measure, T9 and T10. Publish, T11 and T12.">
</p>

<p align="center">
  <img src="docs/_static/example_lightcurve.png" width="760"
       alt="Brightness of the star SPECULOOS-3 over nine hours. It dips by about half a per cent for 27 minutes, inside the shaded band that marks the expected transit.">
</p>

The light curve of SPECULOOS-3 from Artemis on 2 August 2023, as orchard 5.1.1 made it. The small planet SPECULOOS-3 b
crosses the star once. The shaded band marks when the paper that announced the planet says it should
([Gillon et al. 2024](https://arxiv.org/abs/2406.00794)).

Orchard processes every night from Io, Europa, Ganymede and Callisto at Paranal and from Artemis in Tenerife, with Andor
optical cameras and the near-infrared camera SPIRIT, and it also supports SAINT-EX in Mexico.

## Documentation

These pages are also on the [documentation site](https://orchard.readthedocs.io), which you can search, except the server notes.

| I want to… | Read |
|---|---|
| use a SPECULOOS light curve | [Data products](docs/data-products.md): which file to open, what each column means, which version made it |
| understand how a light curve is made | [The pipeline at a glance](docs/pipeline.md), then the stages: [calibration](docs/calibration.md), [astrometry](docs/astrometry.md), [photometry](docs/photometry.md), [reports and publishing](docs/reports.md) |
| learn the ideas behind it | [Differential photometry, proper motion, bad pixels and water vapour](docs/concepts.md), and [how targets are identified](docs/targets.md) |
| find out why a night looks odd | [Quality monitoring](docs/quality.md) and [troubleshooting](docs/troubleshooting.md) |
| run it, or add a telescope | [Running the pipeline](docs/running.md) and [telescopes and cameras](docs/instruments.md) |
| change the code | [Development](docs/development.md) |
| look after the servers (server notes) | [The job queue](docs/job-queue.md), starting with its [day-to-day operations](docs/job-queue.md#day-to-day-operations). The login details are kept privately |

There are also design notes on [plate solving](docs/plate-solving.md), the
[calibration register](docs/calibration-register.md), [shutter detection](docs/shutter-detection.md),
[frame compression](docs/frame-compression.md) and [versioning](docs/versioning.md).

## Can I use it for my own telescope?

Probably not as it stands. Orchard is written for the SPECULOOS telescopes and for the servers where their data are
processed. It needs the CASU tools, a 41 GB local database of Gaia and 2MASS stars, and the SPECULOOS directory layout.
The code is public so that anyone using SPECULOOS light curves can see how they were made.

## Versions

Every FITS file orchard creates records the version that made it, in the header keyword `ORCHVER`. The
[version history](docs/changelog.md) says which versions can change the data products.

## Who made it

The SPECULOOS photometry pipeline was originally developed by Catriona Murray and others as part of their PhD research.
Orchard is the modernised version, maintained by Matthew Hooton at the Cavendish Laboratory, University of Cambridge. It
keeps the core scientific algorithms and improves the robustness, configuration and deployment. The SPECULOOS project is
led by Michaël Gillon (University of Liège), with contributions from institutions worldwide.

Orchard relies on the [CASU tools](http://casu.ast.cam.ac.uk/surveys-projects/software-release) of the Cambridge
Astronomical Survey Unit, [Astropy](https://www.astropy.org), [photutils](https://photutils.readthedocs.io) and
[twirl](https://github.com/lgrcia/twirl), and on the Gaia DR3 and 2MASS catalogues.

## Questions

Please open an [issue](https://github.com/mhooton/orchard/issues), or write to Matthew Hooton at mh2143@cam.ac.uk. Light
curves and observing logs are on the SPECULOOS data portal.

## Licence

Copyright © 2025 University of Cambridge

Orchard is released under the [MIT License](LICENSE).
