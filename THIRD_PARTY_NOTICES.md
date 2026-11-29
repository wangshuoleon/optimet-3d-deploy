# Third-Party Notices

This repository packages build scripts, a portability patch, and Python
post-processing around the upstream **OPTIMET-3D** solver. The compiled binary
and its object code derive from the upstream project; attribution and license
obligations follow.

## Upstream solver — OPTIMET-3D (UCL)

- Project: OPTIMET-3D, multiple-scattering (Mie matrix) solver for clusters of
  spherical particles.
- Upstream repository: <https://github.com/OPTIMET/OPTIMET>
- License: **GPL-3.0** (see `LICENSE`, copied verbatim from the upstream tree).
- The patch in `patch/optimet_port.diff` adapts the upstream source to modern
  toolchains (64-bit f2c, Eigen 3.4); it does not change the physics.

## GreatCMakeCookOff (UCL)

- Fetched at configure time into `optimet/external/src/GreatCMakeCookOff`.
- License: **MIT**, Copyright (c) 2013 University College London.
- Upstream: <https://github.com/UCL/GreatCMakeCookOff>

## pugixml

- Bundled in the upstream tree under `pugi/` (XML parsing).
- License: **MIT**, Copyright Arseny Kapoulkine.
- Upstream: <https://github.com/zeux/pugixml>

## Deploy scripts and post-processing

The shell scripts in `scripts/`, the patch, and the Python tools in
`postprocess/` are derivative works distributed under **GPL-3.0** to remain
compatible with the upstream solver.
