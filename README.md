# MitsubaToFRenderer — Light-Cone Shell Queries

Reference implementation of:

> **Light-Cone Shell Queries for Scalable Time-Gated Rendering**
> Jack Cui, Juhyeon Kim, Adithya Pediredla, Wojciech Jarosz
> *Computer Graphics Forum (Proceedings of EGSR), 45(4), 2026.*
>
> [Paper (PDF)](TODO: add paper URL) · [Project page](TODO: add project-page URL)

![Light-Cone Shell Queries teaser](teaser.png)

Monte&nbsp;Carlo time-gated rendering requires sampling light paths whose total
travel time falls within a narrow interval — a constraint that is difficult to
importance sample. The vertices that yield a time-valid connection to a given
query point form a *light-cone shell* (LCS) in the joint space of position and
accumulated travel time. We store the vertices of traced light subpaths in a 4D
spatiotemporal hierarchy and recast the time-gated connection as a range query
over this shell, using pruning and importance sampling to select time-valid
vertices **without intersecting scene geometry**. This decouples the cost of time
gating from scene complexity. The method is implemented inside a bidirectional
path tracer as the `bdpt_lcs` integrator plugin, and significantly reduces
variance over prior work (BDPT, ellipsoidal path connections) on scenes with up
to 2.4M triangles.

This renderer extends [Mitsuba 0.6](https://www.mitsuba-renderer.org/) with
time-of-flight (ToF) / transient rendering; see *Lineage & credits* below.

---

## The `bdpt_lcs` integrator

`bdpt_lcs` builds a fixed pool of emitter subpaths once, organizes their vertices
into a stochastic-lightcuts-style spatiotemporal tree, and then renders in
repeated passes, querying the light-cone shell at each shade point. The time gate
is taken from the film's transient decomposition (`minBound`/`maxBound`).

Key parameters (Mitsuba `<integer>`/`<float>`/`<boolean>` properties):

| Parameter | Default | Meaning |
|---|---|---|
| `numVPLs` | 1000 | Target size of the (fixed) light-vertex pool. |
| `maxRenderTime` | 0 | Wall-clock budget in seconds. `0` ⇒ run `sampleCount` passes instead. |
| `samplesPerPass` | 1 | Samples-per-pixel rendered per pass. |
| `numLCSamples` | 1 | Stochastic lightcuts selections per pixel sample. |
| `lcClamping` | 0 | Distance clamping for lightcuts bounds. |
| `lcGeometryAlpha` | 1.0 | Threshold for the consistent-geometry term. |
| `maxDiffuseVertices` | -1 | Max diffuse sensor-subpath vertices to evaluate (`-1` = all). |
| `powerBuckets` | 8 | Temporal power buckets in the tree. |
| `prioritySplitLevels` | 3 | Top tree levels forced to split on path length. |
| `timeStretchFactor` | 1.0 | Multiplier on the path-length axis when choosing the split axis. |
| `timeSplitPeriod` | 0 | Force a path-length split every N levels (`0` = disabled). |
| `splitTree` | false | Split vertices into direct (s=1) and indirect (s≥2) trees. |
| `cosineBounds` | false | Enable cosine bounds in the tree walk. |
| `extractCollimated` | true | Connect collimated-beam vertices deterministically. |
| `bucketSpatialBounds` | false | Give each temporal power bucket its own spatial AABB. |
| `rrDepthEmitter` / `rrDepthSensor` | 5 / 5 | Russian-roulette start depth for each subpath. |
| `maxDepth` | -1 | Maximum path depth (`-1` = unbounded). |

---

## Building (native, Ubuntu)

This is a SCons-based build (there is no working CMake path). See
[`INSTALL_20.04.txt`](INSTALL_20.04.txt) for the full, copy-pasteable Ubuntu
20.04 instructions; the short version:

```bash
# Dependencies (Ubuntu 20.04)
sudo apt-get update
sudo apt-get install git g++ build-essential scons \
  libeigen3-dev libxerces-c-dev libjpeg-dev libpng-dev \
  libilmbase-dev libopenexr-dev openexr \
  libxxf86vm-dev libbz2-dev libfftw3-dev libboost-all-dev \
  libglewmx-dev libglu1-mesa-dev

# Configure: copy a build config template to config.py (config.py is gitignored)
git clone https://github.com/<your-org>/MitsubaToFRenderer.git
cd MitsubaToFRenderer
cp build/config-linux-gcc.py config.py     # edit if your paths differ

# Build (the command-line `mitsuba` binary plus all plugins)
scons

# Put the binaries / plugins on your path
source setpath.sh
```

> **Known issues on newer Ubuntu (22.04+):** the legacy GUI (`mtsgui`) depends on
> Qt4 and GLEW-MX (`libglewmx`), which are no longer packaged on recent releases.
> The command-line renderer does not need the GUI. If the GUI fails to build,
> build only what you need or disable `mtsgui` in `SConstruct`. Eigen is now
> installed via `libeigen3-dev` (the old pinned Bitbucket tarball URL is dead).

For Ubuntu 16.04, see [`INSTALL.txt`](INSTALL.txt).

---

## Running

The renderer outputs OpenEXR. For a time-gated (transient-slice) render, set the
gate on the film via the `transient` decomposition (`minBound`/`maxBound` in
path-length units; with `c = 1`, path length and travel time are interchangeable)
and use the `bdpt_lcs` integrator:

```bash
# Render the included self-contained Cornell-box-with-bunny scene
mitsuba scenes/cbox_bunny/cbox_bunny.xml
```

See [`USAGE.txt`](USAGE.txt) for the ToF/CW-ToF camera modes and the various
`-D` scene parameters, and [`INSTALLEXR2avi.txt`](INSTALLEXR2avi.txt) for viewing
or converting the `.exr` output (image / video / MATLAB).

---

## Scenes & assets

Most paper scenes rely on large meshes that are **not** included in this
repository. As a self-contained example that exercises the full pipeline, the
repository ships [`scenes/cbox_bunny/`](scenes/cbox_bunny) — a Cornell box with a
Stanford bunny — including its own `meshes/` folder. To keep the repo small it
uses the **lowest-resolution bunny** (`bun_zipper_res7`, the coarsest variant from
the triangle-count ablation). Other meshes/textures are gitignored (`*.obj`,
`*.ply`, `/meshes`, …), so the bundled scene's meshes are force-added.

---

## Lineage & credits

This project is built on **MitsubaToFRenderer**, which adds time-of-flight /
transient rendering and *ellipsoidal path connections* (Pediredla et al. 2019) on
top of [Mitsuba 0.6](https://www.mitsuba-renderer.org/) by Wenzel Jakob, and the
coded-projector/coded-camera extensions from
[mitsuba_clt](https://github.com/cmu-ci-lab/mitsuba_clt). Scene-file syntax
follows the [Mitsuba documentation](https://www.mitsuba-renderer.org/releases/current/documentation.pdf).

---

## Citation

If you use this renderer, please cite the LCS paper:

```bibtex
@article{cui2026lightcone,
  title   = {Light-Cone Shell Queries for Scalable Time-Gated Rendering},
  author  = {Cui, Jack and Kim, Juhyeon and Pediredla, Adithya and Jarosz, Wojciech},
  journal = {Computer Graphics Forum (Proceedings of EGSR)},
  volume  = {45},
  number  = {4},
  year    = {2026}
}
```

The time-gated rendering framework this builds on:

```bibtex
@article{pediredla2019ellipsoidal,
  title     = {Ellipsoidal path connections for time-gated rendering},
  author    = {Pediredla, Adithya and Veeraraghavan, Ashok and Gkioulekas, Ioannis},
  journal   = {ACM Transactions on Graphics (TOG)},
  volume    = {38},
  number    = {4},
  pages     = {1--12},
  year      = {2019},
  publisher = {ACM New York, NY, USA}
}
```

---

## License

Derived from Mitsuba, this project is free software released under the
**GNU General Public License, Version 3**
(<https://www.gnu.org/licenses/gpl-3.0.html>). Being a "viral" license, the GPL
applies to all derivative work.
