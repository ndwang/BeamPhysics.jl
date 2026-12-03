# BeamPhysics.jl

[![DOCUMENTATION](https://img.shields.io/badge/DOCUMENTATION-4063D8?style=for-the-badge)](https://ndwang.github.io/BeamPhysics.jl/)

BeamPhysics.jl is a Julia package for analyzing charged-particle beams and electromagnetic field maps in the [openPMD BeamPhysics extension](https://github.com/openPMD/openPMD-standard/blob/upcoming-2.0.0/EXT_BeamPhysics.md).

BeamPhysics.jl was inspired by Christopher Mayes and contributors’ Python package [openPMD-beamphysics](https://github.com/ChristopherMayes/openPMD-beamphysics).

## Installation

```julia
using Pkg
Pkg.add("BeamPhysics")
```

## Quick Start

```julia
using BeamPhysics

pg = ParticleGroup("path/to/particles.h5")
std(pg, :x)      # charge-weighted RMS beam size in x [m]
norm_emit_x(pg)  # normalized horizontal emittance [m]

fm = FieldMesh("path/to/fieldmap.h5")
fm.Bz             # longitudinal magnetic field on the grid [T]
```
