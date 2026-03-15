# Nori Extensions — Final Project

**Author:** Álvaro Casals Luna

Extensions to the [Nori](https://github.com/wjakob/nori) educational ray tracer implementing three features: depth of field, participating media, and single scattering.

---

## Implemented Features

### 1. Depth of Field (`perspective_dof`)
Thin-lens camera model. Instead of a pinhole (single ray per pixel), samples a random point on a disk aperture and redirects the ray through the focal plane.

**Parameters:**
- `lensRadius` — aperture radius (0 = pinhole, no DOF)
- `focalDistance` — distance to the in-focus plane

**File:** `code/src/perspective_dof.cpp`

---

### 2. Participating Media (`medium`)
Volumetric medium supporting homogeneous and heterogeneous density distributions, Perlin noise modulation, and two phase functions.

**Density types** (`density_function_type`):
- `1` — Homogeneous
- `2` — Exponential decay from top
- `3` — Exponential decay from left
- `4` — Exponential decay from bottom
- `5` — Concentrated in top corners

**Phase functions** (`phase_function_type`):
- `1` — Isotropic
- `2` — Henyey-Greenstein (parameter `g`)

**Key parameters:**
- `sigma_t_max` — maximum extinction coefficient
- `albedo` — single scattering albedo (σ_s / σ_t)
- `perlin_weight` — Perlin noise influence [0, 1]
- `perlin_scale`, `perlin_octaves` — noise frequency and detail
- `edge_falloff` — soft edge thickness [0, 1]
- `initial_point`, `dimensions` — bounding box center and half-extents

Transmittance uses **ratio tracking** (heterogeneous) or the analytic formula (homogeneous).

**Files:** `code/include/participatingMedia.h`, `code/src/participatingMedia.cpp`

---

### 3. Single Scattering Integrator (`single_scattering`)
Single scattering integrator combining surface direct lighting (NEE) with volumetric in-scattering via ray marching. For each marching step, samples a light source and accumulates the scattered radiance weighted by transmittance and the phase function.

**Parameters:**
- `stepSize` — ray marching step size
- `maxSteps` — safety cap on number of steps
- `maxDistance` — maximum march distance when no surface is hit

**File:** `code/src/SingleScattering.cpp`

---

## Modified Base Files

These Nori base files were modified to support participating media:

| File | Change |
|------|--------|
| `code/include/object.h` | Added `EMedium` class type |
| `code/include/scene.h` | Added `getMedia()`, `m_medium` vector, forward declaration of `Medium` |
| `code/src/scene.cpp` | Added `EMedium` case in `addChild()`, included `participatingMedia.h` |

---

## Integration into Nori

Copy files into the Nori project root:

```
code/include/participatingMedia.h  →  include/nori/participatingMedia.h
code/include/object.h              →  include/nori/object.h
code/include/scene.h               →  include/nori/scene.h
code/src/participatingMedia.cpp    →  src/participatingMedia.cpp
code/src/SingleScattering.cpp      →  src/SingleScattering.cpp
code/src/perspective_dof.cpp       →  src/perspective_dof.cpp
code/src/scene.cpp                 →  src/scene.cpp
CMakeLists.txt                     →  CMakeLists.txt
```

Then rebuild:
```bash
mkdir build && cd build
cmake ..
make -j4
```

---

## Test Scenes

| File | Feature tested |
|------|----------------|
| `cbox_caustics_dof.xml` | Depth of field on Cornell box with mirror/dielectric spheres |
| `cbox_perlin_test.xml` | Participating media with Perlin noise modulation |
| `figures/FINAL_SCENE.xml` | Final scene combining DOF + participating media (fog) |

Scenes require a `meshes/` directory with the corresponding `.obj` files, and `blender_textures/` for the final scene. The Cornell box meshes are standard Nori assets; the final scene assets can be found on [Polyhaven](https://polyhaven.com) and [BlenderKit](https://www.blenderkit.com).

---

## Results

| Test | Output |
|------|--------|
| Depth of field | `figures/dof_test/` |
| Participating media (isotropic) | `figures/participatingMedia_test/` |
| Perlin noise density | `figures/perlin_test/` |
| Final scene | `figures/FINAL_SCENE.png` |
