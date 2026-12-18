<!-- {% raw %} -->
# ALiS Reference Manual

English | [한국어](manual.ko.md)

> This is a translation of the Korean manual, which is the authoritative version.

This document is distributed under the Artistic License 2.0, the same license as ALiS ([LICENSE](https://github.com/hseelab/alis/blob/master/LICENSE)).

**ALiS** (**A** **Li**ght **S**imulator) is a C library for finite-difference time-domain (FDTD) simulations. This document describes the syntax of C source files that use the ALiS library to run simulations.

Notation:

- In function signatures, names starting with a lowercase letter (`x`, `dt`, `filename`) denote numeric or string variables, and names starting with an uppercase letter (`World`, `Dom`) denote structure variables or structure pointer variables.
- An argument followed by `...`, such as `filename...`, is a string. As in `printf()`, it may contain format specifiers such as `%s`, `%d` and `%f`, followed by the corresponding arguments.
- Except in material declarations, all numerical values are expressed in the [natural unit system](#a1-natural-unit-system).

## Contents

1. [Creating world](#1-creating-world)
2. [Putting objects](#2-putting-objects)
3. [Exciting sources](#3-exciting-sources)
4. [Being propagated](#4-being-propagated)
5. [Extracting outputs](#5-extracting-outputs)
- Appendix: [Natural unit system](#a1-natural-unit-system), [Dispersion models](#a2-dispersion-models), [Grid specification](#a3-grid-specification)

## 1. Creating world

In ALiS, a `world` is a **structure pointer** to a `struct world`, which stores the simulation structure and its results. Each simulation needs one `world`. Usually a source file creates a single `world`, but several `world`s can be created and run at the same time. To create a `world`, three structures, `dom`, `res` and `sur`, must be created first. Trailing members of these structures may be omitted, following the C syntax.

### 1-1. Domain

The `dom` structure, which specifies the calculation domain, is created as follows.

```c
dom Dom = {{xmax}, {ymax}, {zmin, zmax}};
dom Dom = {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}};
```

If $x_\mathrm{min}$ and the like are omitted as in the first line, they are set to $x_\mathrm{min}=-x_\mathrm{max}$ and so on. For 2D simulations, setting the size in the $y$ direction to 0, rather than in $x$ or $z$, gives faster computation.

```c
dom Dom = {{xmin, xmax}, {0}, {zmin, zmax}};
```

### 1-2. Resolution

The `res` structure, which specifies the resolution, is created as follows.

```c
res Res = {dt, {dx}};
res Res = {dt, {dx}, {hc}};
res Res = {dt, {dx, dy, dz}, {hc, nsub}};
res Res = {dt, {dx, dy, dz}, {hc}, {{xmag, xmin, xmax}, ...}};
```

The variables are:

- `dt`: time resolution.
- `dx`, `dy`, `dz`: spatial resolution. If `dy` and `dz` are omitted, $dx=dy=dz$.
- `hc`: Planck's constant times the speed of light divided by $1\,\mathrm{eV}$, that is, the wavelength of light with a photon energy of $1\,\mathrm{eV}$, in the length unit used in the code. Use $hc=1240$ for lengths in $\mathrm{nm}$ and $hc=1.24$ for lengths in $\mu\mathrm{m}$.
- `nsub`: number of subdivisions in each of the $x$, $y$ and $z$ directions for subgrid averaging. If omitted, 12 when only dielectric materials are present and 1 when dispersive materials are included.
- `xmag`, `xmin`, `xmax`: non-uniform grid settings. `xmag` is an integer. Outside the region between $x_\mathrm{min}$ and $x_\mathrm{max}$, the grid size in the $x$ direction is enlarged by a factor of $x_\mathrm{mag}$, giving a coarser resolution there. $x_\mathrm{min}\le 0$ and $x_\mathrm{max}\ge 0$ are required.

`hc` is needed to convert the frequencies (in $h^{-1}\,\mathrm{eV}$) of predefined dispersive materials such as `Ag` and `Al` into the units of the code. It may be omitted for dielectric simulations that do not use predefined materials.

### 1-3. Surface

The `sur` structure, which specifies the boundary conditions, is created as follows.

```c
sur Sur = {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}};
sur Sur = {{PBC, 2*PI/kx}, {PBC, 2*PI/ky}, {zmin, zmax}};
sur Sur = {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}, {npml}};
sur Sur = {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}, {npml, smax, kmax, amax, ms, ma}};
```

The following values can be used for $x_\mathrm{min}$, $x_\mathrm{max}$, $y_\mathrm{min}$, $y_\mathrm{max}$, $z_\mathrm{min}$ and $z_\mathrm{max}$.

- `PEC`: perfect electric conductor boundary condition.
- `PML`: perfectly matched layer absorbing boundary condition. The calculation domain is automatically extended by the PML thickness, so the PML thickness need not be included when creating the `dom` structure.
- `SYM`: symmetry condition, available only at the `min` boundary. With this condition, $x_\mathrm{min}$ and the like given in `dom` are ignored and set to $x_\mathrm{min}=-x_\mathrm{max}$ and so on. The actual computation is performed only where the coordinate in that direction is positive.
- `PBC`: periodic boundary condition. If the `min` boundary is `PBC` and the `max` boundary is omitted, a simple periodic boundary condition is applied. If a value $2\pi/k$ is given at the `max` boundary, a Bloch boundary condition with Bloch vector $k$ is applied. With a Bloch boundary condition, both the electric and magnetic fields become complex, which doubles the computation time.
- `BBC`: Bloch boundary condition. Same as `PBC`, except that the Bloch boundary condition is enforced even when the `max` boundary is omitted; that is, the fields are always treated as complex.

The remaining variables set the PML. Default values are used if they are omitted.

- `npml`: PML thickness in FDTD grid cells. Default 12.
- `smax`, `kmax`, `amax`, `ms`, `ma`: CPML parameters $\sigma_\mathrm{max}$, $\kappa_\mathrm{max}$, $\alpha_\mathrm{max}$, $m_\sigma$ and $m_\alpha$. Defaults are 1, 1, 0, 3.5 and 1; if `npml` is 24 or more, the defaults become $\kappa_\mathrm{max}=10$ and $\alpha_\mathrm{max}=0.01$.

### 1-4. Creating a world

A `world` is created with the `createWorld()` function. `id_string...` is a unique string identifying the simulation and is prepended to the names of all output files of that simulation.

```c
world World = createWorld(Dom, Res, Sur, id_string...);
```

`cloneWorld()` creates another calculation space identical to an existing `world`. If `cloneWorld()` is called after structures have been put into `World` with `putObjects()` (described below), the material structure is copied as well.

```c
world Second_World = cloneWorld(World);
```

The created `World` has the following members, accessed with the `->` operator for structure pointers.

- `dt`, `dx`, `dy`, `dz`: time and spatial resolution
- `xSize`, `ySize`, `zSize`, `xyArea`, `xzArea`, `yzArea`
- `xMin`, `xMax`, `yMin`, `yMax`, `zMin`, `zMax`: calculation domain excluding the PML
- `xMIN`, `xMAX`, `yMIN`, `yMAX`, `zMIN`, `zMAX`: calculation domain including the PML
- `iMin`, `iMax`, `jMin`, `jMax`, `kMin`, `kMax`: calculation domain excluding the PML, in grid units
- `iMIN`, `iMAX`, `jMIN`, `jMAX`, `kMIN`, `kMAX`: calculation domain including the PML, in grid units
- `E->x[i][j][k]`, `E->y[i][j][k]`, `E->z[i][j][k]`: electric field components at $(i,j,k)$
- `H->x[i][j][k]`, `H->y[i][j][k]`, `H->z[i][j][k]`: magnetic field components at $(i,j,k)$

### 1-5. Resetting and deleting a world

The following function removes all sources from `World` and resets the fields to zero.

```c
void rebootWorld(World);
```

The following functions delete `World` from memory completely.

```c
void deleteWorld(World);
void deleteCloneWorld(World);
```

## 2. Putting objects

The simulation structure is defined by pairing a `matter` structure, which describes a material, with an `object` structure, which describes a geometric body, and putting them into a `world`.

### 2-1. Matter

Non-dispersive materials are created with the `n()` macro. For example, a material with a refractive index of 1.4 is `n(1.4)`. The predefined names `Air`, `Vacuum` ($=$ `n(1)`) and the perfect metal `PM` ($n=\infty$) can also be used.

- Perfect metal: `PM`
- Dielectric: `Air`, `Vacuum`, `n(n)`
- Lossy medium: `nk(n, k, f)`

`nk(n, k, f)` creates a material with the complex refractive index $n + ik$ at photon energy $f$. It sets $\varepsilon_\infty = n^2 - k^2$ and adds a conductivity pole with $\sigma = 2nkf$, which is a simple way to model a metal or an absorbing medium in single-wavelength simulations. As in other material declarations, $f$ is the photon energy in $\mathrm{eV}$; for example, `nk(2.46, 0.045, 1240./450)` at a wavelength of $450\,\mathrm{nm}$.

Dispersive materials are supported with the conductivity, Drude, Lorentz and critical-points models and their combinations. The following materials are predefined in `alis_m.h`.

- `Ag`, `Al`, `Au`, `Cr`, `Cu`, `Ni`, `Ti`, `Pd`, `Pt`, `Si`, `aSi`, `Ge`
- `oCdS`, `eCdS`: ordinary and extraordinary components of CdS ($400$–$1040\,\mathrm{nm}$, S. Ninomiya and S. Adachi, J. Appl. Phys. **78**, 1183 (1995))

The predefined metals and semiconductors are fits over $400$–$2000\,\mathrm{nm}$ to data from the CRC Handbook of Chemistry & Physics (2006) and Johnson and Christy, Phys. Rev. B **6**, 4370 (1972). To use fits over $250$–$750\,\mathrm{nm}$ instead, define `NUV` before `#include <alis_c.h>`:

```c
#define NUV
```

To use a dispersive material that is not predefined, fit it yourself and define a new `matter` in the following form. The [dispersion model](#a2-dispersion-models) used for each pole depends on its number of parameters, and up to 6 poles of any kind are supported. Frequencies and damping rates are given in $h^{-1}\,\mathrm{eV}$, not in the natural units of the code. [`dffit.ipynb`](https://github.com/hseelab/alis/blob/master/tools/dffit.ipynb) can be used for the fitting.

```c
matter Matter = {{eps}, {First_Pole, Second_Pole, ...}};
matter Birefringent_Matter = {{eps_x, eps_y, eps_z}, {First_Pole_x, First_Pole_y, First_Pole_z, ...}};
matter Drude_Matter = {{eps}, {{w1, r1}, ...}};
matter Drude_Lorentz_Matter = {{eps}, {{w1, r1}, {w2, r2, f2}, {w3, r3, f3}, ...}};
matter Drude_CP_Matter = {{eps}, {{w1, r1}, {w2, r2, f2, g2}, {w3, r3, f3, g3}, ...}};
matter Birefringent_Lorentz_Matter = {{eps_x, eps_y, eps_z}, {{wx, rx, fx}, {wy, ry, fy}, {wz, rz, fz}}};
```

Here `eps` is $\varepsilon_\infty$, and `w`, `r`, `f` and `g` are the pole parameters $\omega_i$, $\gamma_i$, $f_i$ and $g_i$.

### 2-2. Object

An object consists of a shape and its position and size. The available basic shapes are:

- `Box`, `Ball`, `Diamond`, `RodX`, `RodY`, `RodZ`, `BiconeX`, `BiconeY`, `BiconeZ`
- `DRodX`, `DRodY`, `DRodZ`, `HRodXY`, `HRodXZ`, `HRodYZ`, `HRodYX`, `HRodZX`, `HRodZY`

Position and size are given in one of two ways: by the center $(x, y, z)$ and radius $r$, or by the bounding box $x_\mathrm{min}$, $x_\mathrm{max}$, $y_\mathrm{min}$, $y_\mathrm{max}$, $z_\mathrm{min}$, $z_\mathrm{max}$ in which the object is inscribed.

```c
object New_Object = {shape, {{x, y, z}, {r}}};
object New_Object = {shape, {{x, y, z}, {rx, ry, rz}}};
object New_Object = {shape, {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}}};
```

Composite objects can be built from other objects: intersection (`Intersection`), union (`Combination`), difference (`Difference`), translation (`Translation`), rotation (`Rotation`) and lattices (`CLatticeX`, `CLatticeY`, `CLatticeZ`, `Lattice`, `DLattice`).

```c
object New_Object = {Intersection, {n}, objects {First_Object, Second_Object, ...}};
object New_Object = {Combination, {n}, objects {First_Object, Second_Object, ...}};
object New_Object = {Difference, {n}, objects {First_Object, Second_Object, ...}};
object New_Object = {Translation, {x, y, z}, objects {Old_Object}};
object New_Object = {Rotation, {{theta_x, theta_y, theta_z}, {x, y, z}}, objects {Old_Object}};
object New_Object = {CLatticeX, {{n}, {y, z}}, objects {Old_Object}};
object New_Object = {CLatticeY, {{n}, {x, z}}, objects {Old_Object}};
object New_Object = {CLatticeZ, {{n}, {x, y}}, objects {Old_Object}};
object New_Object = {Lattice, {{ax, nx}, {ay, ny}, {az, nz}}, objects {Old_Object}};
object New_Object = {DLattice, {{ax, nx}, {ay, ny}, {az, nz}}, objects {Old_Object}};
```

In `Intersection`, `Combination` and `Difference`, `n` is the number of objects to combine. The `objects` keyword is a macro for `(object[])`, which casts the following braces to an array of `object`, creating a C99 compound literal. For `Lattice` and `DLattice`, `Old_Object` must be a basic shape, but for the other composite objects `Old_Object` may itself be a composite object, so objects can be nested to any depth.

Example 1) Triangular-lattice photonic crystal slab with a single-cell defect

```c
object PhC =
    {Difference, {2}, objects {
        {Box, {{-INF, INF}, {-INF, INF}, {-100, 100}}},
        {Difference, {2}, objects {
            {DLattice, {{500, 9}, {500*sqrtf(3), 5}}, objects {
                {RodZ, {{-175, 175}, {-175, 175}, {-INF, INF}}},
            }},
            {RodZ, {{175, 175}, {-175, 175}, {-INF, INF}}},
        }},
    }};
```

When many objects must be combined, an array of `object` can be prepared in advance instead of listing each one.

Example 2) Bull's eye with pitch `p` and depth `d`

```c
object Ring[15], Disk[15][2];
for (int n=0; n<15; n++) {
    Disk[n][0] = (object) {RodZ, {{-p*(n+0.25), p*(n+0.25)}, {-p*(n+0.25), p*(n+0.25)}, {0, d}}};
    Disk[n][1] = (object) {RodZ, {{-p*(n-0.25), p*(n-0.25)}, {-p*(n-0.25), p*(n-0.25)}, {0, d}}};
    Ring[n] = (object) {Difference, {2}, Disk[n]};
}
object BullsEye = {Combination, {15}, Ring};
```

Mind the storage duration of compound literals. The following is a wrong example. The two `RodZ` objects created with `objects {...}` inside the `for` loop live only until the end of the loop body. Once the loop ends they are gone, and when `BullsEye` is defined, `Ring[n]` refers to freed memory. To avoid this, declare all objects outside the `for` loop as in the previous example.

Example 3) Wrong example

```c
object Ring[15];
for (int n=0; n<15; n++) {
    Ring[n] = (object)
        {Difference, {2}, objects {
            {RodZ, {{-p*(n+0.25), p*(n+0.25)}, {-p*(n+0.25), p*(n+0.25)}, {0, d}}},
            {RodZ, {{-p*(n-0.25), p*(n-0.25)}, {-p*(n-0.25), p*(n-0.25)}, {0, d}}}
        }};
}
object BullsEye = {Combination, {15}, Ring};
```

### 2-3. Putting into a world

Materials (`matter`) and objects (`object`) are put into `World` with `putObjects()`. The last argument is the background material, and where objects overlap, the one listed first takes precedence. `putObjects()` can be called only once per `world`.

```c
void putObjects(World, First_Matter, First_Object, ..., Background_Matter);
```

With a very large number of objects, the materials and objects can be put into arrays and passed to `putObjectArray()` instead. The `matter[]` and `object[]` arrays must have the same length, and the last element of `object[]`, which corresponds to the background material, must be left undefined or set to `{NULL}`.

```c
void putObjectArray(World, Matter_Array[], Object_Array[]);
```

ALiS computes dispersive materials with the auxiliary differential equation (ADE) method. The ADE update is performed not over the whole domain but only inside the smallest box enclosing each object of that material. Therefore, when several objects are made of the same dispersive material, it is faster to put them in separately if they are far apart, and to merge them into one `object` with `Combination` if their bounding boxes overlap.

### 2-4. Removing objects

The following function resets the simulation structure of `World`, removing all materials and objects that were put in.

```c
void removeObjects(World);
```

## 3. Exciting sources

After the structure is set up, sources are defined with the functions below. They are then applied to `World` automatically whenever `updateE(World)` and `updateH(World)` (described later) are executed. Once a source is defined, the following members become available.

- `T`: number of time steps in one period of the last source
- `N`: number of time steps until all `Pulse` sources have finished

### 3-1. Point dipole

A point dipole at $(x, y, z)$ is applied with the following function.

```c
void pointDipole(World, field, x, y, z, waveform, lambda, dlambda, amplitude, phase);
```

- `field`: field component to excite; one of `Ex`, `Ey`, `Ez`, `Hx`, `Hy`, `Hz`.
- `waveform`: `Sine` or `Pulse`.
- `lambda`: center wavelength $\lambda$.
- `dlambda`: linewidth $\Delta\lambda$ for `Pulse`, or turn-on time in periods for `Sine`. For example, `Sine` with 10 ramps up over 10 periods to full amplitude.
- `amplitude`, `phase`: optional; defaults are 1 and 0. `phase` is in degrees.

### 3-2. Planewave

A plane wave incident from the direction with polar angle $\theta$ and azimuthal angle $\phi$ is applied with the following function.

```c
void planewave(World, Dom, polarization, theta, phi, waveform, lambda, dlambda, amplitude, phase);
```

- `Dom`: total-field region of the total-field scattered-field (TFSF) method. To make the whole domain the total-field region, pass the `Dom` used to create `World`.
- `polarization`: `Ppol` or `Spol`.
- `theta`, `phi`: in degrees. Even when the background is not `Air`, `theta` is the angle in air, not in the medium.
- Other arguments are as in `pointDipole()`.

### 3-3. Focused beam

A focused beam with its focus at $(x, y, z)$ is applied with the following function. Currently only beams propagating parallel to the $z$ axis are supported.

```c
void focusedBeam(World, Dom, field, x, y, z, theta, waveform, lambda, dlambda, spotsize, amplitude, phase);
```

- `field`: `Ex` or `Ey`.
- `theta`: 0 for incidence from above, 180 for incidence from below.
- `Dom`: TFSF region, as in `planewave()`.
- `spotsize`: beam radius divided by the wavelength.
- Other arguments are as in `pointDipole()`.

### 3-4. Removing sources

The following function removes all sources defined with `pointDipole()`, `planewave()` and so on from `World`.

```c
void removeSources(World);
```

## 4. Being propagated

### 4-1. Field update

To advance the simulation by $t = N\,dt$, `updateH(World)` and `updateE(World)` must be executed $N$ times, usually in a `for` loop:

```c
for (int n=1; timer(n, N, string); n++) {
    updateH(W);
    /* Output statements ... */
    updateE(W);
    /* Output statements ... */
}
```

`n` is the current time step, `N` the total number of time steps, and `W` the `world` to advance. `timer(n, N, string)` acts as `n <= N` in the `for` loop and also prints `string` with the elapsed and estimated remaining time to `stdout`. `string` identifies the simulation; `World->ID` is convenient. It may be omitted.

## 5. Extracting outputs

Output functions are divided into simple output functions and `slice` functions. The `field` argument of every output function accepts one of the following.

- Refractive index: `RI`, `LogRI`, `ContourRI`
- Basic fields: `Ex`, `Ey`, `Ez`, `Hx`, `Hy`, `Hz`, `Jx`, `Jy`, `Jz`, `iEx`, `iEy`, `iEz`, `iHx`, `iHy`, `iHz`
- Energy density: `EE`, `UE`, `HH`, `UH`, `U`, `LogEE`, `LogUE`, `LogHH`, `LogUH`, `LogU`
- Energy flux: `Sx`, `Sy`, `Sz`, `ExHy`, `ExHz`, `EyHz`, `EyHx`, `EzHx`, `EzHy`, `JE`, `LogJE`
- Optical force: `Fx`, `Fy`, `Fz`, `Txx`, `Txy`, `Txz`, `Tyx`, `Tyy`, `Tyz`, `Tzx`, `Tzy`, `Tzz`
- Charge density: `DivE`

With the TFSF method, the following values are also available.

- Scattered fields: `ScEx`, `ScEy`, `ScEz`, `ScEE`

### 5-1. Simple output functions

The following functions compute a `field` value and return it.

```c
float get(World, field, x, y, z);
float worldMax(World, field);
float worldSum(World, field);
float poyntingX(World, x);
float poyntingY(World, y);
float poyntingZ(World, z);
float poyntingIn(World, xmin, xmax, ymin, ymax, zmin, zmax);
float poyntingOut(World, xmin, xmax, ymin, ymax, zmin, zmax);
float objectAbsorption(World, Object);
```

`poyntingX()`, `poyntingY()` and `poyntingZ()` also accept the ranges of the other two axes.

```c
float poyntingX(World, x, ymin, ymax, zmin, zmax);
float poyntingY(World, y, xmin, xmax, zmin, zmax);
float poyntingZ(World, z, xmin, xmax, ymin, ymax);
```

The following functions process the values obtained above and write them to files.

```c
void writeTxt(World, filename..., output_string...);
void writeRow(World, filename..., f1, f2, f3, ...);
void writeSpectrum(World, ntotal, lambda_min, lambda_max, filename..., f1, f2, f3, ...);
```

The following function runs the shell command `command_string`, for example to post-process files written by `writeTxt()`.

```c
void exec(command_string...);
```

Example)

```c
writeRow(World, "-time", World->t, get(World, Hz, 10, 10, 20));
writeSpectrum(World, 65536, 200, 2000, "-freq", get(World, Hz, 10, 10, 20));
```

### 5-2. Slice output functions

A `slice` is a structure pointer for more versatile output and can be thought of as a cut-out part of a `world`. It is created with the following functions. If the size in one direction is 0 the `slice` is 2D, and if it is 0 in two directions the `slice` is 1D.

```c
slice Slice = createSlice(World, xmin, xmax, ymin, ymax, zmin, zmax);
slice Slice = createSliceX(World, y, z);
slice Slice = createSliceY(World, x, z);
slice Slice = createSliceZ(World, x, y);
slice Slice = createSliceXY(World, z);
slice Slice = createSliceXZ(World, y);
slice Slice = createSliceYZ(World, x);
```

The following functions return the maximum or the sum of `field` within a `slice`.

```c
float sliceMax(World, field, Slice);
float sliceSum(World, field, Slice);
```

The following functions save a `slice` to files. In `filename...`, `%%` is replaced by `field_name-slice_name`. If `field` is `RI`, `LogRI` or `ContourRI`, `n` must be omitted; otherwise a number starting from 0 and increasing by 1 on each call is appended to `filename...`.

```c
void sliceSnap(World, field, Slice, n, filetype, filename...);
void sliceTimeAvg(World, field, Slice, n, filetype, filename...);
void sliceFreqDom(World, field, Slice, n, lambda, filetype, filename...);
```

`filetype` is `h5` for HDF5, `txt` for plain text, or `png(colormap, fnorm)` for PNG images. For PNG output, the following colormaps are available, and `fnorm` is the normalization factor.

- Field amplitude: `dkbr`, `dkrb`
- Field intensity: `gray`, `red`, `blue`, `hot`, `hsv`, `jet`

Example)

```c
slice XY = createSliceXY(World, 0);
...
/* main loop */
    ...
    sliceTimeAvg(World, Ez, XY, World->T, h5, "/%%/");
    sliceSnap(World, Ez, XY, World->T/15, png(dkbr,1), "/%%/");
```

### 5-3. Far-field output functions

Computing the far field takes three steps: (1) create a `phaser`, (2) update it while the simulation runs, and (3) compute the far field from it after the simulation.

First, a `phaser` is created with the following function. `lambda` is the wavelength, and the six numbers that follow give the extent of the phaser box. They may be omitted, in which case the whole domain is used. The `phaser` functions do not yet support non-uniform grids, so the phaser box must lie inside the uniform-grid region.

```c
phaser Phaser = createPhaser(World, lambda, xmin, xmax, ymin, ymax, zmin, zmax);
```

While the simulation runs, the `phaser` is updated with the following function.

```c
void updatePhaser(World, Phaser);
```

Finally, the far field is computed from the `phaser` with the following functions.

```c
float complex farField(Phaser, polarization, theta, phi);
float farFieldI(Phaser, polarization, theta, phi);
float farFieldFlux(Phaser, polarization, theta, phi, angle_min, angle_max, dangle);
void farFieldTheta(World, Phaser, phi, filename...);
void farFieldPhi(World, Phaser, theta, filename...);
void farFieldProfile(World, Phaser, map, Nx, Ny, filetype, filename...);
```

The `map` argument of `farFieldProfile()` accepts the following values.

- Far-field maps: `AzimuthalMap`, `NorthernAzimuthalMap`, `SouthernAzimuthalMap`, `CylindericalMap`

## Appendix

### A1. Natural unit system

Floating-point numbers have a limited range. When the magnitude of a result falls below that range (underflow) or exceeds it (overflow), it becomes 0 or infinity and the value is lost. Numerical computations should therefore use a normalized unit system in which all quantities are of order 1.

ALiS uses a natural unit system whose base units are the speed of light ($c = 299792458\,\mathrm{m/s}$) and the impedance ($Z_0 = 119.9169832\,\pi\,\Omega$) of vacuum. Consequently the vacuum permittivity ($\epsilon_0 = Z_0^{-1} c^{-1}$) and permeability ($\mu_0 = Z_0 c^{-1}$) are both 1. That is, the units of velocity, permittivity, permeability and resistance are $c$, $\epsilon_0$, $\mu_0$ and $Z_0$. Other quantities may be expressed in any units consistent with these relations.

For example, to express lengths in $\mathrm{nm}$, simply write all lengths in the code in $\mathrm{nm}$. With $\mathrm{nm}$ as the length unit, the units of wavenumber ($k$), time ($t$), frequency ($f$) and angular frequency ($\omega$) are as follows; multiplying the output numbers by these gives values in SI units.

| Quantity | Unit |
|---|---|
| Length ($L$) | $\mathrm{nm}$ |
| Wavenumber ($k$) | $2\pi\,\mathrm{nm}^{-1} = 6.28\,\mathrm{nm}^{-1}$ |
| Time ($t$) | $c^{-1}\,\mathrm{nm} = 3.34\times10^{-18}\,\mathrm{s} = 3.34\,\mathrm{as}$ |
| Frequency ($f$) | $c\,\mathrm{nm}^{-1} = 3\times10^{17}\,\mathrm{Hz} = 300\,\mathrm{PHz}$ |
| Angular frequency ($\omega$) | $2\pi c\,\mathrm{nm}^{-1} = 1.88\times10^{18}\,\mathrm{s}^{-1} = 1.88\,\mathrm{as}^{-1}$ |

In this unit system the wavelength ($\lambda$) and period ($T$) have the same numerical value, as do the frequency ($f$) and angular frequency ($\omega$). Fixing the length unit still leaves the units of electric field ($E$), magnetic field ($H$), current ($i$), intensity ($I$), power ($P$), energy ($U$) and so on undetermined, so any convenient units consistent with the relations above may be chosen.

For example, with $\mu\mathrm{W}$ as the unit of power, the other units are:

| Quantity | Unit |
|---|---|
| Power ($P$) | $\mu\mathrm{W}$ |
| Intensity ($I$) | $\mu\mathrm{W/nm^2} = \mathrm{W/\mu m^2}$ |
| Energy ($U$) | $c^{-1}\,\mu\mathrm{W}\,\mathrm{nm} = 3.34\times10^{-24}\,\mathrm{J} = 3.34\,\mathrm{yJ}$ |
| Force ($F$) | $c^{-1}\,\mu\mathrm{W} = 3.34\times10^{-15}\,\mathrm{N} = 3.34\,\mathrm{fN}$ |
| Electric field ($E$) | $(Z_0/\Omega)^{1/2}\,\mathrm{mV/nm} = 19.4\,\mathrm{mV/nm}$ |
| Magnetic field ($H$) | $(Z_0/\Omega)^{-1/2}\,\mathrm{mA/nm} = 51.5\,\mu\mathrm{A/nm}$ |
| Current ($i$) | $(Z_0/\Omega)^{-1/2}\,\mathrm{mA} = 51.5\,\mu\mathrm{A}$ |

With $\mathrm{W}$ as the unit of power, the other units are:

| Quantity | Unit |
|---|---|
| Power ($P$) | $\mathrm{W}$ |
| Intensity ($I$) | $\mathrm{W/nm^2}$ |
| Energy ($U$) | $c^{-1}\,\mathrm{W}\,\mathrm{nm} = 3.34\times10^{-18}\,\mathrm{J} = 3.34\,\mathrm{aJ}$ |
| Force ($F$) | $c^{-1}\,\mathrm{W} = 3.34\times10^{-9}\,\mathrm{N} = 3.34\,\mathrm{nN}$ |
| Electric field ($E$) | $(Z_0/\Omega)^{1/2}\,\mathrm{V/nm} = 19.4\,\mathrm{V/nm}$ |
| Magnetic field ($H$) | $(Z_0/\Omega)^{-1/2}\,\mathrm{A/nm} = 51.5\,\mathrm{mA/nm}$ |
| Current ($i$) | $(Z_0/\Omega)^{-1/2}\,\mathrm{A} = 51.5\,\mathrm{mA}$ |

### A2. Dispersion models

For dispersive materials such as semiconductors and metals, ALiS supports the conductivity, Drude, Lorentz and critical-points models. Up to 6 terms can be given per material; for birefringent materials, up to 2 terms per direction ($x$, $y$, $z$).

$$\varepsilon(\omega) = \varepsilon_\infty + \sum_i \chi_i(\omega)$$

| Model | Pole | $\chi_i(\omega)$ |
|---|---|---|
| Conductivity | `{0, σ}` | $\displaystyle -\frac{\sigma_i}{i\omega}$ |
| Drude | `{ω, γ}` | $\displaystyle -\frac{\omega_i^2}{\omega^2 + i\gamma_i\omega}$ |
| Lorentz | `{ω, γ, f}` | $\displaystyle \frac{f_i\,\omega_i^2}{\omega_i^2 - (\omega + i\gamma_i)^2}$ |
| Critical-points | `{ω, γ, f, g}` | $\displaystyle \frac{f_i\,\omega_i^2 - i g_i\,\omega_i\,\omega}{\omega_i^2 - (\omega + i\gamma_i)^2}$ |

### A3. Grid specification

| Array element | Grid position |
|---|---|
| `E->x[i][j][k]` | $E_x(i-\tfrac12,\ j,\ k)$ |
| `E->y[i][j][k]` | $E_y(i,\ j-\tfrac12,\ k)$ |
| `E->z[i][j][k]` | $E_z(i,\ j,\ k-\tfrac12)$ |
| `H->x[i][j][k]` | $H_x(i,\ j-\tfrac12,\ k-\tfrac12)$ |
| `H->y[i][j][k]` | $H_y(i-\tfrac12,\ j,\ k-\tfrac12)$ |
| `H->z[i][j][k]` | $H_z(i-\tfrac12,\ j-\tfrac12,\ k)$ |

<!-- {% endraw %} -->
