## PLUTO Tracer Test

PLUTO 4.4 patch 4 does not advect passive scalars when nonrelativistic radiation is enabled. This
directory holds the patch and the long runs in which viscosity and opacities follow the advected
tracer instead of the DiskFraction classifier of `FINAL`.

### Contents

| File | Purpose |
|---|---|
| `Patch/` | patched `rhs.c` and `update_stage.c` of PLUTO 4.4 patch 4, and the diff |
| `Analysis.ipynb` | analysis of one run, chosen with `RUN_NAME`, saved for `ADV_BND` |
| `BH_VISC_RAD_HD_TRC_COMP_ADV/` | first long run, the tracer dilutes to 0.2 |
| `BH_VISC_RAD_HD_TRC_COMP_ADV_BND/` | the same with the tracer supplied at the outer boundary |

### 1. Patch

`NMHD_LOOP(n)` runs over the variables below `ENR`, which excludes the passive scalars, so their
fluxes are discarded in `Src/MHD/rhs.c` and in `Src/Time_Stepping/update_stage.c` when
`RADIATION_NR` is set. The patch adds the scalars with `NSCL_LOOP`. With `USE_CMA YES` a single
tracer gives 0/0, so the runs set `USE_CMA NO`.

Both run makefiles put `../Patch` in front of the PLUTO sources in `VPATH`, so the patched files are
compiled instead of the originals and the PLUTO installation stays unchanged. `PLUTO_DIR` points to
`../../PLUTO` and has to be changed on machines with PLUTO elsewhere.

### 2. Runs

Both runs start from t = 0 with the settings of `FINAL` and run to 40000 gravitational times. The
setup differs from `FINAL` as described in `../Scaling_Test/Server_Test/`: viscosity and opacities
use the tracer, limited to the range 0 to 1, and `DiskFraction()` is evaluated only for the output
variable `diskfrac`.

| Run | Outer boundary tracer | Status |
|---|---|---|
| `ADV` | copied from the last interior cell | done on `pepi`, about 7.8 hours |
| `ADV_BND` | 1 in the disk supply, 0 for other inflow | done on `pepi`, about 8.4 hours |

On `pepi`, each run is built and started inside its own directory, in a `screen` session:

```
screen -S pluto
make clean && make -j16
nice -n 10 mpirun -np 16 --bind-to none ./bind.sh ./pluto
```

The progress is followed with `tail -f pluto.0.log`. Each run writes about 11 GB.

### 3. Tracer Dilution

In `ADV` the tracer ended up at a uniform 0.2 in the disk and in the corona, so viscosity and
opacities acted at a fifth of their strength everywhere. The outputs show the cause:

| t | Disk | Corona | Midplane R = 10 | Midplane R = 29 |
|---:|---:|---:|---:|---:|
| 100 | 0.99 | 0.00 | 1.00 | 1.00 |
| 1000 | 0.89 | 0.30 | 0.95 | 0.76 |
| 5000 | 0.44 | 0.17 | 0.78 | 0.20 |
| 10000 | 0.22 | 0.12 | 0.42 | 0.20 |

Disk and corona are mass weighted means, separated by `diskfrac` above 0.5. Gas with a tracer
near 0 mixes into the outermost cells, and the boundary copied this value into the disk supply, so
the diluted tracer moved inward on the viscous time. `ADV_BND` sets the tracer of the supplied
disk to 1.

> *The internship tracer runs used the same boundary, but ran for only 1000 gravitational times,
> far below the viscous time of 9500 gravitational times at R = 10.*

As a consequence, `ADV` has a colder and thinner disk than the HR run, with an effective viscosity
of 0.4 to 0.8 instead of 2 to 3 times the nominal value. The waves remain, with a period of 264
instead of 349 gravitational times, at the same ratio of phase speed to sound speed.

### 4. Boundary Fix

In `ADV_BND` the tracer stays at 1 in the disk. The mass weighted tracer in the disk is 0.995 or
more from t = 5000 on, and the midplane tracer is 1 at all radii from t = 10000 on. The corona
settles at 0.2 to 0.25 by t = 15000, a balance between disk gas lifted by the waves and the inflow
stream and coronal gas entering at the outer boundary.

The steady state agrees with the HR run within a few percent:

| Quantity | `ADV_BND` | HR | `ADV` |
|---|---:|---:|---:|
| Start of the steady window | 19700 | 23700 | 27800 |
| Accretion rate through r_in, Eddington | 0.0729 | 0.0731 | 0.0791 |
| Luminosity through r_out, Eddington | 0.0570 | 0.0563 | 0.0439 |
| Radiative efficiency | 0.0489 | 0.0481 | 0.0347 |
| Effective viscosity at R = 10, 15, 20 | 2.44, 2.04, 2.96 | 2.65, 2.05, 2.80 | 0.81, 0.46, 0.39 |
| H/R at R = 8, 12, 20 | 0.076, 0.049, 0.048 | 0.078, 0.049, 0.047 | 0.057, 0.021, 0.016 |
| Wave period | 347 | 349 | 264 |
| Phase speed for r = 7 to 15, c | 0.0190 | 0.0190 | 0.0114 |
| Inflow equilibrium radius | 17.4 | 17.4 | 22.2 |

Times and radii are in gravitational units, the effective viscosity relative to the nominal
value. Only the effective viscosity at R = 10, 8 percent lower, and the luminosity, 1 percent
higher, differ significantly. The classifier of the earlier runs therefore captured the physics of
the steady state.

The relaxation is about 4000 gravitational times faster than in the HR run. At t = 1000 the
classifier still rated the outer midplane as corona, with values of 0.1 to 0.3 at R = 5 and 10
and about 0 beyond R = 15, while the tracer was near 1. In the HR run viscosity and absorption
followed the classifier and were largely switched off there during the first few thousand
gravitational times.

### 5. Early Transient

During the first 5000 gravitational times the initial corona, which is not in equilibrium, falls
onto the disk and piles up at the reflecting midplane. The disk is strongly disturbed, gas with a
tracer near 0 reaches the midplane at all radii several times, and the density floor acts down to
0.5 degrees above the midplane in `ADV_BND` and 9.5 degrees in the HR run at t = 1000. The mass
budget over the complete radial range shows the effect:

| t | `ADV_BND` | HR | LR |
|---|---:|---:|---:|
| 0 to 10000 | +214 | +351 | -19 |
| 10000 to 20000 | -16 | +20 | -34 |
| 20000 to 30000 | -16 | -18 | -34 |
| 30000 to 40000 | -17 | -18 | -34 |

The residual is given in percent of the mass accreted through r_in in each interval. In the high
resolution runs the floor adds two to three disk masses during the transient, in the HR run for a
longer time, in line with its later relaxation. The LR run shows no such gain, so its coarse grid
damps the collapse, which fits its relaxation at 9200 gravitational times. The steady residual
comes from the fluxes at the centers of the outermost cells and grows with the cell size.

> *The relaxation times of all these runs depend on this transient and, for HR and LR, on the
> classifier. A corona in equilibrium with the potential and both hemispheres, so that the
> midplane is no longer a boundary, remove its cause.*

### 6. Analysis

`Analysis.ipynb` reads the run named in `RUN_NAME`. Section 7 compares the tracer with `diskfrac`,
follows the tracer through time from a small separate cache `tracer_cache.npz` and computes the
mass budget of the whole run. For the runs of `../Simulation_Main/`, `RUN_NAME` takes the relative
path, and section 7 needs the output variable `tr1`, which only the tracer runs write.
