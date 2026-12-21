## PLUTO Tracer Test

PLUTO 4.4 patch 4 does not advect passive scalars when nonrelativistic radiation is enabled. This
directory holds the patch and the long runs in which viscosity and opacities follow the advected
tracer instead of the DiskFraction classifier of `FINAL`.

### Contents

| File | Purpose |
|---|---|
| `Patch/` | patched `rhs.c` and `update_stage.c` of PLUTO 4.4 patch 4, and the diff |
| `Analysis.ipynb` | analysis of one run, chosen with `RUN_NAME` in the settings cell |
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
| `ADV` | copied from the last interior cell | done on `pepi`, 16 processes, about 8 hours |
| `ADV_BND` | 1 in the disk supply, 0 for other inflow | planned |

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

### 4. Analysis

`Analysis.ipynb` reads the run named in `RUN_NAME`. Its last sections compare the tracer with
`diskfrac` at t = 1000, 10000 and 40000 and compute the mass budget of the whole run.

> *The budget of `ADV` loses up to 96 percent of the accreted mass per 10000 gravitational times
> near the radial edges. The density floor holds only 3 × 10⁻⁴ of the mass and can only add mass,
> so it is not the cause. The flux is measured at the last cell center, not at the boundary face.*
