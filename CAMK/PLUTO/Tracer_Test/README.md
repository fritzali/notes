## PLUTO Tracer Test

PLUTO 4.4 Patch 4 does not advect passive scalars when nonrelativistic radiation is enabled. This
directory holds a fix for this bug as well as the two long runs that test it. In both, viscosity and
absorption follow the advected tracer instead of the DiskFraction classifier of the internship runs.
The second run is the origin of the [`BASELINE`](../BASELINE) setup.

### Contents

| File | Purpose |
|---|---|
| `Patch/` | patched `rhs.c` and `update_stage.c` with the difference to the original files |
| `Analysis.ipynb` | analysis of one run, shown for `ADV_BND` |
| `BH_VISC_RAD_HD_TRC_COMP_ADV/` | first run, tracer copied at the outer boundary |
| `BH_VISC_RAD_HD_TRC_COMP_ADV_BND/` | second run, tracer set at the outer boundary |

The runs are called `ADV` and `ADV_BND` below. They are compared with the high resolution run of the
internship, called `HR` here, which used the classifier and has its setup in [`FINAL`](../FINAL) for
reference.

### Patch

PLUTO computes the tracer fluxes correctly, but discards them in two places when radiation is on.
The patch applies them there. The runs also set `USE_CMA NO` because this option divides by the sum
of all tracers, which fails with a single one. Symptom, cause and fix are described in detail in the
[`PLUTO`](..) directory above.

The makefiles of both runs use the files in `Patch/` instead of the originals, so the PLUTO
installation itself stays unchanged.

### Run

Each run is built and started in its own directory:

<pre>
make PLUTO_DIR=<i>path</i>
mpirun --bind-to none -np 16 ./bind.sh ./pluto
</pre>

Both start from the initial state and cover 40000 gravitational times, which took about 8 hours each
with 16 processes on a CAMK workstation.

### Tracer

In `ADV` the outer boundary copied the tracer from the last cell of the grid. Coronal gas mixed into
these cells, the boundary passed the diluted value on to the supplied disk material, and the
dilution moved inward with the accretion flow:

| Time | Disk | Corona | Midplane (10 Gravitational Radii) | Midplane (29 Gravitational Radii) |
|---:|---:|---:|---:|---:|
| 100 | 0.99 | 0.00 | 1.00 | 1.00 |
| 1000 | 0.89 | 0.30 | 0.95 | 0.76 |
| 5000 | 0.44 | 0.17 | 0.78 | 0.20 |
| 10000 | 0.22 | 0.12 | 0.42 | 0.20 |

Disk and corona are averages weighted by mass and separated by the classifier. In the end the tracer
was about 0.2 everywhere, so viscosity and absorption were much too weak, and the disk became colder
and thinner than in the `HR` run.

> *The tracer runs of the internship without radiation used the same boundary, but were too short
> for the dilution to reach the inner disk.*

### Boundary

In `ADV_BND` the supplied disk material always enters with a tracer of one, any other inflow with
zero. The tracer in the disk then stays above 0.99 for the whole steady state, which agrees with the
`HR` run within a few percent:

| Quantity | `ADV_BND` | `HR` | `ADV` |
|---|---:|---:|---:|
| Start of Steady State (Gravitational Times) | 19700 | 23700 | 27800 |
| Accretion Rate (Eddington) | 0.0729 | 0.0731 | 0.0791 |
| Luminosity (Eddington) | 0.0570 | 0.0563 | 0.0439 |
| Radiative Efficiency | 0.0489 | 0.0481 | 0.0347 |
| Effective Viscosity / Nominal Viscosity (10 Gravitational Radii) | 2.44 | 2.65 | 0.81 |
| Wave Period (Gravitational Times) | 347 | 349 | 264 |
| Wave Phase Speed (Light Speed) | 0.0190 | 0.0190 | 0.0114 |

The classifier of the internship runs therefore captured the physics of the steady state. The `HR`
run relaxes about 4000 gravitational times later, but both runs first go through the violent phase
described below, so this difference does not have to come from the classifier.

> *The baseline run gives slightly different rates for the same setup, because it measures them at
> the cell faces instead of the cell centers.*

### Transient

Both runs begin with a violent phase, in which the disk is strongly disturbed and coronal gas
reaches the midplane several times. The steady state only follows once the early disk has recovered.

Part of this is the initial corona, which is not in equilibrium and falls onto the disk. Later tests
suggest that most of it comes from the viscous force. PLUTO uses the arithmetic mean of the density
between cells there, which can drive thin gas next to dense gas to runaway speeds.

> *The mass budget in the notebook shows a large apparent gain during this phase, because it takes
> the fluxes at the cell centers. The exact budget of the baseline run shows that the density floor
> adds only a small part of it.*
