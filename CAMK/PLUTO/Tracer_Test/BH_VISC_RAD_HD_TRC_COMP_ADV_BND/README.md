## PLUTO Server Test 2

This directory repeats the long run of `../Server_Test/` with one change to the tracer at the outer
boundary. In the first long run the tracer ended up mixed to a uniform value of 0.2 in the disk and
in the corona, so viscosity and opacities acted at a fifth of their strength everywhere.

### Contents

| File | Purpose |
|---|---|
| `init.c` | setup of `../Server_Test/`, with the boundary change below |
| other `*.c` `*.h` `makefile` `bind.sh` `run_scaling.sh` | copied from `../Server_Test/` |
| `pluto.ini` `pluto_long.ini` | copied from `../Server_Test/` |
| `Server_Analysis.ipynb` | copy of `../Server_Test/Server_Analysis.ipynb`, outputs cleared |

### 1. Cause

The outer boundary supplies the disk by setting the density of the ghost cells near the midplane,
but copied the tracer from the last interior cell. Within a viscous time the disk is replaced by
material from this supply, so any mixing at the disk surface lowers the tracer, and no material
with a tracer of 1 enters to restore it. A passive scalar without a source mixes toward its mass
weighted mean, which was 0.2.

> *The tracer runs of the internship, such as `BH_VISC_HD_TRC`, used the same boundary, but ran
> for only 1000 gravitational times, far below the viscous time of 9500 gravitational times at
> R = 10, so the dilution did not show. In the radiation runs the tracer was a diagnostic only.*

### 2. Change

In the `X1_END` boundary of `init.c`:

1. Gas in the disk supply region, within `atan(1.25 eps)` of the midplane, gets a tracer of 1.
2. Elsewhere, gas flowing in gets a tracer of 0 and gas flowing out keeps the value of the last
   interior cell.

A serial test in the sandbox from t = 0 to t = 20 kept the tracer within 0 to 1, with 1 in the
outer boundary column at the midplane.

### 3. Run

The run is the same as the long run of `../Server_Test/`, on 16 processes of `pepi`:

```
screen -S pluto
cd ~/Server_Test_2 && make clean && make -j16
mkdir -p long && cd long && cp ../pluto ../pluto_long.ini ../definitions.h .
cp pluto_long.ini pluto.ini
nice -n 10 mpirun -np 16 --bind-to none ../bind.sh ./pluto -i pluto_long.ini
```

It takes about 8 hours. The directory is copied to `pepi` as in section 2 of the README of
`../Server_Test/`, with `Server_Test_2` in place of `Server_Test`.

### 4. Analysis

`Server_Analysis.ipynb` reads `long/` as before. The tracer checks now load t = 1000, 10000 and
40000, so they show how the tracer develops. Expected, if the change works: a tracer near 1 inside
the disk and near 0 in the corona, an effective viscosity near the one of the HR run, and a thicker
disk than in the first long run.

> *If the tracer still falls well below 1 inside the disk, the mixing at the disk surface is
> numerical, and the next step is a finer angular grid near the midplane.*
