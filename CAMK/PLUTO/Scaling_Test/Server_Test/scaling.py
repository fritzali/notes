import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

T_START = 40000.0
T_STOP = 40010.0
T_RUN = 40000.0

here = Path(__file__).resolve().parent
results = here / (sys.argv[1] if len(sys.argv) > 1 else 'results_pepi_tmp')
disturbed = here / 'results_pepi_home'


def read(path):
    timings = defaultdict(list)
    with open(path / 'timings.csv') as f:
        for row in csv.DictReader(f):
            timings[int(row['np'])].append(float(row['seconds']))
    nps = np.array(sorted(timings))
    return nps, np.array([min(timings[n]) for n in nps])


nps, seconds = read(results)

speedup = seconds[0] / seconds * nps[0]
efficiency = speedup / nps
per_tg = seconds / (T_STOP - T_START)
run_hours = per_tg * T_RUN / 3600.0
core_hours = run_hours * nps

print(f'{"np":>4} {"seconds":>9} {"speedup":>8} {"efficiency":>10} {"s/t_g":>8} {"run h":>8} {"core h":>8}')
for n, s, sp, e, p, h, c in zip(nps, seconds, speedup, efficiency, per_tg, run_hours, core_hours):
    print(f'{n:>4} {s:>9.1f} {sp:>8.2f} {e:>10.2f} {p:>8.2f} {h:>8.1f} {c:>8.1f}')

plain = FuncFormatter(lambda v, pos: f'{v:g}')

fig, axs = plt.subplots(1, 2, figsize=[10, 4.4], layout='constrained')

axs[0].plot(nps, nps, color='black', ls='--', lw=1.0)
axs[0].plot(nps, speedup, color='C0', lw=1.6, marker='o', ms=5)
if disturbed.exists() and disturbed != results:
    nps_h, seconds_h = read(disturbed)
    speedup_h = seconds_h[0] / seconds_h * nps_h[0]
    axs[0].plot(nps_h, speedup_h, color='C0', lw=1.0, ls=':', marker='o', ms=3, alpha=0.6)
    axs[1].plot(nps_h, speedup_h / nps_h, color='C0', lw=1.0, ls=':', marker='o', ms=3, alpha=0.6)
axs[0].set_xscale('log', base=2)
axs[0].set_yscale('log', base=2)
axs[0].set_xlim(0.9, nps[-1] * 1.1)
axs[0].set_ylim(0.9, nps[-1] * 1.1)
axs[0].set_xticks([1, 2, 4, 8, 16])
axs[0].set_yticks([1, 2, 4, 8, 16])
axs[0].yaxis.set_major_formatter(plain)
axs[0].set_ylabel('Speedup')
axs[0].set_title('Speedup', fontsize=10, loc='left')
axs[0].legend(handles=[Line2D([], [], color='C0', lw=1.6, marker='o', ms=5, label='Measured, local disk'),
                       Line2D([], [], color='C0', lw=1.0, ls=':', marker='o', ms=3, alpha=0.6,
                              label='Measured, network home'),
                       Line2D([], [], color='black', ls='--', lw=1.0, label='Ideal')],
              loc='upper left', frameon=False, fontsize=8, handlelength=3)

axs[1].axhline(1.0, color='black', ls='--', lw=1.0)
axs[1].plot(nps, efficiency, color='C0', lw=1.6, marker='o', ms=5)
axs[1].set_xscale('log', base=2)
axs[1].set_xlim(0.9, nps[-1] * 1.1)
axs[1].set_ylim(0, 1.1)
axs[1].set_xticks([1, 2, 4, 8, 16])
axs[1].set_ylabel('Parallel Efficiency')
axs[1].set_title('Efficiency', fontsize=10, loc='left')

for ax in axs:
    ax.xaxis.set_major_formatter(plain)
    ax.set_xlabel('MPI Processes')
    ax.spines[['top', 'right']].set_visible(False)

fig.savefig(results / 'scaling.png', dpi=150)
print(f'wrote {results / "scaling.png"}')

# AWS budget, see the README: one Genoa core on Azure took GENOA seconds for 10 t_g, cloud cores
# are assumed CLOUD_SLOWDOWN slower, and the serial fraction of the old setup is doubled
GENOA = 97.12
CLOUD_SLOWDOWN = 1.15
SERIAL = 2 * 0.0266
T_PLAN = 50000.0
R_EXT = np.log(300 / 2.1) / np.log(30 / 2.1)
PRICE = 1.7619 / 32
PRICE_HPC = 7.7252 / 192
RERUN = 1.4
CONTINGENCY = 0.2
OTHER = 1200
N_MAX = 256

# work per run is cells / dt * t, the magnetic runs take MHD_COST times as long per cell
MHD_COST = 1.8
BUDGET = [
    ('Quarter Plane Tests', 'low resolution', 0.375 * R_EXT, 1.47, 1.0, 8, 8, PRICE, '-.'),
    ('Quarter Plane', 'production', R_EXT, 1.0, 1.0, 16, 16, PRICE, '-'),
    ('Both Hemispheres', '', 2 * R_EXT, 0.7, 1.0, 32, 6, PRICE, '--'),
    ('Equatorial Plane', '', 3.33 * R_EXT, 1.2, 1.0, 32, 8, PRICE, ':'),
    ('Resolution Check', 'both hemispheres, 1.5 times', 2 * R_EXT * 2.25, 0.7 / 1.5, 1.0, 48, 2,
     PRICE, (0, (8, 2))),
    ('Magnetic Fields', 'both hemispheres, 15000 t_g', 2 * R_EXT * 2.25, 0.7 * 0.8 / 1.5 / MHD_COST, 0.3,
     64, 3, PRICE, (0, (3, 1, 1, 1, 1, 1))),
    ('Three Dimensional Pilot', '3000 t_g', 120.0, 0.15, 0.06, 192, 1, PRICE_HPC, None),
]

x = 1.0 - 1.0 / nps
y = seconds / seconds[0] - 1.0 / nps
serial = np.sum(x * y) / np.sum(x * x)
base_hours = GENOA * CLOUD_SLOWDOWN / 10.0 * T_PLAN / 3600.0

print()
print(f'serial fraction of the HR grid from 1 to {nps.max()} processes: {serial:.4f}, '
      f'budget assumes {SERIAL:.4f}')
print(f'budget for runs of {T_PLAN:.0f} gravitational times')
print()
print(f'{"item":<24} {"work":>6} {"np":>4} {"wall h":>7} {"core h":>7} {"runs":>5} {"USD":>6} '
      f'{"rounded":>8}')

n = np.unique(np.round(np.geomspace(1, N_MAX, 300)).astype(int))

fig, axs = plt.subplots(1, 2, figsize=[10, 4.4], layout='constrained',
                        gridspec_kw=dict(width_ratios=[1.15, 1]))
handles, bars = [], []

for label, note, cells, dt, t, n_run, runs, price, style in BUDGET:
    work = cells / dt * t
    s = SERIAL / np.sqrt(cells)
    wall_run = base_hours * work * (s + (1.0 - s) / n_run)
    usd = wall_run * n_run * runs * price * RERUN
    rounded = max(100, round(usd, -2))
    print(f'{label:<24} {work:>6.2f} {n_run:>4d} {wall_run:>7.1f} {wall_run * n_run:>7.0f} {runs:>5d} '
          f'{usd:>6.0f} {rounded:>8.0f}')
    bars.append((label if not note else f'{label}\n{note}', rounded, runs, n_run, wall_run))
    if style is None:
        continue
    wall = base_hours * work * (s + (1.0 - s) / n)
    axs[0].plot(n, wall, color='C1', ls=style, lw=1.6)
    axs[0].plot(n_run, wall_run, 'o', ms=7, mfc='white', mec='C1', mew=1.6, zorder=5)
    handles.append(Line2D([], [], color='C1', ls=style, lw=1.6, label=label))

compute = sum(b[1] for b in bars)
subtotal = compute + OTHER
total = subtotal + round(CONTINGENCY * subtotal, -2)
print()
print(f'compute {compute:.0f}, storage, data transfer and setup {OTHER}, subtotal {subtotal:.0f}, '
      f'total with {CONTINGENCY:.0%} contingency {total:.0f} USD')

handles.append(Line2D([], [], color='C1', marker='o', ms=7, mfc='white', mew=1.6, ls='none',
                      label='Planned Processes'))
axs[0].legend(handles=handles, loc='upper right', frameon=False, fontsize=8, handlelength=3)
axs[0].set_xscale('log', base=2)
axs[0].set_yscale('log')
axs[0].set_xlim(0.9, N_MAX * 1.1)
axs[0].set_ylim(5, 2e4)
axs[0].set_xticks([1, 4, 16, 64, 256])
axs[0].xaxis.set_major_formatter(plain)
axs[0].yaxis.set_major_formatter(plain)
axs[0].set_xlabel('MPI Processes')
axs[0].set_ylabel('Wall Hours per Run')
axs[0].set_title('Wall Time', fontsize=10, loc='left')

labels, usd, runs, counts, walls = zip(*bars)
y = np.arange(len(bars))[::-1]
axs[1].barh(y, usd, color='C1', height=0.55)
for yy, u, r, c, w in zip(y, usd, runs, counts, walls):
    axs[1].annotate(f'{u:.0f} USD\n{r} × {c} processes, {w:.0f} h', (u, yy), xytext=(5, 0),
                    textcoords='offset points', va='center', fontsize=8, color='0.25',
                    linespacing=1.15)
axs[1].set_yticks(y, labels, fontsize=8)
axs[1].set_xlim(0, 1700)
axs[1].set_xlabel('USD')
axs[1].set_title(f'Compute {compute:.0f} USD, Total {total:.0f} USD', fontsize=10, loc='left')
axs[1].tick_params(axis='y', length=0)

for ax in axs:
    ax.spines[['top', 'right']].set_visible(False)

fig.savefig(results / 'budget.png', dpi=150)
print(f'wrote {results / "budget.png"}')
