import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

T_START = 40000.0
T_STOP = 40010.0
T_RUN = 40000.0

results = Path(__file__).resolve().parent / 'results'

timings = defaultdict(list)
with open(results / 'timings.csv') as f:
    for row in csv.DictReader(f):
        timings[int(row['np'])].append(float(row['seconds']))

nps = np.array(sorted(timings))
seconds = np.array([min(timings[n]) for n in nps])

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
axs[0].set_xscale('log', base=2)
axs[0].set_yscale('log', base=2)
axs[0].set_xlim(0.9, nps[-1] * 1.1)
axs[0].set_ylim(0.9, nps[-1] * 1.1)
axs[0].set_xticks([1, 2, 4, 8, 16])
axs[0].set_yticks([1, 2, 4, 8, 16])
axs[0].yaxis.set_major_formatter(plain)
axs[0].set_ylabel('Speedup')
axs[0].set_title('Speedup', fontsize=10, loc='left')
axs[0].legend(handles=[Line2D([], [], color='C0', lw=1.6, marker='o', ms=5, label='Measured'),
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

HOMOGENEOUS = 4
CORE_SPEED = 0.7
PRICE = 0.05
EFFICIENCY_MIN = 0.7
T_PLAN = 50000.0
N_MAX = 64

SCENARIOS = [
    ('Polar Quarter Plane (2.5D)', '90 × 45', 0.375, 1.47, '-.'),
    ('Polar Quarter Plane (2.5D)', '120 × 90', 1.0, 1.0, '-'),
    ('Half Polar Range (2.5D)', '120 × 180', 2.0, 1.0, '--'),
    ('Full Equatorial Plane (2D)', '120 × 300', 3.33, 1.20, ':'),
    ('Coarse Wedge (3D)', '120 × 180 × 60', 120.0, 0.15, None),
]

fast = nps <= HOMOGENEOUS
x = 1.0 - 1.0 / nps[fast]
y = seconds[fast] / seconds[0] - 1.0 / nps[fast]
serial = np.sum(x * y) / np.sum(x * x)
base_hours = seconds[0] / (T_STOP - T_START) * T_PLAN / 3600.0 / CORE_SPEED

print()
print(f'serial fraction of the HR grid from {nps[fast].min()} to {HOMOGENEOUS} processes: {serial:.4f}')
print(f'estimates for runs of {T_PLAN:.0f} gravitational times')
print()
print(f'{"scenario":<28} {"grid":>15} {"work":>7} {"np":>5} {"efficiency":>10} {"run h":>9} {"core h":>9} {"USD":>9}')

n = np.unique(np.round(np.geomspace(1, N_MAX, 300)).astype(int))

fig, axs = plt.subplots(1, 2, figsize=[10, 4.4], layout='constrained', gridspec_kw=dict(width_ratios=[1.15, 1]))
ends, bars = [], []

for label, grid, cells, dt, style in SCENARIOS:
    work = cells / dt
    s = serial / np.sqrt(cells)
    n_best = int(np.floor(1.0 + (1.0 / EFFICIENCY_MIN - 1.0) / s))
    wall_best = base_hours * work * (s + (1.0 - s) / n_best)
    eff_best = 1.0 / (1.0 + s * (n_best - 1))
    print(f'{label:<28} {grid:>15} {work:>7.2f} {n_best:>5d} {eff_best:>10.2f} {wall_best:>9.1f} {wall_best * n_best:>9.0f} '
          f'{wall_best * n_best * PRICE:>9.0f}')
    bars.append((f'{label}\n{grid}', wall_best * n_best, n_best, wall_best))
    if style is None:
        continue

    wall = base_hours * work * (s + (1.0 - s) / n)
    axs[0].plot(n, wall, color='C1', ls=style, lw=1.6)
    axs[0].plot(n_best, wall_best, 'o', ms=7, mfc='white', mec='C1', mew=1.6, zorder=5)
    ends.append((style, f'{label}, {grid}'))

axs[0].plot(nps[fast], seconds[fast] / (T_STOP - T_START) * T_PLAN / 3600.0 / CORE_SPEED, 'o', ms=4, color='C1',
            zorder=6)

handles = [Line2D([], [], color='C1', ls=style, lw=1.6, label=text) for style, text in ends]
handles += [Line2D([], [], color='C1', marker='o', ms=4, ls='none', label='Measured'),
            Line2D([], [], color='C1', marker='o', ms=7, mfc='white', mew=1.6, ls='none', label=f'{EFFICIENCY_MIN:.0%} Efficiency')]
axs[0].legend(handles=handles, loc='upper right', frameon=False, fontsize=8, handlelength=3)

axs[0].set_xscale('log', base=2)
axs[0].set_yscale('log')
axs[0].set_xlim(0.9, N_MAX * 1.1)
axs[0].set_ylim(2, 3000)
axs[0].set_xticks([1, 2, 4, 8, 16, 32, 64])
axs[0].xaxis.set_major_formatter(plain)
axs[0].yaxis.set_major_formatter(plain)
axs[0].set_xlabel('MPI Processes')
axs[0].set_ylabel('Wall Hours per Run')
axs[0].set_title('Wall Time', fontsize=10, loc='left')

labels, usage, counts, walls = zip(*bars)
y = np.arange(len(bars))[::-1]
axs[1].barh(y, usage, color='C1', height=0.55)
for yy, u, c, w in zip(y, usage, counts, walls):
    axs[1].annotate(f'{u:.0f} core h, {u * PRICE:.0f} USD\n{c} processes, {w:.0f} h', (u, yy), xytext=(5, 0),
                    textcoords='offset points', va='center', fontsize=8, color='0.25', linespacing=1.15)
axs[1].set_yticks(y, labels, fontsize=8)
axs[1].set_xscale('log')
axs[1].set_xlim(20, 4e6)
axs[1].xaxis.set_major_formatter(plain)
axs[1].set_xticks([1e2, 1e3, 1e4, 1e5])
axs[1].set_xlabel('Core Hours per Run')
axs[1].set_title('Usage', fontsize=10, loc='left')
axs[1].tick_params(axis='y', length=0)

for ax in axs:
    ax.spines[['top', 'right']].set_visible(False)

fig.savefig(results / 'extrapolation.png', dpi=150)
print(f'wrote {results / "extrapolation.png"}')

