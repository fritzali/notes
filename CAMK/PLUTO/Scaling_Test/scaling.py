import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

T_START = 40000.0
T_STOP = 40001.5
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

fig, axs = plt.subplots(1, 2, figsize=[9, 3.5], constrained_layout=True)

axs[0].plot(nps, speedup, 'o-', label='measured')
axs[0].plot(nps, nps, 'k--', lw=0.8, label='ideal')
axs[0].set_xlabel('MPI processes')
axs[0].set_ylabel('speedup')
axs[0].legend(frameon=False)

axs[1].plot(nps, efficiency, 'o-')
axs[1].axhline(1.0, color='k', ls='--', lw=0.8)
axs[1].set_ylim(0, 1.1)
axs[1].set_xlabel('MPI processes')
axs[1].set_ylabel('parallel efficiency')

fig.savefig(results / 'scaling.png', dpi=150)
print(f'wrote {results / "scaling.png"}')
