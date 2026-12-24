#!/usr/bin/env python3
"""
Analysis of one or several PLUTO disk runs, see README.md.

    python analysis.py RUN               summary.txt and plots/ in the run directory
    python analysis.py RUN_A RUN_B       side by side, in comparison/RUN_A_RUN_B next to the runs
    python analysis.py RUN --print       only print, nothing is written

To extend it, add one function with a decorator:

    @reducer       frame -> dict of scalars or radial profiles, stored as time series
    @diagnostic    run -> rows (name, value, error, unit) of the summary
    @figure        runs -> one image, drawn with the helpers below

Data that a run does not have raises Missing, which only affects that entry.
"""
import argparse
import hashlib
import inspect
import os
import re
import sys
from functools import cached_property
from pathlib import Path

import numpy as np

# ------------------------------------------------------------------ settings

DT_UNIFORM = 50.0            # bins of the uniform time series, in t_g
W_WINDOW = 2500.0            # sliding window of the relaxation test
BLOCK = 1000.0               # blocks for standard errors
REF_FRAC = 0.2               # reference interval at the end of the run
Z_CRIT = 2.0
TOL_RELAX = 0.02             # used where the strict test fails on noise
TOL_EQ = 0.2                 # tolerance of the inflow equilibrium
DISK_MIN = 0.5               # tracer above which gas counts as disk
R_TABLE = (10.0, 15.0, 20.0)
R_ANGLE = (5.0, 10.0, 20.0)   # radii of the angular profiles
R_WAVE = (4.0, 25.0)
R_PHASE = (7.0, 15.0)
WELCH_TSEG = 2500.0
WELCH_SEG = 6
PEAK_MIN = 5.0               # peak over background for a period to count
N_MAPS = 50                  # frames in the mean maps
R_ISCO = 6.0
GAMMA = 5.0 / 3.0
CACHE = 'analysis_series.npz'

G, C, AMU, KB = 6.6726e-8, 2.99792458e10, 1.66053886e-24, 1.3806505e-16
SIGMA, MSUN, YEAR, DAY = 5.67051e-5, 1.989e33, 3.15576e7, 86400.0

BUDGET = ('M_in', 'M_out', 'R_in', 'R_out', 'M_dfloor', 'E_dfloor', 'E_tfloor', 'Q_visc', 'Q_rad')

REDUCERS, DIAGNOSTICS, FIGURES = [], [], []


class Missing(Exception):
    """Data or conditions for a result are not there, the text gives the reason."""


def reducer(func):
    REDUCERS.append(func)
    return func


def diagnostic(title):
    def add(func):
        DIAGNOSTICS.append((title, func))
        return func
    return add


def figure(name, size):
    def add(func):
        FIGURES.append((name, size, func))
        return func
    return add


# ------------------------------------------------------------------ run

class Frame:
    """Variables of one output, read by name on first use, as [r, theta]."""

    def __init__(self, run, n):
        self.run, self.names, self.order = run, run.names[n], run.order[n]
        self.file, self.data = run.path / f'data.{n:04d}.dbl', {}

    def __getitem__(self, name):
        if name not in self.data:
            if name not in self.names:
                raise Missing(f'no variable {name} in the output')
            nr, nth = self.run.shape
            skip = sum(self.run.size(v) for v in self.names[:self.names.index(name)])
            a = np.fromfile(self.file, dtype=self.order + 'f8', count=nr * nth, offset=8 * skip)
            self.data[name] = a.reshape(nth, nr).T.astype(float)
        return self.data[name]


class Run:
    def __init__(self, path, tmax=None, steady=None, rebuild=False, save=True):
        self.path, self.tmax, self.steady_set = Path(path), tmax, steady
        self.rebuild, self.save = rebuild, save
        self.label = self.path.resolve().name
        self.exact = False
        for name in ('pluto.ini', 'definitions.h', 'grid.out', 'dbl.out'):
            if not (self.path / name).exists():
                sys.exit(f'{path}: {name} not found, this is not a PLUTO run directory')
        self.read_setup()
        self.read_grid()
        self.read_outputs()

    def read_setup(self):
        self.ini, section = {}, ''
        for line in (self.path / 'pluto.ini').read_text().splitlines():
            s = line.split()
            if line.strip().startswith('['):
                section = line.strip().strip('[]')
            elif len(s) > 1 and not s[0].startswith('#'):
                self.ini[section, s[0]] = ' '.join(s[1:])
        self.par = {k: float(v.split()[0]) for (sec, k), v in self.ini.items() if sec == 'Parameters'}

        text = (self.path / 'definitions.h').read_text()
        self.defs = dict(re.findall(r'^#define\s+(\w+)[ \t]+(.+?)[ \t]*$', text, re.M))
        init = self.path / 'init.c'
        init = init.read_text(errors='replace') if init.exists() else ''

        def number(name, source, default):
            m = re.search(rf'^\s*#define\s+{name}\s+\(?\s*([0-9.eE+-]+)(?:\s*\*\s*([0-9.eE+-]+))?', source, re.M)
            return float(m[1]) * float(m[2] or 1.0) if m else default

        self.rho0 = number('UNIT_DENSITY', text, 5.8e-10)
        self.mbh = number('BH_MASS', text, 1.0e8 * MSUN)
        X, Z = number('X_MASSFRAC', init, 0.70), number('Z_MASSFRAC', init, 0.02)
        mu = 1.0 / (2.0 * X + 0.75 * (1.0 - X - Z) + 0.5 * Z)

        self.rg = G * self.mbh / C**2
        self.tg = self.rg / C
        self.kappa_es = 0.2 * (1.0 + X)
        self.K_T = mu * AMU * C**2 / KB
        self.a_rad = 4.0 * SIGMA / C / (self.rho0 * C**2)
        ledd = 4.0 * np.pi * G * self.mbh * C / self.kappa_es
        self.to_ledd = self.rho0 * C**3 * self.rg**2 / ledd
        self.to_medd = self.to_ledd / 16.0
        self.to_msun_yr = self.rho0 * C * self.rg**2 * YEAR / MSUN

    def parameter(self, name):
        if name not in self.par:
            raise Missing(f'no parameter {name} in pluto.ini')
        return self.par[name]

    def read_grid(self):
        lines = [l.split() for l in (self.path / 'grid.out').read_text().splitlines()
                 if l.strip() and not l.startswith('#')]
        edges, k = [], 0
        while k < len(lines):
            n = int(lines[k][0])
            block = np.array([[float(v) for v in l[1:3]] for l in lines[k + 1:k + 1 + n]])
            edges.append(np.append(block[:, 0], block[-1, 1]))
            k += n + 1
        if len(edges) > 2 and edges[2].size > 2:
            sys.exit(f'{self.path}: three dimensional runs are not supported')

        self.re, self.the = edges[:2]
        self.r, self.th = 0.5 * (self.re[1:] + self.re[:-1]), 0.5 * (self.the[1:] + self.the[:-1])
        self.shape = (self.r.size, self.th.size)
        self.dth = np.diff(self.the)
        self.hemi = 2.0 if abs(self.the[-1] - 0.5 * np.pi) < 1e-3 else 1.0
        self.dom = self.hemi * 2.0 * np.pi * (np.cos(self.the[:-1]) - np.cos(self.the[1:]))
        self.dv = np.diff(self.re**3)[:, None] / 3.0 * self.dom
        self.cot = np.cos(self.th) / np.sin(self.th)
        self.mid = int(np.argmin(np.abs(self.th - 0.5 * np.pi) - 1e-9 * self.th))

    def size(self, name):
        nr, nth = self.shape
        return (nr + (name == 'bx1s')) * (nth + (name == 'bx2s')) * (1 + (name == 'bx3s'))

    def read_outputs(self):
        self.names, self.order, time = {}, {}, {}
        for line in (self.path / 'dbl.out').read_text().splitlines():
            s = line.split()
            if len(s) > 6:
                n = int(s[0])
                if s[4] != 'single_file':
                    sys.exit(f'{self.path}: only single_file output is supported')
                time[n], self.names[n], self.order[n] = float(s[1]), s[6:], '<' if s[5] == 'little' else '>'

        outs, stamp, self.dropped = [], [], 0
        for n in sorted(time):
            if self.tmax is not None and time[n] > self.tmax * (1.0 + 1e-9) + 0.1:
                continue
            file = self.path / f'data.{n:04d}.dbl'
            stat = file.stat() if file.exists() else None
            if stat is None or stat.st_size < 8 * sum(self.size(v) for v in self.names[n]):
                self.dropped += 1
                continue
            if outs and time[n] <= time[outs[-1]]:
                continue
            outs.append(n)
            stamp.append(stat.st_mtime)
        if len(outs) < 2:
            sys.exit(f'{self.path}: fewer than two complete dbl files')
        self.outs, self.stamp = np.array(outs), np.array(stamp)
        self.t = np.array([time[n] for n in outs])

    def frame(self, n):
        return Frame(self, int(n))

    def at_radius(self, r0):
        if not self.r[0] <= r0 <= self.r[-1]:
            raise Missing(f'r = {r0:g} outside of the grid')
        return int(np.argmin(np.abs(self.r - r0)))

    @cached_property
    def marker(self):
        """
        Variable that separates disk and corona. A tracer that is not advected keeps rho q in every
        cell or leaves the range from 0 to 1, which is checked in a sample of the outputs.
        """
        first, last = self.frame(self.outs[0]), self.frame(self.outs[-1])
        sample = self.outs[np.linspace(0, self.outs.size - 1, min(20, self.outs.size)).astype(int)]
        inside = lambda q: bool(np.all((q > -1e-3) & (q < 1.0 + 1e-3)))
        if 'tr1' in first.names and all(inside(self.frame(n)['tr1']) for n in sample):
            a, b = first['rho'] * first['tr1'], last['rho'] * last['tr1']
            disk = first['tr1'] > 0.5
            if disk.any() and np.median(np.abs(b[disk] / a[disk] - 1.0)) > 1e-9:
                return 'tr1'
        if 'diskfrac' in first.names:
            return 'diskfrac'
        return None

    def disk(self, F):
        if self.marker is None:
            raise Missing('no advected tracer and no classifier in the output')
        return F[self.marker] > DISK_MIN

    # -------------------------------------------------------------- series

    @cached_property
    def series(self):
        """Time series of all reducers, only new outputs or changed reducers are computed."""
        file, old = self.path / CACHE, {}
        if file.exists() and not self.rebuild:
            with np.load(file) as Z:
                old = {k: Z[k] for k in Z.files}
        known = {(int(n), float(t), float(s)): k for k, (n, t, s) in
                 enumerate(zip(old['outs'], old['t'], old['stamp']))} if old else {}
        rows = np.array([known.get(key, -1) for key in zip(self.outs.tolist(), self.t.tolist(), self.stamp.tolist())])

        out, self.reasons, todo = {}, {}, []
        for func in REDUCERS:
            tag = hashlib.md5((inspect.getsource(func) + str(self.marker) + str(DISK_MIN)).encode()).hexdigest()
            keys = [k for k in old if k.startswith(f'{tag}:')]
            try:
                probe = func(self.frame(self.outs[-1]), self)
            except Missing as err:
                self.reasons[func.__name__] = str(err)
                continue
            for key, val in probe.items():
                kind = float if np.ndim(val) == 0 else np.float32
                out[key] = np.empty((self.outs.size,) + np.shape(val), dtype=kind)
                if keys:
                    out[key][rows >= 0] = old[f'{tag}:{key}'][rows[rows >= 0]]
            todo.append((func, tag, list(probe), np.nonzero(rows < 0)[0] if keys else np.arange(self.outs.size)))

        need = sorted(set().union(*[set(idx.tolist()) for *_, idx in todo]))
        wanted = [(func, set(idx.tolist())) for func, _, _, idx in todo]
        for count, i in enumerate(need, 1):
            F = self.frame(self.outs[i])
            for func, idx in wanted:
                if i in idx:
                    for key, val in func(F, self).items():
                        out[key][i] = val
            if count % 1000 == 0:
                print(f'{self.label}: reduced {count} of {len(need)} outputs', file=sys.stderr)

        if self.save and need and self.tmax is None:
            np.savez(file, outs=self.outs, t=self.t, stamp=self.stamp,
                     **{f'{tag}:{key}': out[key] for _, tag, keys, _ in todo for key in keys})
        return out

    def raw(self, key):
        if key not in self.series:
            raise Missing('; '.join(sorted(set(self.reasons.values()))) or f'no series {key}')
        return self.series[key]

    @cached_property
    def edges(self):
        span = self.t[-1] - self.t[0]
        dt = max(np.diff(self.t).max(), min(DT_UNIFORM, span / 100.0))
        return np.linspace(self.t[0], self.t[-1], max(int(span / dt * (1.0 + 1e-6)), 2) + 1)

    @property
    def dt(self):
        return self.edges[1] - self.edges[0]

    @property
    def tu(self):
        return 0.5 * (self.edges[1:] + self.edges[:-1])

    def binned(self, t, cumulative):
        """Mean rates between the edges from a cumulative integral, exact for any cadence."""
        k = np.clip(np.searchsorted(t, self.edges, side='right') - 1, 0, t.size - 2)
        w = np.clip((self.edges - t[k]) / (t[k + 1] - t[k]), 0.0, 1.0)
        w = w.reshape((-1,) + (1,) * (cumulative.ndim - 1))
        return np.diff(cumulative[k] * (1.0 - w) + cumulative[k + 1] * w, axis=0) / self.dt

    def uniform(self, key):
        """Time means in the bins, gaps in a series only affect the bins they fill by more than half."""
        x = np.asarray(self.raw(key), dtype=float)
        h = np.diff(self.t).reshape((-1,) + (1,) * (x.ndim - 1))
        total = lambda y: self.binned(self.t, np.concatenate([np.zeros_like(x[:1]), np.cumsum(h * y, axis=0)]))
        y = 0.5 * (x[1:] + x[:-1])
        valid = np.isfinite(y)
        if valid.all():
            return total(y)
        share = total(valid.astype(float))
        return np.where(share > 0.5, total(np.where(valid, y, 0.0)) / np.maximum(share, 0.5), np.nan)

    # -------------------------------------------------------------- budget

    @cached_property
    def budget(self):
        """Cumulative terms of budget.out for the full sphere, on their own times."""
        file = self.path / 'budget.out'
        if not file.exists():
            raise Missing('no budget.out')
        keep = []
        for line in file.read_text().splitlines():
            try:
                row = [float(v) for v in line.split()]
            except ValueError:
                continue
            if len(row) != 2 + len(BUDGET):
                continue
            while keep and keep[-1][1] > row[0] * (1.0 + 1e-9) + 1e-9:
                keep.pop()
            keep.append(row)
        keep = np.array([row for row in keep if row[1] > row[0]])
        if keep.size == 0 or keep[0, 0] > self.t[0] + 1e-6 or keep[-1, 1] < self.t[-1] * (1.0 - 1e-9) \
                or np.any(np.abs(keep[1:, 0] - keep[:-1, 1]) > 1e-6 * keep[1:, 0]):
            raise Missing('budget.out does not cover the whole run')
        total = np.vstack([np.zeros(len(BUDGET)), np.cumsum(keep[:, 2:], axis=0)]) * self.hemi * 2.0 * np.pi
        return np.append(keep[0, 0], keep[:, 1]), dict(zip(BUDGET, total.T))

    @property
    def has_budget(self):
        try:
            return self.budget is not None
        except Missing:
            return False

    def budget_rate(self, key):
        t, terms = self.budget
        return self.binned(t, terms[key])

    def budget_sum(self, key, t0, t1):
        t, terms = self.budget
        return np.interp(t1, t, terms[key]) - np.interp(t0, t, terms[key])

    @cached_property
    def mdot(self):
        return self.budget_rate('M_in') if self.exact else -self.uniform('mdot')[:, 0]

    @cached_property
    def lum(self):
        return self.budget_rate('R_out') if self.exact else self.uniform('lum')[:, -1]

    # -------------------------------------------------------------- steady state

    def globals(self):
        out = {}
        for name, get in (('disk mass', lambda: self.uniform('M_d')), ('radiation energy', lambda: self.uniform('E_rad')),
                          ('accretion rate', lambda: self.mdot), ('luminosity', lambda: self.lum)):
            try:
                out[name] = get()
            except Missing:
                pass
        return out

    @cached_property
    def relaxation(self):
        """Relaxation time of every global quantity, nan if it is not shown, None if the run is too short."""
        return {name: relaxation_time(self.tu, X, self.dt) for name, X in self.globals().items()}

    @cached_property
    def window(self):
        """Start of the averages, whether it is a steady state, and why."""
        if self.steady_set is not None:
            if self.steady_set >= self.t[-1] - 4 * self.dt:
                sys.exit(f'{self.label}: --steady {self.steady_set:g} leaves no data, the run ends at {self.t[-1]:g}')
            return self.steady_set, None, 'start set by hand'
        last = self.tu[-max(int(round(REF_FRAC * self.tu.size)), min(4, self.tu.size))] - 0.5 * self.dt
        times = list(self.relaxation.values())
        if not times or any(v is None for v in times):
            return last, False, 'run too short to judge'
        if not np.all(np.isfinite(times)):
            late = ', '.join(k for k, v in self.relaxation.items() if not np.isfinite(v))
            return last, False, f'not relaxed: {late}'
        return max(times), True, 'all quantities relaxed'

    @property
    def sel(self):
        return self.tu >= self.window[0]

    def mean(self, X):
        return mean_se(np.asarray(X)[self.sel], self.dt)

    @cached_property
    def dense(self):
        """Evenly spaced outputs of the averaging window, the fine end of it or all at the coarsest cadence."""
        idx = np.nonzero(self.t >= self.window[0])[0]
        h = np.diff(self.t[idx])
        if h.size < 63:
            raise Missing('fewer than 64 outputs in the averaging window')
        uneven = np.nonzero(np.abs(h / np.median(h[-50:]) - 1.0) > 0.1)[0]
        fine = idx[uneven[-1] + 1:] if uneven.size else idx
        if self.t[fine[-1]] - self.t[fine[0]] < 2.0 * WELCH_TSEG and uneven.size:
            t, step = self.t[idx], h.max()
            grid = np.arange(t[-1], t[0] - 0.05 * step, -step)[::-1]
            near = np.abs(t[:, None] - grid).argmin(axis=0)
            if np.all(np.abs(t[near] - grid) < 0.05 * step):
                fine = idx[near]
        idx = fine
        if idx.size < 64:
            raise Missing('fewer than 64 evenly spaced outputs in the averaging window')
        return idx, (self.t[idx[-1]] - self.t[idx[0]]) / (idx.size - 1)

    @cached_property
    def wave(self):
        return wave_analysis(self)

    @cached_property
    def maps(self):
        """Mean density and gas temperature over the averaging window."""
        outs = self.outs[self.t >= self.window[0]]
        outs = outs[np.unique(np.linspace(0, outs.size - 1, N_MAPS).astype(int))]
        rho = temp = 0.0
        for n in outs:
            F = self.frame(n)
            rho, temp = rho + F['rho'] / outs.size, temp + self.K_T * F['prs'] / F['rho'] / outs.size
        return rho, temp


# ------------------------------------------------------------------ statistics

def mean_se(X, dt):
    """Mean and standard error from blocks longer than the correlation time."""
    X = np.asarray(X, dtype=float)
    size = min(max(int(round(BLOCK / dt)), 1), max(X.shape[0] // 4, 1))
    nb = X.shape[0] // size
    if nb < 2:
        return X.mean(axis=0), np.full(X.shape[1:], np.nan)[()]
    blocks = X[:nb * size].reshape((nb, size) + X.shape[1:]).mean(axis=1)
    return X.mean(axis=0), blocks.std(axis=0, ddof=1) / np.sqrt(nb)


def window_means(t, X, n):
    cs = np.cumsum(np.concatenate([np.zeros((1,) + X.shape[1:]), X]), axis=0)
    return 0.5 * (t[n - 1:] + t[:t.size - n + 1]), (cs[n:] - cs[:-n]) / n


def relaxation_time(t, X, dt):
    """Earliest window centre after which all window means agree with the end of the run."""
    n_ref, n = int(round(REF_FRAC * t.size)), int(round(W_WINDOW / dt))
    if n < 2 or n_ref < 8 or t.size < n_ref + 2 * n:
        return None
    tc, m = window_means(t, X, n)
    ref, se = mean_se(X[-n_ref:], dt)
    judged = tc + 0.5 * W_WINDOW <= t[-n_ref]
    tc, dist = tc[judged], np.abs(m[judged] - ref)
    for limit in (Z_CRIT * se * np.sqrt(1.0 + n_ref / n), TOL_RELAX * abs(ref)):
        bad = np.nonzero(dist >= limit)[0]
        if bad.size == 0:
            return tc[0]
        if bad[-1] < tc.size - 1:
            return tc[bad[-1] + 1]
    return np.nan


def drift(t, X):
    """Relative slope per 1e4 t_g of block means, with its error."""
    dt = t[1] - t[0]
    size = max(int(round(BLOCK / dt)), 1)
    nb = X.size // size
    x = t[:nb * size].reshape(nb, size).mean(axis=1) / 1e4
    y = X[:nb * size].reshape(nb, size).mean(axis=1) / X.mean()
    x = x - x.mean()
    b = np.sum(x * y) / np.sum(x * x)
    return b, np.sqrt(np.sum((y - y.mean() - b * x)**2) / (nb - 2) / np.sum(x * x))


def wave_analysis(run):
    """Spectrum of the surface density waves and their phase speed."""
    from scipy import signal
    idx, dt = run.dense
    sig = np.asarray(run.raw('sigma')[idx], dtype=float)
    d, r, n = sig / sig.mean(axis=0) - 1.0, run.r, idx.size
    w = (r >= R_WAVE[0]) & (r <= R_WAVE[1])
    if w.sum() < 4:
        raise Missing('grid does not cover the wave region')

    nper = min(max(min(int(2 * n / (WELCH_SEG + 1)), int(round(WELCH_TSEG / dt))), 16), n)
    kw = dict(fs=1.0 / dt, nperseg=nper, noverlap=nper // 2, detrend='linear', axis=0)
    f, P = signal.welch(d, **kw)
    spec = (P[1:, w] / P[1:, w].sum(axis=0)).mean(axis=1)
    f = f[1:]
    out = dict(t=run.t[idx], delta=d, rms=np.sqrt(np.mean(d**2, axis=0)), f=f, spec=spec, dt=dt,
               segments=n // nper, period=None, speed=None)

    k = int(np.argmax(spec))
    near = (f >= f[k] / 3.0) & (f <= 3.0 * f[k])
    if k < 2 or k > f.size - 2:
        out['why'] = 'spectrum has no peak inside the resolved range'
        return out
    if spec[k] < PEAK_MIN * np.median(spec[near]):
        out['why'] = 'no clear peak in the spectrum'
        return out
    y = np.log(spec[k - 1:k + 2])
    den = y[0] - 2.0 * y[1] + y[2]
    f0 = f[k] + (np.clip(0.5 * (y[0] - y[2]) / den, -0.5, 0.5) if den != 0 else 0.0) * f[0]
    out.update(period=1.0 / f0, period_err=0.5 * f[0] / f0**2)

    if out['segments'] < 2 or not r[0] <= R_PHASE[0] <= r[-1]:
        out['why_speed'] = 'fewer than two independent segments'
        return out
    i0 = run.at_radius(R_PHASE[0])
    _, cross = signal.csd(d[:, [i0]], d, **kw)
    _, coh = signal.coherence(d[:, [i0]], d, **kw)
    lag, coh = -np.angle(cross[k + 1]), np.clip(coh[k + 1], 1e-9, 1.0)
    phase = np.concatenate([np.unwrap(lag[:i0 + 1][::-1])[::-1][:-1], np.unwrap(lag[i0:])]) - lag[i0]
    good = w & (coh >= 1.0 - 0.05**(1.0 / (out['segments'] - 1))) & (P[k + 1] >= 0.3 * P[1:].max(axis=0))
    bad = np.nonzero(~good)[0]
    lo, hi = bad[bad < i0].max(initial=-1) + 1, bad[bad >= i0].min(initial=r.size)
    good[:] = False
    good[lo:hi] = True
    out.update(delay=np.where(good, phase / (2.0 * np.pi * f0), np.nan))

    m = good & (r >= R_PHASE[0]) & (r <= R_PHASE[1])
    if m.sum() < 4:
        out['why_speed'] = 'waves not coherent over enough radii'
        return out
    x = r[m] - r[m].mean()
    s = np.sqrt((1.0 - coh[m]) / (2.0 * out['segments'] * coh[m]))
    b = np.sum(x * phase[m]) / np.sum(x * x)
    res = phase[m] - phase[m].mean() - b * x
    eb = max(np.sqrt(np.sum(res**2) / (m.sum() - 2) / np.sum(x * x)), np.sqrt(1.0 / np.sum(x**2 / np.maximum(s, 1e-6)**2)))
    out.update(speed=2.0 * np.pi * f0 / b, speed_err=2.0 * np.pi * f0 / b**2 * eb)
    return out


# ------------------------------------------------------------------ reducers

@reducer
def reduce_mass(F, run):
    rho, flux = F['rho'], F['rho'] * F['vx1'] * run.r[:, None]**2 * run.dom
    floor = rho <= 1.001 * run.par.get('DFLOOR', 0.0)
    return dict(M=np.sum(rho * run.dv), mdot=flux.sum(axis=1), floor_cells=floor.mean(),
                sigma=run.hemi * np.sum(rho * run.dth, axis=1) * run.r, rho_mid=rho[:, run.mid], vr_mid=F['vx1'][:, run.mid])


@reducer
def reduce_energy(F, run):
    v2 = F['vx1']**2 + F['vx2']**2 + F['vx3']**2
    return dict(E_th=np.sum(F['prs'] * run.dv) / (GAMMA - 1.0), E_kin=np.sum(0.5 * F['rho'] * v2 * run.dv),
                Tg_mid=run.K_T * F['prs'][:, run.mid] / F['rho'][:, run.mid])


@reducer
def reduce_radiation(F, run):
    return dict(E_rad=np.sum(F['enr'] * run.dv), lum=run.r**2 * np.sum(F['fr1'] * run.dom, axis=1),
                Tr_mid=(np.clip(F['enr'][:, run.mid], 0.0, None) / run.a_rad)**0.25)


@reducer
def reduce_heating(F, run):
    j, r = run.mid, run.r
    heat = F['nu'][:, j] * (r * np.gradient(F['vx3'][:, j] / r, r))**2
    Tg = run.K_T * F['prs'][:, j] / F['rho'][:, j]
    return dict(heat_mid=heat, cool_mid=F['rho'][:, j] * F['kappa_abs'][:, j] * (run.a_rad * Tg**4 - F['enr'][:, j]))


@reducer
def reduce_disk(F, run):
    disk = run.disk(F)
    w = F['rho'] * run.dth * disk
    total = w.sum(axis=1)
    hr = np.sqrt(np.sum(w * run.cot**2, axis=1) / np.where(total > 0, total, np.nan))
    return dict(M_d=np.sum(F['rho'] * run.dv * disk), hr=hr)


@reducer
def reduce_angles(F, run):
    k = [int(np.argmin(np.abs(run.r - r0))) for r0 in R_ANGLE]
    rho = F['rho'][k]
    return dict(a_rho=rho, a_flux=rho * F['vx1'][k], a_temp=run.K_T * F['prs'][k] / rho)


@reducer
def reduce_tracer(F, run):
    if run.marker != 'tr1':
        raise Missing('no advected tracer in the output')
    q, m = F['tr1'], F['rho'] * run.dv
    disk = run.disk(F)
    mean = lambda w: np.sum(q * m * w) / np.sum(m * w) if w.any() else np.nan
    return dict(q_mid=q[:, run.mid], q_disk=mean(disk), q_corona=mean(~disk), q_min=q.min(), q_max=q.max())


# ------------------------------------------------------------------ diagnostics

@diagnostic('Setup')
def setup_rows(run):
    yield 'grid', f'{run.shape[0]} x {run.shape[1]}', None, ''
    yield 'radial range', f'{tidy(run.re[0])} to {tidy(run.re[-1])}', None, 'r_g'
    yield 'polar range', f'{tidy(np.degrees(run.the[0]))} to {tidy(np.degrees(run.the[-1]))}', None, 'deg'
    for name in ('RECONSTRUCTION', 'TIME_STEPPING', 'LIMITER'):
        if name in run.defs:
            yield name.lower().replace('_', ' '), run.defs[name].split()[0], None, ''
    for key in (('Time', 'CFL'), ('Solver', 'Solver'), ('Solver', 'RadSolver')):
        if key in run.ini:
            yield key[1], run.ini[key].split()[0], None, ''
    for name, value in run.par.items():
        yield name, f'{value:g}', None, ''


@diagnostic('Data')
def data_rows(run):
    h = np.diff(run.t)
    yield 'outputs', f'{run.t.size}' + (f', {run.dropped} incomplete' if run.dropped else ''), None, ''
    yield 'time range', f'{run.t[0]:.0f} to {run.t[-1]:.0f}', None, 't_g'
    lo, hi = np.percentile(h, [5, 95])
    yield 'output cadence', f'{lo:.3g} to {hi:.3g}' if hi > 1.1 * lo else f'{h.mean():.3g}', None, 't_g'
    yield 'disk defined by', {'tr1': 'tracer', 'diskfrac': 'classifier', None: 'nothing'}[run.marker], None, ''
    yield 'rates taken from', 'face fluxes' if run.exact else 'cell centers', None, ''


@diagnostic('Steady State')
def steady_rows(run):
    start, steady, why = run.window
    yield 'steady', {True: 'yes', False: 'NO', None: 'not judged'}[steady], None, ''
    yield 'reason', why, None, ''
    yield 'averages start at', start, None, 't_g'
    for name, value in run.relaxation.items():
        if value is not None:
            yield f'relaxation, {name}', value if np.isfinite(value) else 'not shown', None, 't_g' if np.isfinite(value) else ''
    if run.sel.sum() * run.dt < 5.0 * BLOCK:
        yield 'drift', Missing('averaging window too short'), None, ''
        return
    for name, X in run.globals().items():
        yield (f'drift per 1e4 t_g, {name}', *(100.0 * v for v in drift(run.tu[run.sel], X[run.sel])), 'percent')


@diagnostic('Accretion')
def accretion_rows(run):
    m, em = run.mean(run.mdot)
    yield 'accretion rate', m * run.to_medd, em * run.to_medd, 'Mdot_Edd'
    yield 'accretion rate, physical', m * run.to_msun_yr, em * run.to_msun_yr, 'Msun/yr'
    try:
        L, eL = run.mean(run.lum)
        yield 'luminosity', L * run.to_ledd, eL * run.to_ledd, 'L_Edd'
        if m > 0:
            yield 'efficiency', L / m, abs(L / m) * np.hypot(eL / L, em / m), ''
        else:
            yield 'efficiency', Missing('no net accretion'), None, ''
    except Missing as err:
        yield 'luminosity', err, None, ''
    lo, med, hi = equilibrium(run)
    yield 'inflow equilibrium radius', med, 0.5 * (hi - lo), 'r_g'
    yield 'viscous radius', (2.0 * run.parameter('BETAV') * run.parameter('EPS')**2 * run.t[-1] / 3.0)**(2.0 / 3.0), None, 'r_g'
    ratio, err = effective_alpha(run)
    for r0 in R_TABLE:
        yield f'alpha_eff / alpha at {r0:g}', *pick(run, r0, ratio, err), ''


@diagnostic('Energy')
def energy_rows(run):
    for name, key in (('viscous heating', 'Q_visc'), ('gas energy to radiation', 'Q_rad'),
                      ('radiation into the hole', 'R_in'), ('heating by density floor', 'E_dfloor'),
                      ('heating by temperature floor', 'E_tfloor')):
        X, e = run.mean(run.budget_rate(key))
        yield name, X * run.to_ledd, e * run.to_ledd, 'L_Edd'


@diagnostic('Mass Budget')
def mass_rows(run):
    """Change of the total mass against the fluxes, in percent of the accreted mass."""
    M, span = run.raw('M'), run.t[-1] - run.t[0]
    step = 1e4 if span >= 1e4 else span
    if not run.exact:
        f = run.raw('mdot')[:, [0, -1]].astype(float)
        cum = np.vstack([np.zeros(2), np.cumsum(0.5 * np.diff(run.t)[:, None] * (f[1:] + f[:-1]), axis=0)])
    for t0 in run.t[0] + step * np.arange(int(span / step * (1.0 + 1e-6))):
        a, b = (int(np.argmin(np.abs(run.t - x))) for x in (t0, t0 + step))
        dM, span_name = M[b] - M[a], f'{t0:.0f} to {t0 + step:.0f}'
        if run.exact:
            acc, out, fl = (run.budget_sum(k, run.t[a], run.t[b]) for k in ('M_in', 'M_out', 'M_dfloor'))
            yield f'density floor, {span_name}', 100.0 * fl / abs(acc), None, 'percent'
            yield f'unexplained, {span_name}', 100.0 * (dM + acc + out - fl) / abs(acc), None, 'percent'
        else:
            inner, outer = cum[b] - cum[a]
            yield f'floor and flux error, {span_name}', 100.0 * (dM - inner + outer) / abs(inner), None, 'percent'


@diagnostic('Structure')
def structure_rows(run):
    yield 'total mass', *run.mean(run.uniform('M')), 'code'
    for name, key, unit in (('surface density', 'sigma', 'code'), ('H/R', 'hr', ''), ('gas temperature', 'Tg_mid', 'K'),
                            ('radiation temperature', 'Tr_mid', 'K')):
        for r0 in R_TABLE:
            try:
                yield f'{name} at {r0:g}', *pick(run, r0, *run.mean(run.uniform(key))), unit
                if key == 'hr':
                    yield f'cells per H at {r0:g}', pick(run, r0, run.mean(run.uniform(key))[0])[0] / run.dth[run.mid], None, ''
            except Missing as err:
                yield f'{name} at {r0:g}', err, None, unit
    for r0 in R_TABLE:
        yield f'heating / cooling at {r0:g}', heating_ratio(run)[run.at_radius(r0)], None, ''


@diagnostic('Tracer')
def tracer_rows(run):
    yield 'mean in disk', *run.mean(run.uniform('q_disk')), ''
    yield 'mean in corona', *run.mean(run.uniform('q_corona')), ''
    yield 'lowest in the midplane', float(run.raw('q_mid')[run.t >= run.window[0]].min()) + 0.0, None, ''
    lo, hi = run.raw('q_min').min(), run.raw('q_max').max()
    ok = lo > -1e-6 and hi < 1.0 + 1e-6
    yield 'range over the run', 'within 0 and 1' if ok else f'OUTSIDE 0 and 1: {lo:.3g} to {hi:.3g}', None, ''


@diagnostic('Oscillation')
def wave_rows(run):
    W = run.wave
    if W['period'] is None:
        yield 'period', Missing(W['why']), None, ''
        return
    yield 'period', W['period'], W['period_err'], 't_g'
    yield 'period, physical', W['period'] * run.tg / DAY, W['period_err'] * run.tg / DAY, 'days'
    if W['speed'] is None:
        yield 'phase speed', Missing(W['why_speed']), None, ''
    else:
        yield 'phase speed', W['speed'], W['speed_err'], 'c'
    yield 'rms amplitude at 10', W['rms'][run.at_radius(10.0)], None, ''


def pick(run, r0, *arrays):
    run.at_radius(r0)
    out = [float(np.interp(r0, run.r, a)) for a in arrays]
    if not np.isfinite(out[0]):
        raise Missing(f'no disk at r = {r0:g}')
    return out


def equilibrium(run):
    """Largest radius with a constant mean accretion rate, as 16, 50 and 84 percentile."""
    r, n = run.r, int(round(W_WINDOW / run.dt))
    X = -run.uniform('mdot')[run.sel]
    if n < 1 or X.shape[0] < n + 1:
        return (np.nan,) * 3
    _, m = window_means(run.tu[run.sel], X, n)
    kernel = np.ones(5) / 5.0
    inner = (r > r[0]) & (r < R_ISCO)
    pad = np.pad(m, ((0, 0), (2, 2)), mode='edge')
    smooth = np.apply_along_axis(np.convolve, 1, pad, kernel, mode='valid')
    ok = np.abs(smooth / m[:, inner].mean(axis=1)[:, None] - 1.0) < TOL_EQ
    ok[:, r < R_ISCO] = ok[:, -2:] = True
    last = np.logical_and.accumulate(ok, axis=1).sum(axis=1) - 1
    return tuple(np.percentile(r[last], [16, 50, 84]))


def effective_alpha(run):
    m, em = run.mean(run.mdot)
    s, es = run.mean(run.uniform('sigma'))
    if m <= 0:
        raise Missing('no net accretion')
    w = np.where(run.r > R_ISCO + 0.5, 1.0 - np.sqrt(R_ISCO / np.maximum(run.r, R_ISCO)), np.nan)
    nu = 2.0 / 3.0 * run.parameter('BETAV') * run.parameter('EPS')**2 * np.sqrt(run.r)
    ratio = m * w / (3.0 * np.pi * s * nu)
    return ratio, ratio * np.hypot(em / m, es / s)


def heating_ratio(run):
    s = run.t >= run.window[0]
    heat, cool = run.raw('heat_mid')[s], run.raw('cool_mid')[s]
    ratio = np.where((heat > 0) & (cool > 0), heat / np.where(cool > 0, cool, 1.0), np.nan)
    enough = np.mean(np.isfinite(ratio), axis=0) > 0.5
    out = np.full(run.r.size, np.nan)
    out[enough] = np.nanmedian(ratio[:, enough], axis=0)
    return out


# ------------------------------------------------------------------ summary

def tidy(x):
    """Short text without rounding errors such as 1.8e-13 instead of 0."""
    return f'{round(float(x), 4) + 0.0:g}'


def number(x, digits=4):
    if x == round(x) and abs(x) < 1e6:
        return f'{x + 0.0:.0f}'
    if 1e-3 <= abs(x) < 1e6:
        return f'{x:#.{digits}g}' if abs(x) < 10**(digits - 1) else f'{x:.0f}'
    return f'{x:.{digits - 1}e}'


def cell(value, err, unit):
    if value is None:
        return '-'
    if isinstance(value, Missing):
        return f'not available: {value}'
    if isinstance(value, str):
        return f'{value} {unit}'.strip()
    if not np.isfinite(value):
        return 'not available'
    text = number(value)
    if err is not None and np.isfinite(err):
        if 1e-3 <= abs(value) < 1e4 and err > 1e-7 * abs(value):
            places = min(max(1 - int(np.floor(np.log10(err))), 0), 8)
            text = f'{value:.{places}f} +- {err:.{places}f}'
        else:
            text = f'{value:.3e} +- {err:.1e}'
    return f'{text} {unit}'.strip()


def collect(run):
    out = []
    for title, func in DIAGNOSTICS:
        rows = {}
        try:
            for name, value, err, unit in func(run):
                rows[name] = cell(value, err, unit)
        except Missing as err:
            rows['not available' if not rows else 'rest not available'] = str(err)
        except Exception as err:
            rows['FAILED'] = f'{type(err).__name__}: {err}'
        out.append((title, rows))
    return out


def summary(runs):
    tables = [collect(run) for run in runs]
    names = [name for table in tables for _, rows in table for name in rows]
    w = max(map(len, names)) + 3
    cols = [max(len(run.label), *(len(v) for _, rows in table for v in rows.values())) + 3 for run, table in zip(runs, tables)]
    marked = False
    lines = [' ' * (w + 2) + ''.join(f'{run.label:<{c}}' for run, c in zip(runs, cols)).rstrip()]
    for section in zip(*tables):
        rows = list(dict.fromkeys(name for _, r in section for name in r))
        lines += ['', section[0][0]]
        for name in rows:
            values = [r.get(name, '-') for _, r in section]
            differ = section[0][0] == 'Setup' and len(set(values)) > 1
            marked |= differ
            lines.append(('* ' if differ else '  ') + f'{name:<{w}}' + ''.join(f'{v:<{c}}' for v, c in zip(values, cols)).rstrip())
    if marked:
        lines += ['', '* setup differs between the runs']
    return '\n'.join(lines) + '\n'


# ------------------------------------------------------------------ plots

FAINT = (dict(lw=0.9, alpha=0.6), dict(lw=0.9, alpha=0.3))    # companion curves
COLORS = ('steelblue', 'firebrick', 'olivedrab', 'goldenrod', 'rebeccapurple', 'dimgray')


def style():
    import matplotlib as mpl
    mpl.use('Agg')
    mpl.rcParams.update({
        'font.size': 10, 'axes.labelsize': 10, 'axes.titlesize': 10, 'xtick.labelsize': 9, 'ytick.labelsize': 9,
        'legend.fontsize': 9, 'legend.frameon': False, 'lines.linewidth': 1.2, 'savefig.dpi': 200,
        'xtick.minor.visible': True, 'ytick.minor.visible': True, 'axes.formatter.limits': (-4, 6),
        'axes.formatter.use_mathtext': True, 'axes.formatter.useoffset': False})


def plain(v, pos=None):
    return f'{v:.10g}'


def log_axis(axis, lo, hi):
    """Decimal ticks on short log axes, powers of ten on long ones."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
    decades = np.log10(hi / lo)
    small = lo >= 1e-3 and hi < 1e5
    for steps in ((1, 2, 3, 4, 6), (1, 2, 5), (1, 3), (1,)) if small or decades < 1.2 else ((1,),):
        ticks = [m * 10.0**k for k in range(int(np.floor(np.log10(lo))), int(np.ceil(np.log10(hi))) + 1) for m in steps]
        ticks = [v for v in ticks if lo * 0.999 <= v <= hi * 1.001]
        if len(ticks) <= 7:
            break
    if len(steps) == 1:
        ticks = ticks[::int(np.ceil(len(ticks) / 7))]
    if len(ticks) < 2 and decades < 1:
        ticks = [float(f'{v:.2g}') for v in np.linspace(lo, hi, 4)[1:3]]
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FuncFormatter(plain if small else lambda v, p: scientific(v)))
    axis.set_minor_formatter(NullFormatter())


def scientific(v):
    e = int(np.floor(np.log10(v) + 1e-9))
    m = v / 10.0**e
    return rf'$10^{{{e}}}$' if abs(m - 1) < 1e-6 else rf'${m:.2g}\times 10^{{{e}}}$'


def round_ticks(fig):
    """Steps of 1, 2 or 5 on all linear axes, without 2.5 and 7.5."""
    from matplotlib.ticker import AutoLocator, MaxNLocator
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            if type(axis.get_major_locator()) is AutoLocator:
                axis.set_major_locator(MaxNLocator('auto', steps=[1, 2, 5, 10]))


def limits(ax, curves, log=False, zero=False):
    """Axis limits, on linear axes from the central 98 percent of all curves, so spikes do not hide the rest."""
    y = np.concatenate([np.ravel(c)[np.isfinite(np.ravel(c))] for c in curves]) if curves else np.array([])
    y = y[y > 0] if log else y
    if y.size == 0:
        return
    lo, hi = (y.min(), y.max()) if log else np.percentile(y, [1, 99])
    if log:
        lo, hi = lo / 1.4, hi * 1.4
        ax.set_yscale('log')
        ax.set_ylim(lo, hi)
        log_axis(ax.yaxis, lo, hi)
        return
    if zero:
        lo, hi = min(lo, 0.0), max(hi, 0.0)
        hi = 1.0 if lo == hi else hi
    pad = 0.1 * (hi - lo) if hi - lo > 1e-9 * abs(hi) else max(0.1 * abs(hi), 1e-12)
    ax.set_ylim(lo - pad * (not zero or lo < 0), hi + pad * (not zero or hi > 0))


def panel(ax, runs, get, title, unit='', log=False, zero=False, extra=(), name=None, ref=None, steady=False):
    """
    One quantity for all runs, get(run) gives x and y, extra adds thin and fainter companions. With
    steady, the axis fits the averaging window with room above it, and the start may leave the panel.
    """
    ax.set_title(title, loc='left')
    ax.set_ylabel(unit)
    curves, reasons = [], []
    for run, color in zip(runs, COLORS):
        try:
            x, y = get(run)
            ax.plot(x, y, color=color, alpha=0.8 if len(runs) > 1 else 1.0)
            late = y[(x >= run.window[0]) & np.isfinite(y)] if steady else y[:0]
            curves.append(np.append(late, 1.3 * late.max()) if late.size else y)
            for (_, func), faint in zip(extra, FAINT):
                x, y = func(run)
                ax.plot(x, y, color=color, **faint)
                curves.append(y)
        except Missing as err:
            reasons.append(str(err))
    if curves and ref is not None:
        ax.axhline(ref, color='k', lw=0.8, alpha=0.4, zorder=0)
        curves.append(np.full(max(map(len, curves)), ref))
    if curves:
        limits(ax, curves, log, zero)
        if extra:
            for label, faint in [(name, {})] + [(label, faint) for (label, _), faint in zip(extra, FAINT)]:
                ax.plot([], [], color='k', label=label, **faint)
            ax.legend(loc='lower right', bbox_to_anchor=(1.0, 1.0), ncol=3, borderpad=0.1, borderaxespad=0.1,
                      handlelength=1.6, columnspacing=1.0)
    else:
        unavailable(ax, reasons[0])
    return bool(curves)


def unavailable(ax, reason):
    ax.text(0.5, 0.5, f'not available\n{reason}', transform=ax.transAxes, ha='center', va='center', color='gray', wrap=True)
    ax.set_yticks([])


def time_axes(axs, runs, label=True):
    """Shared time axis, a thin line marks the start of the averages."""
    for ax in axs:
        ax.set_xlim(min(r.t[0] for r in runs), max(r.t[-1] for r in runs))
        for run, color in zip(runs, COLORS):
            ax.axvline(run.window[0], color=color, lw=0.8, alpha=0.5, zorder=0)
        ax.ticklabel_format(axis='x', style='plain')
        if label:
            ax.set_xlabel(r'$t\ /\ t_g$')


def radius_axes(axs, runs, rmin=None):
    lo, hi = rmin or min(r.re[0] for r in runs), max(r.re[-1] for r in runs)
    for ax in axs:
        ax.set_xscale('log')
        ax.set_xlim(lo, hi)
        log_axis(ax.xaxis, lo, hi)
        ax.set_xlabel(r'$r\ /\ r_g$')


def run_legend(fig, runs):
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=c, label=r.label) for r, c in zip(runs, COLORS)],
               loc='outside upper center', ncol=min(len(runs), 3))


def smooth(run, X, span=1000.0):
    n = max(int(round(span / run.dt)), 1)
    return window_means(run.tu, np.asarray(X), n) if X.size > 2 * n else (run.tu, X)


@figure('accretion', lambda n: (8.0, 7.5))
def plot_accretion(runs, fig):
    axs = fig.subplots(3, 1, sharex=True)
    panel(axs[0], runs, lambda r: (r.tu, r.mdot * r.to_medd), 'Accretion Rate', r'$\dot M\ /\ \dot M_\mathrm{Edd}$', zero=True, steady=True)
    panel(axs[1], runs, lambda r: (r.tu, r.lum * r.to_ledd), 'Luminosity', r'$L\ /\ L_\mathrm{Edd}$', zero=True, steady=True)

    def efficiency(run):
        t, m = smooth(run, run.mdot)
        L = smooth(run, run.lum)[1]
        return t, np.where(m > 0.05 * np.median(np.abs(m)), L / np.where(m > 0, m, 1.0), np.nan)
    panel(axs[2], runs, efficiency, 'Efficiency, Running Mean', r'$L\ /\ \dot M c^2$', zero=True, ref=1.0 / 16.0, steady=True)
    time_axes(axs, runs, label=False)
    axs[2].set_xlabel(r'$t\ /\ t_g$')


@figure('budget', lambda n: (10.0, 8.5))
def plot_budget(runs, fig):
    axs = fig.subplots(3, 2, sharex=True)
    mass = r'$M\ /\ \rho_0 r_g^3$'
    panel(axs[0, 0], runs, lambda r: (r.tu, r.uniform('M')), 'Total Mass', mass, log=True)
    panel(axs[0, 1], runs, lambda r: (r.tu, r.uniform('M_d')), 'Disk Mass', mass, log=True)

    def total(key, sign=1.0):
        return lambda r: (r.budget[0], sign * r.budget[1][key])
    panel(axs[1, 0], runs, lambda r: (r.edges, np.append(0.0, np.cumsum(r.mdot)) * r.dt), 'Accreted Mass', mass, zero=True)
    panel(axs[1, 1], runs, total('M_out', -1.0), 'Mass Supplied at the Outer Edge', mass, zero=True)
    panel(axs[2, 0], runs, total('M_dfloor'), 'Mass Added by the Floor', mass, zero=True)
    panel(axs[2, 1], runs, lambda r: (r.tu, 100.0 * r.uniform('floor_cells')), 'Cells at the Floor', 'percent', zero=True)
    time_axes(axs.flat, runs, label=False)
    for ax in axs[-1]:
        ax.set_xlabel(r'$t\ /\ t_g$')


@figure('profiles', lambda n: (10.0, 9.0))
def plot_profiles(runs, fig):
    axs = fig.subplots(3, 2)

    def steady_sigma(run):
        m = run.mean(run.mdot)[0]
        nu = 2.0 / 3.0 * run.parameter('BETAV') * run.parameter('EPS')**2 * np.sqrt(run.r)
        out = np.where(run.r > R_ISCO + 0.3, 1.0 - np.sqrt(R_ISCO / np.maximum(run.r, R_ISCO)), np.nan)
        return run.r, m * out / (3.0 * np.pi * nu)

    def profile(key, scale=1.0):
        return lambda run: (run.r, scale * run.mean(run.uniform(key))[0])

    panel(axs[0, 0], runs, profile('sigma'), 'Surface Density', r'$\Sigma\ /\ \rho_0 r_g$', log=True,
          name='run', extra=[('viscous disk', steady_sigma)])
    panel(axs[0, 1], runs, lambda r: (r.r, -r.mean(r.uniform('mdot'))[0] * r.to_medd), 'Accretion Rate',
          r'$\dot M\ /\ \dot M_\mathrm{Edd}$', zero=True)
    panel(axs[1, 0], runs, profile('hr'), 'Disk Thickness', r'$H/R$', zero=True)
    panel(axs[1, 1], runs, lambda r: (r.r, effective_alpha(r)[0]), 'Effective Viscosity',
          r'$\alpha_\mathrm{eff}\ /\ \alpha$', zero=True, ref=1.0)
    panel(axs[2, 0], runs, profile('Tg_mid'), 'Midplane Temperature', r'$T\ /\ \mathrm{K}$', log=True,
          name='gas', extra=[('radiation', profile('Tr_mid'))])
    panel(axs[2, 1], runs, lambda r: (r.r, np.where(r.r > 4.0, heating_ratio(r), np.nan)), 'Midplane Heating over Cooling',
          r'$q^+\ /\ \Lambda$', zero=True, ref=1.0)
    radius_axes(axs.flat, runs)


def symlog_axis(ax, curves, linear):
    """Logarithmic in both directions with a linear part around zero, ticks at powers of ten."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    y = np.concatenate([c[np.isfinite(c)] for c in curves])
    top, low = max(1.5 * y.max(), 2.0 * linear), min(1.5 * y.min(), -2.0 * linear)
    ax.set_yscale('symlog', linthresh=linear, linscale=0.5)
    ax.set_ylim(low, top)
    powers = [linear * 10.0**k for k in range(int(np.log10(max(top, -low) / linear) + 1e-9) + 1)]
    ticks = [v for v in [-v for v in powers[::-1]] + [0.0] + powers if low <= v <= top]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: plain(v).replace('-', '\N{MINUS SIGN}')))


@figure('angles', lambda n: (11.0, 10.5))
def plot_angles(runs, fig):
    """Mean profiles over the angle above the midplane, one dot per cell, on an axis stretched at the disk."""
    axs = fig.subplots(4, len(R_ANGLE), sharex=True, sharey='row')

    def profile(key, k, scale=lambda run: 1.0):
        def get(run):
            run.at_radius(R_ANGLE[k])
            y = scale(run) * run.mean(run.uniform(key)[:, k])[0]
            return np.abs(90.0 - np.degrees(run.th)), y
        return get

    def speed(k):
        def get(run):
            x, flux = profile('a_flux', k)(run)
            return x, flux / profile('a_rho', k)(run)[1]
        return get

    inflow = lambda k: profile('a_flux', k, lambda run: -4.0 * np.pi * run.r[run.at_radius(R_ANGLE[k])]**2 * run.to_medd)
    rows = (('Density', r'$\rho\ /\ \rho_0$', lambda k: profile('a_rho', k), dict(log=True)),
            ('Mass Inflow', r'$-4\pi r^2 \rho v_r\ /\ \dot M_\mathrm{Edd}$', inflow, {}),
            ('Radial Velocity', r'$v_r\ /\ c$', speed, dict(ref=0.0)),
            ('Gas Temperature', r'$T\ /\ \mathrm{K}$', lambda k: profile('a_temp', k), dict(log=True)))
    for row, (title, unit, get, kw) in zip(axs, rows):
        shown = [ax for k, ax in enumerate(row)
                 if panel(ax, runs, get(k), f'{title} at r = {R_ANGLE[k]:g}', unit if k == 0 else '', **kw)]
        lines = [line for ax in shown for line in ax.lines if len(line.get_ydata()) > 2]
        for line in lines:
            line.set(marker='.', ms=3.0)
        curves = [np.asarray(line.get_ydata()) for line in lines]
        if curves and title == 'Mass Inflow':
            symlog_axis(row[0], curves, 0.001)
        elif curves:
            limits(row[0], curves, kw.get('log', False))
    for ax in axs.flat:
        ax.set_xscale('function', functions=(lambda x: np.sqrt(np.maximum(x, 0.0)), np.square))
        ax.set_xlim(0.0, 90.0)
        ax.set_xticks([0, 1, 5, 15, 30, 60, 90])
        ax.set_xticks([2, 3, 4, 10, 20, 45, 75], minor=True)
    for ax in axs[-1]:
        ax.set_xlabel('angle above the midplane / deg')


def image_axes(ax, run, runs):
    if len(runs) > 1:
        ax.set_title(run.label, loc='left', color=COLORS[runs.index(run)])


def dark_start(name, skip=0.0, dim=1.0):
    """
    Color map with a dark but not black lower end, so that black is left for the hole. It skips the
    lowest part of the map, or dims the lowest quarter of a map that starts too bright.
    """
    from matplotlib import colormaps
    from matplotlib.colors import ListedColormap
    x = np.linspace(0.0, 1.0, 256)
    colors = colormaps[name](skip + (1.0 - skip) * x)
    colors[:, :3] *= np.minimum(dim + (1.0 - dim) * 4.0 * x, 1.0)[:, None]
    return ListedColormap(colors)


@figure('maps', lambda n: (10.0, 0.9 + 2.9 * n))
def plot_maps(runs, fig):
    from matplotlib.colors import LogNorm
    from matplotlib.patches import Circle
    axs = fig.subplots(len(runs), 2, squeeze=False, sharex=True, sharey=True)
    size = min(20.0, max(r.re[-1] for r in runs))
    norms = LogNorm(min(r.par.get('DFLOOR', 1e-7) for r in runs), 0.2), LogNorm(1e4, 1e12)
    cmaps = dark_start('YlGnBu_r', dim=0.7), dark_start('inferno', skip=0.1)
    images = []
    for row, run in zip(axs, runs):
        X, Z = run.re[:, None] * np.sin(run.the), run.re[:, None] * np.cos(run.the)
        for ax, field, norm, cmap in zip(row, run.maps, norms, cmaps):
            images.append(ax.pcolormesh(X, Z, field, norm=norm, cmap=cmap, rasterized=True))
            ax.add_patch(Circle((0.0, 0.0), run.re[0], color='k', lw=0))
            ax.set_aspect('equal')
            ax.set_xlim(0.0, size)
            ax.set_ylim(0.0 if all(r.hemi == 2 for r in runs) else -0.5 * size, 0.5 * size)
            image_axes(ax, run, runs)
        row[0].set_ylabel(r'$z\ /\ r_g$')
    for ax in axs[-1]:
        ax.set_xlabel(r'$R\ /\ r_g$')
    for k, label in enumerate((r'Mean Density $\rho\ /\ \rho_0$', r'Mean Gas Temperature $T\ /\ \mathrm{K}$')):
        fig.colorbar(images[k], ax=axs[:, k], location='bottom', label=label, aspect=35, pad=0.03)


@figure('tracer', lambda n: (9.0, 2.6 + 2.6 * n))
def plot_tracer(runs, fig):
    axs = fig.subplots(len(runs) + 1, 1, sharex=True)
    panel(axs[0], runs, lambda r: (r.tu, r.uniform('q_disk')), 'Mass Weighted Mean Tracer', r'$\langle q\rangle$',
          name='disk', extra=[('corona', lambda r: (r.tu, r.uniform('q_corona')))])
    axs[0].set_ylim(-0.03, 1.05)
    im = None
    for ax, run in zip(axs[1:], runs):
        try:
            q = run.uniform('q_mid')
            im = ax.pcolormesh(run.edges, run.re, q.T, vmin=0.0, vmax=1.0, cmap='viridis', rasterized=True)
            ax.set_yscale('log')
            ax.set_ylim(run.re[0], run.re[-1])
            log_axis(ax.yaxis, run.re[0], run.re[-1])
            ax.set_ylabel(r'$r\ /\ r_g$')
        except Missing as err:
            unavailable(ax, err)
        ax.set_title('Midplane Tracer' + (f', {run.label}' if len(runs) > 1 else ''), loc='left')
    time_axes(axs, runs, label=False)
    axs[-1].set_xlabel(r'$t\ /\ t_g$')
    if im is not None:
        fig.colorbar(im, ax=axs[1:], label=r'$q$', pad=0.01, aspect=30)


@figure('oscillation', lambda n: (10.0, 3.2 + 2.6 * n))
def plot_oscillation(runs, fig):
    from matplotlib.colors import TwoSlopeNorm
    grid = fig.add_gridspec(len(runs) + 1, 3, height_ratios=[1.0] * (len(runs) + 1))
    axs = [fig.add_subplot(grid[0, k]) for k in range(3)]

    def get(x, y, shift=lambda W: slice(None)):
        def inner(run):
            W = run.wave
            if y not in W:
                raise Missing(W.get('why', W.get('why_speed', 'no phases')))
            return (W['f'] * 1e3 if x == 'f' else run.r), W[y]
        return inner
    if panel(axs[0], runs, get('f', 'spec'), 'Surface Density Spectrum', 'power', zero=True):
        axs[0].set_ylim(0.0, 1.08 * max(ln.get_ydata().max() for ln in axs[0].lines))
        axs[0].set_xlim(0.0, 12.0)
        axs[0].set_xticks(range(0, 13, 2))
    axs[0].set_xlabel(r'$f\ /\ 10^{-3}\,t_g^{-1}$')
    panel(axs[1], runs, get('r', 'rms'), 'Wave Amplitude', 'rms', zero=True)
    panel(axs[2], runs, get('r', 'delay'), 'Arrival Time', r'$\Delta t\ /\ t_g$')
    radius_axes(axs[1:], runs)

    maps, spread = [], []
    for k, run in enumerate(runs):
        ax = fig.add_subplot(grid[k + 1, :])
        try:
            W = run.wave
            last = W['t'] >= W['t'][-1] - 3000.0
            w = (run.r >= R_ISCO - 2.0) & (run.r <= R_WAVE[1])
            spread.append(np.percentile(np.abs(W['delta'][last][:, w]), 98))
            maps.append((ax, W['t'][last], run.r, W['delta'][last]))
        except Missing as err:
            unavailable(ax, err)
            ax.set_xticks([])
        ax.set_title('Surface Density Waves' + (f', {run.label}' if len(runs) > 1 else ''), loc='left')
    for ax, t, r, d in maps:
        im = ax.pcolormesh(t, r, d.T, norm=TwoSlopeNorm(0.0, -max(spread), max(spread)), cmap='RdBu_r',
                           shading='nearest', rasterized=True)
        ax.set_yscale('log')
        ax.set_ylim(r[0], r[-1])
        log_axis(ax.yaxis, r[0], r[-1])
        ax.set_ylabel(r'$r\ /\ r_g$')
        ax.set_xlabel(r'$t\ /\ t_g$')
        ax.ticklabel_format(axis='x', style='plain', useOffset=False)
        fig.colorbar(im, ax=ax, label=r'$\Sigma/\langle\Sigma\rangle - 1$', pad=0.01, extend='both')


def draw(runs, folder):
    style()
    import matplotlib.pyplot as plt
    folder.mkdir(parents=True, exist_ok=True)
    for name, size, func in FIGURES:
        fig = plt.figure(figsize=size(len(runs)), layout='constrained')
        fig.get_layout_engine().set(h_pad=0.06, w_pad=0.06)
        try:
            func(runs, fig)
            if len(runs) > 1:
                run_legend(fig, runs)
            round_ticks(fig)
            fig.savefig(folder / f'{name}.png', bbox_inches='tight', pad_inches=0.08)
        except Exception as err:
            print(f'figure {name} failed: {type(err).__name__}: {err}', file=sys.stderr)
        plt.close(fig)


# ------------------------------------------------------------------ main

def by_name(path):
    """Sort key, alphabetical with numbers by value, so that v1.9 comes before v1.10."""
    parts = re.split(r'(\d+)', path.name.lower())
    return [int(v) if k % 2 else v for k, v in enumerate(parts)], str(path)


def main():
    p = argparse.ArgumentParser(description='Summary and plots of one or several PLUTO disk runs.')
    p.add_argument('runs', nargs='+', help='run directories')
    p.add_argument('--print', dest='dry', action='store_true', help='only print the summary, write nothing')
    p.add_argument('--tmax', type=float, help='ignore outputs after this time')
    p.add_argument('--steady', type=float, help='start of the averages instead of the relaxation test')
    p.add_argument('--out', type=Path, help='output directory')
    p.add_argument('--rebuild', action='store_true', help='reduce all outputs again')
    a = p.parse_args()

    paths = sorted({Path(path).resolve() for path in a.runs}, key=by_name)
    if len(paths) > len(COLORS):
        sys.exit(f'at most {len(COLORS)} runs at once')
    parent = Path(os.path.commonpath([path.parent for path in paths]))
    runs = [Run(path, a.tmax, a.steady, a.rebuild, not a.dry) for path in paths]
    if len({run.label for run in runs}) < len(runs):
        for run in runs:
            run.label = str(run.path.relative_to(parent))
    exact = all(run.has_budget for run in runs)
    for run in runs:
        run.exact = exact

    text = summary(runs)
    print(text, end='')
    if a.dry:
        return
    name = '_'.join(run.label.replace(os.sep, '-') for run in runs)
    out = a.out or (paths[0] if len(runs) == 1 else parent / 'comparison' / name)
    out.mkdir(parents=True, exist_ok=True)
    (out / 'summary.txt').write_text(text)
    draw(runs, out / 'plots')
    print(f'\nwritten to {os.path.relpath(out)}/')


if __name__ == '__main__':
    main()

