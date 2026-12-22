"""Teaching code for docs/real_mhz_qpo.md: the mHz QPO of 4U 1636-53 in XMM-Newton light curves, as in Hsieh & Chou (2020).

NumPy and the hht package. The light curves are docs/data/4u1636_lightcurves.npz, made by docs/xmm_lightcurves.py.
"""

from __future__ import annotations

import os
import pathlib
from concurrent.futures import ProcessPoolExecutor
from typing import NamedTuple

import numpy as np

from hht import analytic_signal, eemd, emd, postprocess

DATA = pathlib.Path(__file__).parent / "data" / "4u1636_lightcurves.npz"
DT = 4 / 3  # s, the bin width
SHIFTS = 6  # the light curves are binned from 6 starts, 1/6 of a bin apart
WINDOW, STEP = 1130.0, 100.0  # s, the dynamic periodogram of the paper
BAND = (0.004, 0.014)  # Hz, where the QPO is looked for
FREQUENCIES = np.arange(20, 501) * 5e-5  # Hz
PHASE_BINS = 20

# name: (observation, start, stop), in seconds from the first photon
SEGMENTS = {
    "Obs1": ("obs1", 0, 5420),
    "Obs2": ("obs2", 18288, 34628),
    "Obs3": ("obs3", 3996, 17313),
    "Obs4": ("obs4", 0, 11949),
    "Obs1 late": ("obs1", 26065, 30635),
    "Obs4 late": ("obs4", 37305, 40834),
}
# After the burst and before the QPO comes back
QUIET = {"obs1": (6000, 25000), "obs2": (34900, 38600), "obs3": (17600, 23600), "obs4": (12300, 18880)}


class Setting(NamedTuple):
    """One CEEMD: noise in units of std(x), number of noise draws, sifts per IMF (None: the default stopping rule)."""

    noise_std: float
    n_ensemble: int
    sifts: int | None


PAPER = Setting(0.2, 10, 10)  # puts the QPO in c6, as in the paper, which does not state its setting
DEFAULT = Setting(0.2, 10, None)
WIDE = Setting(1.0, 10, None)


class Repeats(NamedTuple):
    """Mean and standard deviation over the repeats, sample by sample, and the component followed in each repeat."""

    component: np.ndarray
    amplitude: np.ndarray
    amplitude_scatter: np.ndarray
    frequency: np.ndarray
    frequency_scatter: np.ndarray
    phase: np.ndarray


# ---------------------------------------------------------------- light curves
def load(obs, shift=0):
    """(time of the bin centres from the first photon in s, rate in counts/s) of a whole observation."""
    with np.load(DATA) as z:
        counts = z[obs][shift]
    return (np.arange(counts.size) + 0.5 + shift / SHIFTS) * DT, counts / DT


def fill_dropouts(x):
    """x with the bins below 0.7 of the median (telemetry gaps) replaced by linear interpolation."""
    good = np.flatnonzero(x > 0.7 * np.median(x))
    return np.interp(np.arange(x.size), good, x[good])


def segment(name, shift=0):
    """(time, rate) of one of SEGMENTS, dropouts filled."""
    obs, start, stop = SEGMENTS[name]
    t, x = load(obs, shift)
    inside = (t > start) & (t < stop)
    return t[inside], fill_dropouts(x[inside])


def quiet_records(obs, size):
    """The quiet data after the burst cut into records of `size` samples (one shorter record if they are not that long)."""
    t, x = load(obs)
    start, stop = QUIET[obs]
    x = fill_dropouts(x[(t > start) & (t < stop)])
    size = min(size, x.size)
    return [x[i * size : (i + 1) * size] for i in range(x.size // size)]


# ---------------------------------------------------------------- Lomb-Scargle
def lomb_scargle(t, x, f):
    """Lomb-Scargle power at the frequencies f, normalised by the variance (Scargle 1982): noise gives exp(-P)."""
    x = x - x.mean()
    w = 2 * np.pi * np.asarray(f)[:, None]
    tau = np.arctan2(np.sin(2 * w * t).sum(1), np.cos(2 * w * t).sum(1))[:, None] / (2 * w)
    c, s = np.cos(w * (t - tau)), np.sin(w * (t - tau))
    return 0.5 * ((c @ x) ** 2 / (c**2).sum(1) + (s @ x) ** 2 / (s**2).sum(1)) / x.var()


def dynamic_power(t, x, f=FREQUENCIES):
    """Lomb-Scargle power in sliding windows: (window centres, power[window, frequency]).

    Bursts and dropouts (more than 30% from the median) are left out, and so are the 200 s after a burst.
    """
    level = np.median(x)
    good = np.abs(x - level) < 0.3 * level
    for start in t[x > 1.4 * level]:
        good &= ~((t > start - 20) & (t < start + 200))
    centres = np.arange(t[0] + WINDOW / 2, t[-1] - WINDOW / 2, STEP)
    windows = [good & (np.abs(t - c) < WINDOW / 2) for c in centres]
    return centres, np.array([lomb_scargle(t[k], x[k], f) for k in windows])


def track(t, x):
    """Frequency of the highest peak in BAND in every window, interpolated to the samples; and the peak powers."""
    f = FREQUENCIES[(FREQUENCIES > BAND[0]) & (FREQUENCIES < BAND[1])]
    centres, power = dynamic_power(t, x, f)
    return np.interp(t, centres, f[power.argmax(1)]), power.max(1)


# ---------------------------------------------------------------- normalised Hilbert transform
def hermite(xk, yk, x):
    """Monotone cubic Hermite interpolation (Fritsch & Butland slopes) of the knots (xk, yk) at x."""
    h = np.diff(xk).astype(float)
    d = np.diff(yk) / h
    slope = np.zeros(xk.size)
    same = d[:-1] * d[1:] > 0
    w1, w2 = (2 * h[1:] + h[:-1])[same], (h[1:] + 2 * h[:-1])[same]
    slope[1:-1][same] = (w1 + w2) / (w1 / d[:-1][same] + w2 / d[1:][same])
    i = np.clip(np.searchsorted(xk, x, side="right") - 1, 0, h.size - 1)
    s = np.clip((x - xk[i]) / h[i], 0, 1)
    return ((1 + 2 * s) * (1 - s) ** 2 * yk[i] + s * (1 - s) ** 2 * h[i] * slope[i]
            + s * s * (3 - 2 * s) * yk[i + 1] + s * s * (s - 1) * h[i] * slope[i + 1])


def normalised_hilbert(c):
    """(amplitude, frequency in Hz, phase) of an IMF: envelope of the maxima of |c|, then the phase of c / envelope."""
    a = np.abs(c)
    top = np.flatnonzero((a[1:-1] >= a[:-2]) & (a[1:-1] > a[2:])) + 1
    envelope = hermite(top, a[top], np.arange(c.size))
    phase = np.unwrap(np.angle(analytic_signal(c / envelope)))
    return envelope, np.gradient(phase) / (2 * np.pi * DT), phase


# ---------------------------------------------------------------- repeated CEEMD
def components(x, seed, setting):
    """One CEEMD of x followed by the post-processing EMD."""
    noise_std, n, sifts = setting
    if sifts is None:
        return postprocess(eemd(x, None, n, noise_std, complementary=True, seed=seed).imfs)
    fixed = dict(max_sifts=sifts, sd_threshold=1e-12)  # a threshold that is not reached: always `sifts` sifts
    out, carry = [], np.zeros(x.size)
    for c in eemd(x, None, n, noise_std, complementary=True, seed=seed, **fixed).imfs:
        first = emd(c + carry, max_imfs=1, **fixed).imfs
        out.append(first[0] if len(first) else np.zeros(x.size))
        carry = c + carry - out[-1]
    return np.array(out)


def _follow(job):
    """(component number from 1, amplitude, frequency, phasor) of the QPO in one repeat."""
    x, seed, reference, setting = job
    c = components(x, np.random.SeedSequence(seed), setting)
    f = np.count_nonzero(np.diff(np.signbit(c), axis=1), axis=1) / (2 * x.size * DT)
    j = np.argmin(np.where((f > BAND[0]) & (f < BAND[1]), np.abs(f - reference), np.inf))
    amplitude, frequency, phase = normalised_hilbert(c[j])
    return j + 1, amplitude, frequency, np.exp(1j * phase)


def workers(n=None):
    """A pool of processes for repeat(); by default two cores are left free."""
    return ProcessPoolExecutor(n or max(1, (os.cpu_count() or 1) - 2))


def repeat(records, reference, setting, repeats, tag, pool=None):
    """The CEEMD of every record repeated with different noise: a list of Repeats.

    In each repeat the component followed is the one in BAND whose zero-crossing rate is nearest to `reference` (Hz).
    The noise of repeat r of record i comes from the seed (tag, i, r).
    """
    jobs = [(x, (tag, i, r), reference, setting) for i, x in enumerate(records) for r in range(repeats)]
    rows = map(_follow, jobs) if pool is None else pool.map(_follow, jobs, chunksize=4)
    out = []
    for _ in records:
        j, a, f, z = (np.array(v) for v in zip(*(next(rows) for _ in range(repeats))))
        out.append(Repeats(j, a.mean(0), a.std(0), f.mean(0), f.std(0), np.angle(z.mean(0))))
    return out


def lower_limit(r):
    """The amplitude threshold of the paper: the average over time of the 3 sigma lower limit."""
    return float(np.mean(r.amplitude - 3 * r.amplitude_scatter))


def fold(x, phase, keep):
    """(mean, its standard error) of x in PHASE_BINS bins of phase, from the samples in keep."""
    b = np.floor(phase[keep] / (2 * np.pi) % 1 * PHASE_BINS).astype(int) % PHASE_BINS
    n = np.bincount(b, minlength=PHASE_BINS)
    mean = np.bincount(b, x[keep], PHASE_BINS) / n
    return mean, np.sqrt(np.bincount(b, (x[keep] - mean[b]) ** 2, PHASE_BINS)) / n
