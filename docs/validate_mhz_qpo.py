"""Injection-recovery test of the repeated-CEEMD pipeline on simulated mHz QPOs in Poisson counts.

    python docs/validate_mhz_qpo.py [records per case]

One record is one window of 1125 s in bins of 4/3 s with 400 counts per bin on average. Its frequency at mid-window is drawn
from 6-10 mHz and its phase at random, and the frequency drifts by -0.29 mHz per 1000 s (that of docs/_realtime.py).
The fractional amplitude a sets sigma/a = 1 / (a sqrt(400)). Four questions:

1. Is the frequency recovered? The estimate is the median over the repeats of repeat_ceemd's medians. It is compared
   with the periodogram peak in the same band.
2. Is the scatter over the repeats an error bar? It is compared with the actual error.
3. How often does pure Poisson noise give an IMF in the band, and how large is it?
4. With a threshold that noise passes 5% of the time, how often is the QPO detected? The thresholds come from one
   set of noise records, the false-alarm rate is checked on another.

A fifth part repeats question 1 with other settings of the CEEMD (its added noise and its number of draws),
and a sixth takes the periodogram peak of each record as the reference instead of 8 mHz
(only this part: python docs/validate_mhz_qpo.py 200 reference).

The white-noise null holds for Poisson counts of a constant source only: red noise needs its own null.
"""

from __future__ import annotations

import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from hht import repeat_ceemd

DT, N = 4 / 3, 844
BAND = (0.004, 0.014)
REFERENCE = 0.008
COUNTS = 400.0
DRIFT = -0.0035 / 12000  # Hz per s
REPEATS = 30
EDGE = int(125 / DT)  # samples left out at each end of the window, one cycle
RULES = ("continuity", "energy")
# name, sigma/a (None: no QPO), harmonic amplitude over the fundamental
CASES = [("0.25", 0.25, 0.0), ("0.5", 0.5, 0.0), ("1", 1.0, 0.0), ("2", 2.0, 0.0), ("4", 4.0, 0.0), ("1, harm.", 1.0, 0.6),
         ("noise A", None, 0.0), ("noise B", None, 0.0)]
SETTINGS = [{"noise_std": 0.2, "n_ensemble": 10}, {"noise_std": 0.2, "n_ensemble": 40}, {"noise_std": 0.5, "n_ensemble": 10},
            {"noise_std": 1.0, "n_ensemble": 10}, {"noise_std": 1.0, "n_ensemble": 40}, {"noise_std": 0.2, "n_ensemble": 10, "post": False}]
SETTING_CASES = (1, 2, 4)  # of CASES


def record(ratio, harmonic, rng):
    """(t, counts, true frequency at every sample): Poisson counts of a constant source, or of one with a QPO."""
    t = np.arange(N) * DT
    f = rng.uniform(0.006, 0.010) + DRIFT * (t - t.mean())
    phi = rng.uniform(0, 2 * np.pi) + 2 * np.pi * np.cumsum(f) * DT
    a = 0.0 if ratio is None else 1 / (ratio * np.sqrt(COUNTS))
    rate = COUNTS * (1 + a * (np.cos(phi) + harmonic * np.cos(2 * phi + 0.7)))
    return t, rng.poisson(rate).astype(float), f


def periodogram_peak(x):
    """(frequency, power) of the highest peak in the band; the power is 1 on average for white noise."""
    f = np.fft.rfftfreq(16 * N, DT)
    p = np.abs(np.fft.rfft(x - x.mean(), 16 * N)) ** 2 / (N * x.var())
    inside = (BAND[0] <= f) & (f <= BAND[1])
    k = np.argmax(np.where(inside, p, -1))
    return f[k], p[k]


def estimate(job):
    """|error| (Hz) of the frequency of one record with one of SETTINGS (rule "continuity")."""
    case, i, setting = job
    _, ratio, harmonic = CASES[case]
    t, x, f = record(ratio, harmonic, np.random.default_rng([case, i]))
    r = repeat_ceemd(x, t, band=BAND, reference=REFERENCE, repeats=REPEATS, seed=i, **SETTINGS[setting])
    return abs(np.median(r.medians[r.found]) - f[N // 2]) if r.found.any() else np.nan


def one(job):
    """Per rule: truth, estimate, scatter over repeats, fraction found, amplitude, squared error inside; then the peak."""
    case, i = job
    _, ratio, harmonic = CASES[case]
    t, x, f = record(ratio, harmonic, np.random.default_rng([case, i]))
    out = [f[N // 2], *periodogram_peak(x)]
    for rule in RULES:
        r = repeat_ceemd(x, t, band=BAND, reference=REFERENCE, repeats=REPEATS, rule=rule, seed=i)
        k = r.found
        if k.any():
            curve = np.median(r.freq[k], axis=0)[EDGE:-EDGE]
            out += [np.median(r.medians[k]), r.medians[k].std(), k.mean(), np.median(r.amp, axis=1).mean() / x.mean(),
                    np.mean((curve - f[EDGE:-EDGE]) ** 2)]
        else:
            out += [np.nan, np.nan, 0.0, 0.0, np.nan]
    return out


def with_peak(job):
    """Truth, periodogram peak, estimate and amplitude with that peak as the reference of the rule "continuity"."""
    case, i, noise_std = job
    _, ratio, harmonic = CASES[case]
    t, x, f = record(ratio, harmonic, np.random.default_rng([case, i]))
    peak = periodogram_peak(x)[0]
    r = repeat_ceemd(x, t, band=BAND, reference=peak, repeats=REPEATS, seed=i, noise_std=noise_std)
    k = r.found
    return f[N // 2], peak, np.median(r.medians[k]) if k.any() else np.nan, np.median(r.amp, axis=1).mean() / x.mean()


def reference_test(pool, n):
    cases = [1, 2, 3, 4, len(CASES) - 2, len(CASES) - 1]
    noises = (0.2, 1.0)
    jobs = [(c, i, s) for s in noises for c in cases for i in range(n)]
    d = np.array(list(pool.map(with_peak, jobs, chunksize=4))).reshape(len(noises), len(cases), n, 4)
    print(f"== 6. The periodogram peak of the record as the reference, {n} records: as in part 1, then detection as in part 4")
    for s, block in zip(noises, d):
        cut = np.percentile(block[-2, :, 3], 95)
        for c, v in zip(cases[:-2], block):
            print(f"   noise_std {s:g}  sigma/a {CASES[c][0]:4s} {summary(v[:, 2], v[:, 0])}   detected {np.mean(v[:, 3] > cut):4.0%}")
        noise = block[-2:].reshape(-1, 4)
        print(f"   noise_std {s:g}  noise B passes {np.mean(block[-1, :, 3] > cut):.1%}; in noise the estimate is within 0.5 mHz of the peak"
              f" in {np.mean(np.abs(noise[:, 2] - noise[:, 1]) < 5e-4):.0%} of the records")


def summary(est, truth):
    e = 1e3 * (est - truth)
    slope = np.polyfit(truth, est, 1)[0]
    return f"{e.mean():+6.2f} {np.sqrt(np.mean(e ** 2)):5.2f} {np.median(np.abs(e)):5.2f} {np.mean(np.abs(e) < 0.5):5.0%} {slope:5.2f}"


def main(n):
    jobs = [(c, i) for c in range(len(CASES)) for i in range(n)]
    with ProcessPoolExecutor() as pool:
        d = np.array(list(pool.map(one, jobs, chunksize=4))).reshape(len(CASES), n, -1)
        m = n // 2
        jobs = [(c, i, s) for s in range(len(SETTINGS)) for c in SETTING_CASES for i in range(m)]
        settings = 1e3 * np.array(list(pool.map(estimate, jobs, chunksize=4))).reshape(len(SETTINGS), len(SETTING_CASES), m)
    qpo = [c for c, (_, ratio, _) in enumerate(CASES) if ratio is not None]
    stat = {"periodogram": d[:, :, 2], **{rule: d[:, :, 3 + 5 * j + 3] for j, rule in enumerate(RULES)}}

    print(f"{n} records per case, {REPEATS} repeats each, window {N * DT:.0f} s, true frequency 6-10 mHz")
    print("== 1. Frequency of the window (mHz): bias, rms error, median |error|, share within 0.5 mHz, slope of estimate on truth")
    prior = (0.010 - 0.006) / np.sqrt(12) * 1e3
    print("   curve: rms error of the frequency against time, one cycle off each end, of the median record / of all records pooled")
    print(f"   (always answering {REFERENCE * 1e3:g} mHz: rms error {prior:.2f}, slope 0)")
    for c in qpo:
        truth = d[c, :, 0]
        print(f"   sigma/a {CASES[c][0]:9s} periodogram  {summary(d[c, :, 1], truth)}")
        for j, rule in enumerate(RULES):
            est = d[c, :, 3 + 5 * j]
            ok = np.isfinite(est)
            print(f"   {'':17s} {rule:12s} {summary(est[ok], truth[ok])}   repeats found {d[c, :, 5 + 5 * j].mean():4.0%}"
                  f""
                  f"   curve: {1e3 * np.sqrt(np.nanmedian(d[c, :, 7 + 5 * j])):.2f} / {1e3 * np.sqrt(np.nanmean(d[c, :, 7 + 5 * j])):.2f}")
    print("== 2. Scatter over the repeats as an error bar: median scatter (mHz), share of |error| < 1 and < 2 scatters (Gaussian: 68%, 95%)")
    for c in qpo:
        for j, rule in enumerate(RULES):
            e, s = np.abs(d[c, :, 3 + 5 * j] - d[c, :, 0]), d[c, :, 4 + 5 * j]
            print(f"   sigma/a {CASES[c][0]:9s} {rule:12s} {1e3 * np.nanmedian(s):5.2f}  {np.mean(e < s):4.0%} {np.mean(e < 2 * s):4.0%}")
    a, b = len(CASES) - 2, len(CASES) - 1
    print("== 3. Pure Poisson noise: repeats with an IMF in the band, 5-95% range of the frequency (mHz) and of its fractional amplitude")
    for j, rule in enumerate(RULES):
        both = d[a:, :, 3 + 5 * j : 8 + 5 * j].reshape(-1, 5)
        lo, hi = 1e3 * np.nanpercentile(both[:, 0], [5, 95])
        print(f"   {rule:12s} {both[:, 2].mean():4.0%}   {lo:.1f}-{hi:.1f}   " + "-".join(f"{v:.4f}" for v in np.percentile(both[:, 3], [5, 95])))
    print("== 4. Detection at a 5% false-alarm threshold (from noise A), checked on noise B")
    print("   " + " " * 12 + "  noise B " + " ".join(f"{CASES[c][0]:>9s}" for c in qpo))
    for name, s in stat.items():
        cut = np.percentile(s[a], 95)
        print(f"   {name:12s} {np.mean(s[b] > cut):8.1%} " + " ".join(f"{np.mean(s[c] > cut):9.0%}" for c in qpo))
    print(f"== 5. Other settings, {m} records: rms error (mHz) and share within 0.5 mHz")
    print("   " + " " * 52 + "".join(f"  sigma/a {CASES[c][0]:5s}" for c in SETTING_CASES))
    for s, row in zip(SETTINGS, settings):
        print(f"   {str(s):52s}" + "".join(f"   {np.sqrt(np.nanmean(v ** 2)):5.2f}  {np.mean(v < 0.5):4.0%}" for v in row))


if __name__ == "__main__":
    count = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    if sys.argv[2:] != ["reference"]:
        main(count)
    with ProcessPoolExecutor() as workers:
        reference_test(workers, count)
