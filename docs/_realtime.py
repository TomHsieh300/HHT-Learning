"""Teaching code for the real-time (sliding-window) tutorial: a simulated mHz-QPO light curve and a decomposition of its trailing window.

Plain NumPy and the hht package. Not part of the package: the point is to measure what a decision made
at the newest sample costs, not to offer a streaming API.
"""

from __future__ import annotations

import os
import sys
import time
from typing import NamedTuple

import numpy as np

from hht import backend, ceemdan, eemd, emd, instantaneous_frequency
from hht._input import as_signal, as_times
from hht._follow import phase_rate
from hht._kernels import FOLLOW_RULES, FollowSettings, SiftSettings, open_kernels
from hht.ensemble import _default_max_imfs
from hht.options import DEFAULT_MAX_SIFTS, DEFAULT_SD_THRESHOLD, EMDOptions

DT = 4 / 3  # s, the bin width of the light curves of the 4U 1636-53 paper
BAND = (0.004, 0.014)  # Hz, where the ~8 mHz QPO is looked for
START = 0.008  # Hz, the nominal QPO frequency: the reference of the first window
CHUNK = 64  # repeats decomposed per batch, at most
METHODS = ("EMD", "EEMD", "CEEMDAN")  # the three compared in the tables; "CEEMD" is the pipeline of the papers (see repeat_ceemd)


def simulate(duration=12000.0, dt=DT, amplitude=0.05, ratio=1.0, f_start=0.0095, f_end=0.0060, harmonic=0.6, seed=0):
    """A light curve of Poisson counts with a QPO whose frequency drifts down, before a burst.

    The rate is N (1 + a [cos(phi) + h cos(2 phi)]) counts per bin, with a the fractional amplitude of the
    fundamental and h the amplitude of the harmonic relative to it. N is set by `ratio`, the Poisson
    standard deviation of one bin over the amplitude of the fundamental in that bin, ratio = 1 / (a sqrt(N)).
    Returns (t, rate in counts per second, true frequency in Hz, noise-free rate).
    """
    n = int(duration / dt)
    t = (np.arange(n) + 0.5) * dt
    f = f_start + (f_end - f_start) * t / duration
    phi = 2 * np.pi * np.cumsum(f) * dt
    counts_per_bin = (1.0 / (amplitude * ratio)) ** 2
    clean = counts_per_bin * (1 + amplitude * (np.cos(phi) + harmonic * np.cos(2 * phi + 0.7)))
    rng = np.random.default_rng(seed)
    return t, rng.poisson(clean) / dt, f, clean / dt


def decompose(x, t, method, n_ensemble=30, seed=0, n_jobs=1):
    """The IMFs of x by EMD, EEMD, CEEMD (complementary EEMD) or CEEMDAN (n_ensemble members, noise 0.2 of the standard deviation)."""
    if method == "EMD":
        return emd(x, t=t).imfs
    if method == "CEEMD":
        return eemd(x, t=t, n_ensemble=n_ensemble, noise_std=0.2, complementary=True, seed=seed, n_jobs=n_jobs).imfs
    f = {"EEMD": eemd, "CEEMDAN": ceemdan}[method]
    return f(x, t=t, n_ensemble=n_ensemble, noise_std=0.2, seed=seed, n_jobs=n_jobs).imfs


def postprocess(imfs, t):
    """Post-processing EMD of the ensemble averages: make every component an IMF again.

    An average of IMFs need not be an IMF. Going from the fastest component to the slowest, the first IMF of
    (component + what the previous ones left over) is kept as the component, and the rest is carried to the next one.
    What is left after the last component is returned as one more row, so the rows still add up to the sum of the input.
    A component that held a leak of a faster mode therefore gives two rows, and the later modes move one row down.
    """
    out, carry = [], np.zeros(len(imfs[0]))
    for c in imfs:
        y = c + carry
        found = emd(y, t=t).imfs
        first = found[0] if len(found) else np.zeros_like(y)
        out.append(first)
        carry = y - first
    out.append(carry)
    return np.array(out)


def fir_phase(x, taps):
    """Phase of x from a causal-in-spirit FIR Hilbert transformer of 2 * taps + 1 coefficients (Hamming window).

    The quadrature at sample n uses samples n - taps ... n + taps, so it is complete only up to `taps` samples
    before the newest one: the latency is `taps` samples (hilbert_transform.md, Section 7). The last `taps`
    samples see zeros beyond the window and must not be read.
    """
    k = np.arange(-taps, taps + 1)
    h = np.where(k % 2 != 0, 2 / (np.pi * np.where(k == 0, 1, k)), 0.0) * np.hamming(2 * taps + 1)
    quadrature = np.convolve(x - np.mean(x), h, mode="same")
    return np.unwrap(np.arctan2(quadrature, x - np.mean(x)))


def select_imf(imfs, dt, previous=None, band=BAND, rule="continuity"):
    """The IMF to follow: among those whose median frequency lies in the band, the one nearest to the previous estimate.

    Returns (index, its median frequency), or (None, None) when no IMF lies in the band. `previous` is the
    median frequency tracked in the previous window; for the first window the nominal QPO frequency START stands in.
    The rule uses only past windows, so it can be applied at every update, and it keeps the choice from
    hopping between the neighbouring IMFs among which a QPO is often split. The most energetic IMF of the band,
    the first rule one thinks of (rule="energy"), does hop (see docs/realtime_hht.md).
    """
    _require_rule(rule)
    reference = START if previous is None else previous
    best, best_score, best_median = None, np.inf, None
    for k, imf in enumerate(imfs):
        median = float(np.median(instantaneous_frequency(imf, 1 / dt).frequency))
        score = abs(median - reference) if rule == "continuity" else -float(np.sum(imf**2))
        if band[0] <= median <= band[1] and score < best_score:
            best, best_score, best_median = k, score, median
    return best, best_median


def follow(x, t, method, lag=48, previous=None, rule="continuity", taps=None, **kw):
    """The QPO IMF of the window x: (frequency in Hz, amplitude, median frequency), or three None when no IMF lies in the band.

    The phase comes from the FFT analytic signal, or from the FIR transformer of fir_phase when `taps` is given;
    the amplitude is the envelope of the analytic signal.
    """
    dt = t[1] - t[0]
    imfs = decompose(x, t, method, **kw)
    k, _ = select_imf(imfs, dt, previous, rule=rule)
    if k is None:
        return None, None, None
    inst = instantaneous_frequency(imfs[k], 1 / dt)
    phase = inst.phase if taps is None else fir_phase(imfs[k], taps)
    freq = phase_rate(phase, dt, lag)
    return freq, inst.amplitude, float(np.median(freq))


def track(x, t, method, lag=48, previous=None, rule="continuity", taps=None, **kw):
    """The frequency (Hz) of the QPO IMF over the window x, and its median; (None, None) when no IMF lies in the band."""
    freq, _, median = follow(x, t, method, lag, previous, rule, taps, **kw)
    return freq, median


def updates(sig, window_s, method, stride_s=300.0, lag=48, rule="continuity", taps=None, amplitude=False, **kw):
    """Run the tracker over the record: a trailing window of window_s seconds ends at every stride_s seconds.

    Returns a list of (index of the newest sample, frequency over the window in Hz or None, seconds spent on the update);
    with amplitude=True the amplitude over the window (or None) is inserted after the frequency.
    The IMF is chosen with the previous window's median frequency (select_imf).
    """
    t, rate = sig[0], sig[1]
    dt = t[1] - t[0]
    w = int(round(window_s / dt))
    out, previous = [], None
    for e in range(w, len(t) + 1, int(round(stride_s / dt))):
        t0 = time.perf_counter()
        freq, amp, median = follow(rate[e - w : e], t[e - w : e], method, lag=lag, previous=previous, rule=rule, taps=taps, **kw)
        spent = time.perf_counter() - t0
        out.append((e, freq, amp, spent) if amplitude else (e, freq, spent))
        if median is not None:
            previous = median
    return out


def lag_errors(sig, runs, lags_s):
    """Squared errors of the tracked frequency at each of lags_s seconds behind the newest sample.

    Returns (sum of squares in Hz^2, count) per lag, so that results of several records can be pooled by pool().
    """
    t, f_true = sig[0], sig[2]
    dt = t[1] - t[0]
    sq = np.zeros(len(lags_s))
    n = np.zeros(len(lags_s))
    for e, freq, _ in runs:
        if freq is None:
            continue
        for j, s in enumerate(lags_s):
            lb = int(round(s / dt))
            sq[j] += (freq[len(freq) - 1 - lb] - f_true[e - 1 - lb]) ** 2
            n[j] += 1
    return sq, n


def pool(parts):
    """rms error in mHz from a list of (sum of squares, count) pairs."""
    sq = sum(p[0] for p in parts)
    n = sum(p[1] for p in parts)
    return 1e3 * np.sqrt(sq / np.maximum(n, 1))


def realtime_errors(signals, window_s, lags_s, method, stride_s=300.0, lag=48, rule="continuity", taps=None, **kw):
    """rms error (mHz) of the tracked frequency at each lag behind the newest sample, pooled over the records `signals`.

    Returns {"rms": per lag, "failed": fraction of windows with no IMF in the band, "seconds": mean time of one update}.
    """
    parts, failed, total, spent = [], 0, 0, 0.0
    for sig in signals:
        runs = updates(sig, window_s, method, stride_s, lag, rule, taps, **kw)
        parts.append(lag_errors(sig, runs, lags_s))
        failed += sum(freq is None for _, freq, _ in runs)
        total += len(runs)
        spent += sum(sec for _, _, sec in runs)
    return {"rms": pool(parts), "failed": failed / total, "seconds": spent / total}


def offline_errors(signals, window_s, lags_s, method, stride_s=300.0, lag=48, rule="continuity", **kw):
    """The same errors from one decomposition of the whole record (two-sided), at the same times: the reference."""
    parts = []
    for sig in signals:
        t, rate = sig[0], sig[1]
        dt = t[1] - t[0]
        w = int(round(window_s / dt))
        ends = range(w, len(t) + 1, int(round(stride_s / dt)))
        freq, _ = track(rate, t, method, lag=lag, rule=rule, **kw)
        if freq is None:
            continue
        runs = [(e, freq[e - w : e], 0.0) for e in ends]
        parts.append(lag_errors(sig, runs, lags_s))
    return pool(parts) if parts else np.full(len(lags_s), np.nan)


def phase_only_errors(signals, window_s, lags_s, taps=None, lag=48, stride_s=300.0):
    """rms error (mHz) of the frequency read from the noise-free signal sig[3] by the Hilbert transform alone, no EMD.

    The same windows and lags as realtime_errors. With `taps` the phase comes from fir_phase, otherwise from the
    FFT analytic signal. Used to separate the end effect of the transform from the effect of noise and of the EMD.
    """
    parts = []
    for sig in signals:
        t, f_true, x = sig[0], sig[2], sig[3]
        dt = t[1] - t[0]
        w = int(round(window_s / dt))
        runs = []
        for e in range(w, len(t) + 1, int(round(stride_s / dt))):
            seg = x[e - w : e]
            phase = instantaneous_frequency(seg - seg.mean(), 1 / dt).phase if taps is None else fir_phase(seg, taps)
            runs.append((e, phase_rate(phase, dt, lag), 0.0))
        parts.append(lag_errors(sig, runs, lags_s))
    return pool(parts)


class Repeats(NamedTuple):
    """The QPO IMF of one window over many CEEMDs with different noise: per-sample mean and standard deviation, and what was found."""

    freq: np.ndarray  # (used, n) Hz, one row per CEEMD that found an IMF in the band
    amp: np.ndarray  # (used, n)
    medians: np.ndarray  # (used,) median frequency of the chosen IMF of every CEEMD
    indices: np.ndarray  # (used,) which IMF was chosen, 0 = fastest
    failed: int  # CEEMDs with no IMF in the band

    def head(self, n):
        """The first n repeats (the repeats are independent, so this is a run with fewer of them)."""
        return Repeats(self.freq[:n], self.amp[:n], self.medians[:n], self.indices[:n], self.failed)

    def mean_std(self, what="freq"):
        """Per-sample mean and standard deviation over the repeats of "freq" or "amp"."""
        a = getattr(self, what)
        return a.mean(0), a.std(0, ddof=1) if len(a) > 1 else np.zeros(a.shape[1])

    def significant(self):
        """The paper's rule (Su et al. 2015, sec. 3.3): amplitude mean above the time average of its 3-sigma lower limit.

        The lower limit is mean - 3 sigma of the instantaneous amplitude over the repeats; returns the boolean mask over the window.
        """
        m, sd = self.mean_std("amp")
        return m > np.mean(m - 3 * sd)


def _threads() -> int:
    """Threads for the batches: HHT_THREADS, else every core; one on the NumPy reference (it has no threads)."""
    if backend() != "core":
        return 1
    return int(os.environ.get("HHT_THREADS", "0")) or os.cpu_count() or 1


def _ceemd_rows(kernels, x, t, children, n_ensemble, post):
    """The CEEMD of x for each child seed, with the post-processing if `post`, all at once: (repeats, components, n).

    The noise of a repeat is drawn exactly as eemd() draws it, every draw is used as +w and -w, the trials of all
    repeats go to the kernels in one batch, and the average of a repeat is taken in trial order.
    """
    n, k_max = len(x), _default_max_imfs(len(x))
    settings = SiftSettings(EMDOptions(), DEFAULT_SD_THRESHOLD, DEFAULT_MAX_SIFTS)
    scale = 0.2 * float(np.std(x))
    noise = np.array([scale * np.random.default_rng(c).standard_normal((n_ensemble, n)) for c in children])
    trials = np.stack([x + noise, x - noise], axis=2).reshape(-1, n)  # per repeat: +w, -w of draw 0, then of draw 1, ...
    done = kernels.emd_rows(trials, t, k_max, settings).imfs.reshape(len(children), 2 * n_ensemble, k_max, n)
    average = np.zeros((len(children), k_max, n))
    for trial in range(2 * n_ensemble):
        average += done[:, trial]
    average /= 2 * n_ensemble
    return _postprocess_rows(kernels, average, t, settings) if post else average


def _postprocess_rows(kernels, average, t, settings):
    """postprocess() of every repeat at once: the first IMF of each component plus the carry, then what is left."""
    repeats, k_max, n = average.shape
    out = np.empty((repeats, k_max + 1, n))
    carry = np.zeros((repeats, n))
    for i in range(k_max):
        y = average[:, i] + carry
        out[:, i] = kernels.emd_rows(y, t, 1, settings).imfs[:, 0]  # zeros where y has no IMF
        carry = y - out[:, i]
    out[:, k_max] = carry
    return out


def _require_lag(lag):
    """The frequency is a difference of the phase over `lag` samples: fewer than 2 would divide 0 by 0."""
    if lag < 2:
        raise ValueError("lag must be at least 2 samples")


def _require_rule(rule):
    """The rules follow_rows knows; select_imf refuses the others too, so the oracle and the batches agree."""
    if rule not in FOLLOW_RULES:
        raise ValueError(f"rule must be one of {FOLLOW_RULES}, not {rule!r}")


def _repeat_window(x, t, repeats, n_ensemble, lag, rule):
    """x, t and the sample spacing of a call of repeat_ceemd or repeat_ceemd_each, or ValueError: both refuse the same calls."""
    _require_lag(lag)
    _require_rule(rule)
    if repeats < 1:
        raise ValueError("repeats must be at least 1")
    if n_ensemble < 1:
        raise ValueError("n_ensemble must be at least 1")
    x = as_signal(x, min_samples=8)  # the checks eemd() makes: a bad window raises here too
    t = as_times(t, x)
    dt = t[1] - t[0]
    if not np.allclose(np.diff(t), dt, rtol=1e-6, atol=0.0):  # the frequency is read with one dt
        raise ValueError("t must be evenly spaced")
    return x, t, dt


def repeat_ceemd(x, t, repeats=1000, n_ensemble=10, lag=48, previous=None, rule="continuity", post=True, seed=0):
    """Repeat the CEEMD of the window `repeats` times with different white noise, and follow the QPO IMF in each (Hsieh & Chou 2020, sec. 3).

    The same computation as repeat_ceemd_each, in batches of CHUNK repeats: the CEEMDs and their post-processing run on
    the kernels of the hht package (the compiled core when it is built, on HHT_THREADS threads, else NumPy), and the
    selection and the Hilbert transform (``follow_rows``) run on all repeats of a batch at once, on the same kernels.
    The batches are put together in the order of the repeats, so the answer does not depend on the number of threads.
    """
    x, t, dt = _repeat_window(x, t, repeats, n_ensemble, lag, rule)
    children = np.random.SeedSequence(seed).spawn(repeats)
    follow_settings = FollowSettings(dt, START if previous is None else previous, BAND, rule, lag)
    parts = []
    with open_kernels(_threads()) as kernels:
        for start in range(0, repeats, CHUNK):
            rows = _ceemd_rows(kernels, x, t, children[start : start + CHUNK], n_ensemble, post)
            parts.append(kernels.follow_rows(rows, follow_settings))
    found = np.concatenate([p.found for p in parts])

    def of_found(field):
        return np.concatenate([getattr(p, field) for p in parts])[found]

    return Repeats(of_found("freq"), of_found("amp"), of_found("medians"), of_found("component").astype(int), int(np.sum(~found)))


def repeat_ceemd_each(x, t, repeats=1000, n_ensemble=10, lag=48, previous=None, rule="continuity", post=True, seed=0):
    """repeat_ceemd, one repeat after the other through the public API: the oracle that the batched version is checked against.

    Repeat the CEEMD of the window `repeats` times with different white noise, and follow the QPO IMF in each (Hsieh & Chou 2020, sec. 3).

    Every repeat is a complete CEEMD (n_ensemble noise draws, each used as +w and -w), followed, if `post`, by the
    post-processing EMD, then the IMF nearest to `previous` is chosen (select_imf, the same `previous` for every repeat)
    and its instantaneous amplitude and frequency are read. The noise of repeat r comes from the r-th child of
    SeedSequence(seed), so a run is reproducible and no two repeats share a draw.
    """
    x, t, dt = _repeat_window(x, t, repeats, n_ensemble, lag, rule)
    freqs, amps, medians, indices, failed = [], [], [], [], 0
    for child in np.random.SeedSequence(seed).spawn(repeats):
        imfs = decompose(x, t, "CEEMD", n_ensemble=n_ensemble, seed=child)
        if post:
            imfs = postprocess(imfs, t)
        k, _ = select_imf(imfs, dt, previous, rule=rule)
        if k is None:
            failed += 1
            continue
        inst = instantaneous_frequency(imfs[k], 1 / dt)
        f = phase_rate(inst.phase, dt, lag)
        freqs.append(f)
        amps.append(inst.amplitude)
        medians.append(float(np.median(f)))
        indices.append(k)
    n = len(x)
    return Repeats(
        np.array(freqs).reshape(-1, n), np.array(amps).reshape(-1, n), np.array(medians), np.array(indices, dtype=int), failed
    )


def repeat_updates(sig, window_s, repeats, stride_s=450.0, lag=48, post=True, n_ensemble=10, seed=0):
    """Run repeat_ceemd over the record: a trailing window of window_s ends every stride_s seconds.

    Returns [(index of the newest sample, Repeats or None, seconds spent)]. The IMF is chosen with the median of the
    previous window's repeats (None for the first window, see select_imf).
    """
    t, rate = sig[0], sig[1]
    dt = t[1] - t[0]
    w = int(round(window_s / dt))
    out, previous = [], None
    for e in range(w, len(t) + 1, int(round(stride_s / dt))):
        t0 = time.perf_counter()
        r = repeat_ceemd(rate[e - w : e], t[e - w : e], repeats, n_ensemble, lag, previous, post=post, seed=[seed, e])
        spent = time.perf_counter() - t0
        if len(r.freq) == 0:
            out.append((e, None, spent))
            continue
        out.append((e, r, spent))
        previous = float(np.median(r.medians))
    return out


def repeat_stats(sig, runs, lags_s, n=None):
    """For each lag behind the newest sample, over the windows: the error of the mean frequency, its standard deviation over the repeats, and the paper's significance flag.

    Returns {lag: (error in Hz, standard deviation in Hz, significant)} with three arrays of one entry per window
    that found an IMF. n uses only the first n repeats.
    """
    f_true = sig[2]
    dt = sig[0][1] - sig[0][0]
    out = {s: ([], [], []) for s in lags_s}
    for e, r, _ in runs:
        if r is None:
            continue
        r = r if n is None else r.head(n)
        m, sd = r.mean_std("freq")
        flag = r.significant()
        for s in lags_s:
            i = len(m) - 1 - int(round(s / dt))
            out[s][0].append(m[i] - f_true[e - 1 - int(round(s / dt))])
            out[s][1].append(sd[i])
            out[s][2].append(bool(flag[i]))
    return {s: tuple(np.array(a) for a in v) for s, v in out.items()}


def _adopt_settings(settings):
    """Give a worker the HHT_* settings (backend, threads) of the caller. A forkserver outlives a call and keeps the
    environment of the moment it started, so the workers of a later call would otherwise use another backend."""
    for key in [k for k in os.environ if k.startswith("HHT_")]:
        del os.environ[key]
    os.environ.update(settings)


def _default_processes(n_jobs):
    """One worker per job, but no more than the cores, nor than the 61 that Windows allows a pool."""
    cap = min(os.cpu_count() or 1, 61) if sys.platform == "win32" else (os.cpu_count() or 1)
    return min(n_jobs, cap)


def run_parallel(jobs, processes=None):
    """Run independent jobs [(function, args, kwargs)] in worker processes and return the results in the order of the jobs.

    The function must be importable (a top-level function of a module such as this one), not defined in a script:
    on Windows the workers start by importing, and cannot find a function that only the script knows. The repeats of
    a CEEMD, the windows of a record and the records are independent of each other, so this is the whole of the parallelism.
    """
    from concurrent.futures import ProcessPoolExecutor

    if not jobs:
        return []
    settings = {k: v for k, v in os.environ.items() if k.startswith("HHT_")}
    with ProcessPoolExecutor(max_workers=processes or _default_processes(len(jobs)), initializer=_adopt_settings, initargs=(settings,)) as pool_:
        futures = [pool_.submit(fn, *args, **kwargs) for fn, args, kwargs in jobs]
        return [f.result() for f in futures]
