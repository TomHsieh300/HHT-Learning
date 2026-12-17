"""Noise-assisted EMD: EEMD, CEEMD (complementary EEMD) and CEEMDAN.

All three attack the same weakness of plain EMD, mode mixing, by decomposing
many noise-perturbed copies of the data and averaging. They differ in WHERE the
averaging happens and in how the noise is chosen.

EEMD   (Wu & Huang 2009)    Decompose x + w_i for many white-noise draws w_i and
                            average the i-th IMFs. The averaged IMFs do not add
                            up exactly to x: the leftover is the mean noise,
                            of order noise_std / sqrt(n_ensemble).
CEEMD  (Yeh et al. 2010)    Same, but every draw is used twice, as +w_i and
                            -w_i. The noise cancels exactly in the sum, so the
                            reconstruction error is at rounding level.
CEEMDAN (Torres et al. 2011; the improved version of Colominas et al. 2014)
                            Average at EVERY stage: the k-th mode is taken from
                            the average of local means of the current residue
                            plus the k-th EMD mode of the noise. The modes sum
                            to x exactly by construction and the count of modes
                            is the same for every noise draw.

Noise level. `noise_std` is relative: the added white noise has standard
deviation noise_std * std(x) (EEMD, CEEMD) or, for CEEMDAN, noise_std times the
standard deviation of the current residue at each stage. The 0.2 default is the
value suggested by Wu & Huang.
"""

from __future__ import annotations

import os
from collections.abc import Mapping
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from dataclasses import asdict
from functools import partial
from typing import NamedTuple

import numpy as np

from ._input import as_signal, as_times
from .decomposition import _is_exhausted, _made_no_progress, _sift, emd
from .options import DEFAULT_MAX_SIFTS, DEFAULT_SD_THRESHOLD, EMDOptions


class EnsembleResult(NamedTuple):
    imfs: np.ndarray  # (n_imfs, n_samples), ensemble-averaged, fastest first
    residue: np.ndarray  # (n_samples,)
    imfs_std: np.ndarray | None  # (n_imfs, n_samples) spread over trials (EEMD/CEEMD), else None
    n_trials: int  # number of decompositions that were averaged


def _default_max_imfs(n: int) -> int:
    return max(1, int(np.floor(np.log2(n))) - 1)


def _resolve_jobs(n_jobs) -> int:
    """Number of worker processes: a positive integer, or -1 for all cores."""
    if isinstance(n_jobs, bool) or not isinstance(n_jobs, (int, np.integer)):
        raise ValueError("n_jobs must be a positive integer or -1")
    if n_jobs == -1:
        return max(1, os.cpu_count() or 1)
    if n_jobs < 1:
        raise ValueError("n_jobs must be a positive integer or -1")
    return int(n_jobs)


@contextmanager
def _worker_pool(n_jobs: int):
    """A process pool for n_jobs > 1; None (run in this process) for 1."""
    if n_jobs == 1:
        yield None
    else:
        with ProcessPoolExecutor(max_workers=n_jobs) as pool:
            yield pool


def _map(pool, fn, items) -> list:
    """fn over items, in order, in the pool or in this process.

    The order is what makes the parallel result identical to the serial one:
    callers combine the results by summing them in this order.
    """
    return list(map(fn, items) if pool is None else pool.map(fn, items))


def _decompose_trial(y, t, k_max, sd_threshold, max_sifts, opts):
    return emd(y, t=t, max_imfs=k_max, sd_threshold=sd_threshold, max_sifts=max_sifts, **asdict(opts))


def _setup(x, t, n_ensemble, noise_std, max_imfs, emd_options):
    """Check the arguments shared by eemd and ceemdan; return x, t, options, mode count."""
    x = as_signal(x, min_samples=8)
    t = as_times(t, x)
    if n_ensemble < 1:
        raise ValueError("n_ensemble must be at least 1")
    if not noise_std >= 0:
        raise ValueError("noise_std must be non-negative")
    opts = EMDOptions.coerce(emd_options)
    k_max = _default_max_imfs(x.size) if max_imfs is None else int(max_imfs)
    if k_max < 1:
        raise ValueError("max_imfs must be at least 1")
    return x, t, opts, k_max


def eemd(
    x,
    t=None,
    n_ensemble: int = 100,
    noise_std: float = 0.2,
    *,
    complementary: bool = False,
    max_imfs: int | None = None,
    seed=None,
    sd_threshold: float = DEFAULT_SD_THRESHOLD,
    max_sifts: int = DEFAULT_MAX_SIFTS,
    emd_options: EMDOptions | Mapping | None = None,
    n_jobs: int = 1,
) -> EnsembleResult:
    """Ensemble EMD (or, with complementary=True, CEEMD).

    Parameters
    ----------
    n_ensemble : number of independent noise draws. With complementary=True every
        draw is decomposed twice (+w and -w), so 2 * n_ensemble decompositions
        are averaged.
    noise_std : standard deviation of the added white noise, as a fraction of
        std(x). 0 reproduces plain EMD.
    max_imfs : number of IMFs kept (default floor(log2 N) - 1). Trials that
        produce fewer IMFs are padded with zeros, so the average is always over
        all trials.
    seed : anything accepted by numpy.random.default_rng.
    emd_options : optional EMDOptions, or a dict with any of its fields (stopping,
        theta1, theta2, alpha, boundary, interpolation; see emd), for every inner EMD.
    n_jobs : worker processes (1 = this process, the default; -1 = all cores). The result
        is bit-for-bit the same for every value: the noise is drawn in this process in the
        same order and the trials are combined in the same order.

    Returns an EnsembleResult. `residue` is the average of the trials' residues;
    `imfs.sum(0) + residue` equals x up to the averaged noise (EEMD) or up to
    rounding (CEEMD). `imfs_std` is the standard deviation of each IMF over the
    trials, a (noisy) indication of how stable each mode is.
    """
    x, t, opts, k_max = _setup(x, t, n_ensemble, noise_std, max_imfs, emd_options)
    jobs = _resolve_jobs(n_jobs)
    rng = np.random.default_rng(seed)
    scale = noise_std * float(np.std(x))
    signs = (1.0, -1.0) if complementary else (1.0,)
    trial = partial(_decompose_trial, t=t, k_max=k_max, sd_threshold=sd_threshold, max_sifts=max_sifts, opts=opts)

    total = np.zeros((k_max, x.size))
    total_sq = np.zeros((k_max, x.size))
    res_sum = np.zeros(x.size)
    n_trials = 0
    with _worker_pool(jobs) as pool:
        for start in range(0, n_ensemble, jobs):  # `jobs` draws at a time bounds the memory
            draws = [scale * rng.standard_normal(x.size) for _ in range(min(jobs, n_ensemble - start))]
            for r in _map(pool, trial, [x + s * w for w in draws for s in signs]):
                m = r.imfs.shape[0]
                total[:m] += r.imfs
                total_sq[:m] += r.imfs**2
                res_sum += r.residue
                n_trials += 1

    mean = total / n_trials
    var = np.maximum(total_sq / n_trials - mean**2, 0.0)
    return EnsembleResult(mean, res_sum / n_trials, np.sqrt(var), n_trials)


def _noise_modes(w: np.ndarray, t: np.ndarray, k_max: int, sd_threshold: float, max_sifts: int, opts: EMDOptions):
    """First k_max EMD modes of the noise w, zero-padded to exactly k_max rows."""
    r = emd(w, t=t, max_imfs=k_max, sd_threshold=sd_threshold, max_sifts=max_sifts, **asdict(opts))
    out = np.zeros((k_max, w.size))
    out[: r.imfs.shape[0]] = r.imfs
    return out


def _local_mean(e, residue, sigma, t, sd_threshold, max_sifts, opts):
    """Local mean y - sifted(y) of the residue plus the noise mode e scaled to sigma."""
    s = float(np.std(e))
    y = residue + (np.zeros(residue.size) if s == 0.0 else (sigma / s) * e)
    h, _ = _sift(t, y, sd_threshold, max_sifts, opts)
    return y - h


def _ceemdan_stage(residue, k, noises, noise_std, t, sd_threshold, max_sifts, opts, pool=None):
    """Average of the local means of residue + (k-th noise mode) over all draws."""
    local = partial(
        _local_mean, residue=residue, sigma=noise_std * float(np.std(residue)),
        t=t, sd_threshold=sd_threshold, max_sifts=max_sifts, opts=opts,
    )
    mean_local = np.zeros(residue.size)
    for lm in _map(pool, local, [modes[k] for modes in noises]):
        mean_local += lm
    return mean_local / len(noises)


def ceemdan(
    x,
    t=None,
    n_ensemble: int = 100,
    noise_std: float = 0.2,
    *,
    max_imfs: int | None = None,
    seed=None,
    sd_threshold: float = DEFAULT_SD_THRESHOLD,
    max_sifts: int = DEFAULT_MAX_SIFTS,
    emd_options: EMDOptions | Mapping | None = None,
    n_jobs: int = 1,
) -> EnsembleResult:
    """Improved complete ensemble EMD with adaptive noise (Colominas et al. 2014).

    With M(y) = y - (first IMF of y) the local mean of y, E_k(w) the k-th EMD
    mode of a white-noise draw w, and < > the average over draws:

        r_0 = x
        r_1 = < M( x + b_0 w_i ) >,                       d_1 = x - r_1
        r_k = < M( r_{k-1} + b_{k-1} E_k(w_i) ) >,        d_k = r_{k-1} - r_k

    with b_{k-1} = noise_std * std(r_{k-1}) / std(E_k(w_i)) for each draw i, so
    the injected noise always has std noise_std * std(r_{k-1}). By construction
    x = sum_k d_k + r_K EXACTLY, and every mode is produced by averaging
    n_ensemble sifts, so the number of modes does not depend on the noise draw.

    Cost: n_ensemble EMDs of noise up front, then n_ensemble sifts per mode.
    `imfs_std` is None (the spread over draws is not defined per mode here).
    `emd_options` and `n_jobs` are as in eemd; with n_jobs > 1 both the noise
    decompositions and the per-mode sifts run in worker processes.
    """
    x, t, opts, k_max = _setup(x, t, n_ensemble, noise_std, max_imfs, emd_options)
    jobs = _resolve_jobs(n_jobs)
    rng = np.random.default_rng(seed)
    draws = [rng.standard_normal(x.size) for _ in range(n_ensemble)]
    noise_modes = partial(
        _noise_modes, t=t, k_max=k_max + 1, sd_threshold=sd_threshold, max_sifts=max_sifts, opts=opts
    )

    residue = x.copy()
    imfs: list[np.ndarray] = []
    total_energy = float(np.sum(x * x))
    with _worker_pool(jobs) as pool:
        noises = _map(pool, noise_modes, draws)
        while len(imfs) < k_max:
            if _is_exhausted(residue, total_energy):
                break
            new_residue = _ceemdan_stage(
                residue, len(imfs), noises, noise_std, t, sd_threshold, max_sifts, opts, pool
            )
            mode = residue - new_residue
            if _made_no_progress(mode, residue):
                break
            imfs.append(mode)
            residue = new_residue

    stacked = np.vstack(imfs) if imfs else np.empty((0, x.size))
    return EnsembleResult(stacked, residue, None, n_ensemble)
