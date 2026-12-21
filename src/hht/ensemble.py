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
from typing import NamedTuple

import numpy as np
from numpy.typing import ArrayLike

from ._input import as_count, as_noise_std, as_signal, as_times, in_units
from ._kernels import SiftSettings, open_kernels
from .decomposition import _is_exhausted, _made_no_progress
from .options import DEFAULT_MAX_SIFTS, DEFAULT_SD_THRESHOLD, EMDOptions

BATCH_BYTES = 64 << 20  # about this much memory of decomposed trials is held at a time by eemd


class EnsembleResult(NamedTuple):
    imfs: np.ndarray  # (n_imfs, n_samples), ensemble-averaged, fastest first
    residue: np.ndarray  # (n_samples,)
    imfs_std: np.ndarray | None  # (n_imfs, n_samples) spread over trials (EEMD/CEEMD), else None
    n_trials: int  # number of decompositions that were averaged


def _default_max_imfs(n: int) -> int:
    return max(1, int(np.floor(np.log2(n))) - 1)


def _resolve_jobs(n_jobs) -> int:
    """Number of workers: a positive integer, or -1 for all cores."""
    if isinstance(n_jobs, bool) or not isinstance(n_jobs, (int, np.integer)):
        raise ValueError("n_jobs must be a positive integer or -1")
    if n_jobs == -1:
        return max(1, os.cpu_count() or 1)
    if n_jobs < 1:
        raise ValueError("n_jobs must be a positive integer or -1")
    return int(n_jobs)


def _setup(x, t, n_ensemble, noise_std, max_imfs, emd_options):
    """Check the arguments shared by eemd and ceemdan; return x and t in units (see in_units), the exponent that
    scales the modes back, the options and the mode count."""
    x = as_signal(x, min_samples=8)
    x, t, ex = in_units(x, as_times(t, x))
    as_count(n_ensemble, "n_ensemble", 1)
    as_noise_std(noise_std)
    opts = EMDOptions.coerce(emd_options)
    k_max = _default_max_imfs(x.size) if max_imfs is None else as_count(max_imfs, "max_imfs", 1)
    return x, t, ex, opts, k_max


def noise_draws(rng: np.random.Generator, count: int, x: np.ndarray, noise_std: float) -> np.ndarray:
    """count draws of white noise of standard deviation noise_std * std(x), one per row, in the order of rng."""
    with np.errstate(over="ignore", invalid="ignore"):  # a noise far too strong is refused by _check_noisy
        return (noise_std * float(np.std(x))) * rng.standard_normal((count, x.size))


def _check_noisy(rows: np.ndarray) -> np.ndarray:
    """rows (signal plus noise), or ValueError when their energy overflows: the noise is then far too strong."""
    with np.errstate(over="ignore", invalid="ignore"):
        energy = np.einsum("ij,ij->i", rows, rows)
    if not np.all(np.isfinite(energy)):
        raise ValueError("noise_std is too large: the signal plus the noise overflows")
    return rows


def eemd(
    x: ArrayLike,
    t: ArrayLike | None = None,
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
    max_imfs : most IMFs kept (default floor(log2 N) - 1). Trials that
        produce fewer IMFs are padded with zeros, so the average is always over
        all trials; IMFs that no trial produced are left out, so with
        noise_std=0 the result is that of emd, and a constant x has no IMFs.
    seed : anything accepted by numpy.random.default_rng.
    emd_options : optional EMDOptions, or a dict with any of its fields (stopping,
        theta1, theta2, alpha, boundary, interpolation; see emd), for every inner EMD.
    n_jobs : workers (1 = the calling thread, the default; -1 = all cores): threads on the compiled
        core, processes on the NumPy reference. The result
        is bit-for-bit the same for every value: the noise is drawn in this process in the
        same order and the trials are combined in the same order.

    Returns an EnsembleResult. `residue` is the average of the trials' residues;
    `imfs.sum(0) + residue` equals x up to the averaged noise (EEMD) or up to
    rounding (CEEMD). `imfs_std` is the standard deviation of each IMF over the
    trials, a (noisy) indication of how stable each mode is.
    """
    x, t, ex, opts, k_max = _setup(x, t, n_ensemble, noise_std, max_imfs, emd_options)
    jobs = _resolve_jobs(n_jobs)
    rng = np.random.default_rng(seed)
    signs = (1.0, -1.0) if complementary else (1.0,)
    settings = SiftSettings(opts, sd_threshold, max_sifts)
    per_batch = max(1, min(n_ensemble, BATCH_BYTES // ((k_max + 1) * x.size * 8 * len(signs))))

    total = np.zeros((k_max, x.size))
    total_sq = np.zeros((k_max, x.size))
    res_sum = np.zeros(x.size)
    n_trials = 0
    found = 0  # the most IMFs any trial produced: the rows beyond are zero in every trial, so they are left out
    with open_kernels(jobs) as kernels:
        for start in range(0, n_ensemble, per_batch):  # a bounded number of draws at a time bounds the memory
            draws = noise_draws(rng, min(per_batch, n_ensemble - start), x, noise_std)
            done = kernels.emd_rows(_check_noisy(np.array([x + s * w for w in draws for s in signs])), t, k_max, settings)
            found = max(found, int(done.counts.max()))
            for imfs, residue in zip(done.imfs, done.residue):  # in trial order, so the sums do not depend on n_jobs
                total += imfs
                total_sq += imfs**2
                res_sum += residue
                n_trials += 1

    mean = total[:found] / n_trials
    var = np.maximum(total_sq[:found] / n_trials - mean**2, 0.0)
    return EnsembleResult(np.ldexp(mean, ex), np.ldexp(res_sum / n_trials, ex), np.ldexp(np.sqrt(var), ex), n_trials)


def _stage_inputs(residue: np.ndarray, modes: np.ndarray, noise_std: float) -> np.ndarray:
    """Rows residue + (noise mode scaled to noise_std * std(residue)): what one stage of CEEMDAN sifts, one per draw."""
    sigma = noise_std * float(np.std(residue))
    stds = np.array([float(np.std(e)) for e in modes])  # per draw, as one std each: the scale of that draw's noise
    scaled = np.zeros_like(modes)
    nonzero = stds != 0.0
    scaled[nonzero] = (sigma / stds[nonzero])[:, None] * modes[nonzero]
    return _check_noisy(residue[None, :] + scaled)


def _ceemdan_stage(kernels, residue, modes, noise_std, t, settings) -> np.ndarray:
    """Average over the draws of the local means y - sift(y) of residue + (that draw's noise mode)."""
    y = _stage_inputs(residue, modes, noise_std)
    sifted, _ = kernels.sift_rows(y, t, settings)
    mean_local = np.zeros(residue.size)
    for local in y - sifted:  # in draw order, so the sum does not depend on n_jobs
        mean_local += local
    return mean_local / len(y)


def ceemdan(
    x: ArrayLike,
    t: ArrayLike | None = None,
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
    x, t, ex, opts, k_max = _setup(x, t, n_ensemble, noise_std, max_imfs, emd_options)
    jobs = _resolve_jobs(n_jobs)
    rng = np.random.default_rng(seed)
    draws = np.array([rng.standard_normal(x.size) for _ in range(n_ensemble)])
    settings = SiftSettings(opts, sd_threshold, max_sifts)

    residue = x.copy()
    imfs: list[np.ndarray] = []
    total_energy = float(np.sum(x * x))
    with open_kernels(jobs) as kernels:
        noises = kernels.emd_rows(draws, t, k_max + 1, settings).imfs  # (n_ensemble, k_max + 1, n), zero-padded
        while len(imfs) < k_max:
            if _is_exhausted(residue, total_energy):
                break
            new_residue = _ceemdan_stage(kernels, residue, noises[:, len(imfs)], noise_std, t, settings)
            mode = residue - new_residue
            if _made_no_progress(mode, residue):
                break
            imfs.append(mode)
            residue = new_residue

    stacked = np.vstack(imfs) if imfs else np.empty((0, x.size))
    return EnsembleResult(np.ldexp(stacked, ex), np.ldexp(residue, ex), None, n_ensemble)
