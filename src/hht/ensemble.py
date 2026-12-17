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

from typing import NamedTuple

import numpy as np

from .emd import EMD_OPTION_NAMES, _sift, _validate_options, emd, find_extrema


class EnsembleResult(NamedTuple):
    imfs: np.ndarray  # (n_imfs, n_samples), ensemble-averaged, fastest first
    residue: np.ndarray  # (n_samples,)
    imfs_std: np.ndarray | None  # (n_imfs, n_samples) spread over trials (EEMD/CEEMD), else None
    n_trials: int  # number of decompositions that were averaged


def _check(x, t, n_ensemble, noise_std):
    x = np.asarray(x, dtype=float)
    if x.ndim != 1:
        raise ValueError("x must be 1-D")
    if x.size < 8:
        raise ValueError("x needs at least 8 samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("x contains NaN or inf")
    t = np.arange(x.size, dtype=float) if t is None else np.asarray(t, dtype=float)
    if t.shape != x.shape:
        raise ValueError("t and x must have the same shape")
    if n_ensemble < 1:
        raise ValueError("n_ensemble must be at least 1")
    if not noise_std >= 0:
        raise ValueError("noise_std must be non-negative")
    return x, t


def _default_max_imfs(n: int) -> int:
    return max(1, int(np.floor(np.log2(n))) - 1)


def eemd(
    x,
    t=None,
    n_ensemble: int = 100,
    noise_std: float = 0.2,
    *,
    complementary: bool = False,
    max_imfs: int | None = None,
    seed=None,
    sd_threshold: float = 0.05,
    max_sifts: int = 100,
    emd_options: dict | None = None,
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
    emd_options : optional dict of extra keyword arguments for every inner EMD:
        any of stopping, theta1, theta2, alpha, boundary, interpolation (see emd).

    Returns an EnsembleResult. `residue` is the average of the trials' residues;
    `imfs.sum(0) + residue` equals x up to the averaged noise (EEMD) or up to
    rounding (CEEMD). `imfs_std` is the standard deviation of each IMF over the
    trials, a (noisy) indication of how stable each mode is.
    """
    x, t = _check(x, t, n_ensemble, noise_std)
    opts = _check_emd_options(emd_options)
    rng = np.random.default_rng(seed)
    k_max = _default_max_imfs(x.size) if max_imfs is None else int(max_imfs)
    if k_max < 1:
        raise ValueError("max_imfs must be at least 1")
    scale = noise_std * float(np.std(x))
    signs = (1.0, -1.0) if complementary else (1.0,)

    total = np.zeros((k_max, x.size))
    total_sq = np.zeros((k_max, x.size))
    res_sum = np.zeros(x.size)
    n_trials = 0
    for _ in range(n_ensemble):
        w = scale * rng.standard_normal(x.size)
        for s in signs:
            r = emd(x + s * w, t=t, max_imfs=k_max, sd_threshold=sd_threshold, max_sifts=max_sifts, **opts)
            m = r.imfs.shape[0]
            total[:m] += r.imfs
            total_sq[:m] += r.imfs**2
            res_sum += r.residue
            n_trials += 1

    mean = total / n_trials
    var = np.maximum(total_sq / n_trials - mean**2, 0.0)
    return EnsembleResult(mean, res_sum / n_trials, np.sqrt(var), n_trials)


def _check_emd_options(emd_options) -> dict:
    """Validate the optional inner-EMD keywords shared by eemd and ceemdan."""
    opts = dict(emd_options or {})
    unknown = set(opts) - set(EMD_OPTION_NAMES)
    if unknown:
        raise ValueError(f"unknown emd_options {sorted(unknown)}; allowed: {list(EMD_OPTION_NAMES)}")
    _validate_options(
        opts.get("stopping", "sd"), opts.get("theta1", 0.05), opts.get("theta2", 0.5),
        opts.get("alpha", 0.05), opts.get("boundary", "mirror"), opts.get("interpolation", "cubic"),
    )
    return opts


def _noise_modes(w: np.ndarray, t: np.ndarray, k_max: int, sd_threshold: float, max_sifts: int, opts: dict):
    """First k_max EMD modes of the noise w, zero-padded to exactly k_max rows."""
    r = emd(w, t=t, max_imfs=k_max, sd_threshold=sd_threshold, max_sifts=max_sifts, **opts)
    out = np.zeros((k_max, w.size))
    out[: r.imfs.shape[0]] = r.imfs
    return out


def ceemdan(
    x,
    t=None,
    n_ensemble: int = 100,
    noise_std: float = 0.2,
    *,
    max_imfs: int | None = None,
    seed=None,
    sd_threshold: float = 0.05,
    max_sifts: int = 100,
    emd_options: dict | None = None,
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
    `emd_options` takes the same extra keywords as in eemd.
    """
    x, t = _check(x, t, n_ensemble, noise_std)
    opts = _check_emd_options(emd_options)
    rng = np.random.default_rng(seed)
    k_max = _default_max_imfs(x.size) if max_imfs is None else int(max_imfs)
    if k_max < 1:
        raise ValueError("max_imfs must be at least 1")

    noises = [
        _noise_modes(rng.standard_normal(x.size), t, k_max + 1, sd_threshold, max_sifts, opts)
        for _ in range(n_ensemble)
    ]

    def noise_term(i: int, k: int, sigma: float) -> np.ndarray:
        e = noises[i][k]
        s = float(np.std(e))
        return np.zeros(x.size) if s == 0.0 else (sigma / s) * e

    residue = x.copy()
    imfs: list[np.ndarray] = []
    total_energy = float(np.sum(x * x))
    while len(imfs) < k_max:
        maxima, minima = find_extrema(residue)
        if maxima.size + minima.size < 3 or float(np.sum(residue**2)) <= 1e-24 * total_energy:
            break
        sigma = noise_std * float(np.std(residue))
        k = len(imfs)
        mean_local = np.zeros(x.size)
        for i in range(n_ensemble):
            y = residue + noise_term(i, k, sigma)
            h, _ = _sift(t, y, sd_threshold, max_sifts, **opts)
            mean_local += y - h
        new_residue = mean_local / n_ensemble
        mode = residue - new_residue
        if float(np.sum(mode**2)) <= 1e-20 * float(np.sum(residue**2)):
            break
        imfs.append(mode)
        residue = new_residue

    stacked = np.vstack(imfs) if imfs else np.empty((0, x.size))
    return EnsembleResult(stacked, residue, None, n_ensemble)
