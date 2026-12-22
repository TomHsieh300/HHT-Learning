"""Following one IMF over many noise-assisted decompositions of a window: post-processing, the frequency from the
phase over a lag, and the repeated CEEMD of Hsieh & Chou (2020, sec. 3).

A single CEEMD is one draw of a random process: its IMFs, and the frequency read from the one that carries an
oscillation, change with the noise. Repeating the CEEMD many times with different noise and following the same IMF
in each gives the mean frequency and its spread over the repeats. ``repeat_ceemd`` does that for all repeats at
once on the kernels (the compiled core when it is built), so that 10**3 repeats of a window take seconds; the
tutorial docs/realtime_hht.md measures what it costs and what it gives.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from numpy.typing import ArrayLike

from ._follow import phase_rate as _phase_rate
from ._input import as_count, as_finite, as_jobs, as_noise_std, as_positive, as_signal, as_times, unit_exponent, unit_exponents
from ._kernels import FOLLOW_RULES, FollowSettings, SiftSettings, open_kernels
from ._noise import default_max_imfs, noise_draws, noisy_trials
from .options import DEFAULT_MAX_SIFTS, DEFAULT_SD_THRESHOLD, EMDOptions

__all__ = ["FOLLOW_RULES", "RepeatResult", "phase_rate", "postprocess", "repeat_ceemd"]

_SIFT = SiftSettings(EMDOptions(), DEFAULT_SD_THRESHOLD, DEFAULT_MAX_SIFTS)  # the EMD of emd()'s defaults


class RepeatResult(NamedTuple):
    """The IMF followed in every repeat. Where ``found`` is False no component of the repeat had its median frequency
    in the band, and the other entries of that repeat are zero."""

    found: np.ndarray  # (repeats,) bool
    component: np.ndarray  # (repeats,) int: the row of the chosen IMF among the (post-processed) components
    freq: np.ndarray  # (repeats, n) its frequency, in the unit of 1 / t (Hz for t in seconds)
    amp: np.ndarray  # (repeats, n) its instantaneous amplitude, in the unit of x
    medians: np.ndarray  # (repeats,) median of freq over the window


def phase_rate(phase: ArrayLike, dt: float, lag: int) -> np.ndarray:
    """Frequency from an unwrapped phase (radians) by a difference over ``lag`` samples: centred inside, one-sided
    at the ends, over the last axis.

    At the last sample only the past is available, so the estimate there is a backward difference over lag/2
    samples, which lags the true one. The unit is that of 1 / dt. The difference never reaches past the ends: a lag
    of the length of the record or more gives its average frequency at every sample.
    """
    p = np.asarray(phase, dtype=float)
    if p.ndim < 1 or p.shape[-1] < 2:
        raise ValueError("phase must have at least 2 samples along its last axis")
    if not np.all(np.isfinite(p)):
        raise ValueError("phase contains NaN or inf")
    dt = as_positive(dt, "dt")
    return _phase_rate(p, dt, as_count(lag, "lag", 2))


def _postprocess_rows(kernels, average: np.ndarray, t: np.ndarray) -> np.ndarray:
    """postprocess of every entry of a (repeats, K, n) batch at once, on the kernels."""
    repeats, k_max, n = average.shape
    out = np.empty((repeats, k_max + 1, n))
    carry = np.zeros((repeats, n))
    for i in range(k_max):
        y = average[:, i] + carry
        out[:, i] = kernels.emd_rows(y, t, 1, _SIFT).imfs[:, 0]  # zeros where y has no IMF
        carry = y - out[:, i]
    out[:, k_max] = carry
    return out


def postprocess(imfs: ArrayLike, t: ArrayLike | None = None) -> np.ndarray:
    """Post-processing EMD of ensemble averages: make every component an IMF again.

    An average of IMFs need not be an IMF. Going from the fastest component to the slowest, the first IMF (by
    ``emd`` with its defaults) of the component plus what the previous ones left over is kept as the component,
    and the rest is carried to the next one. What is left after the last component is returned as one more row,
    so the rows add up to the sum of the input. A component that held a leak of a faster mode therefore gives two
    rows, and the later modes move one row down (docs/ensemble_emd.md, section 8).

    imfs : (K, n) components, fastest first; or a (repeats, K, n) batch, each entry post-processed on its own.
    t : sample times, as in :func:`hht.emd`.
    Returns (K + 1, n), or (repeats, K + 1, n) for a batch.
    """
    a = np.asarray(imfs, dtype=float)
    if a.ndim not in (2, 3):
        raise ValueError("imfs must be 2-D (K, n) or 3-D (repeats, K, n)")
    if a.shape[-2] < 1 or a.shape[-1] < 1:
        raise ValueError("imfs needs at least one component of at least one sample")
    if not np.all(np.isfinite(a)):
        raise ValueError("imfs contains NaN or inf")
    batch = a if a.ndim == 3 else a[None]
    t = as_times(t, batch[0, 0])
    ex, et = unit_exponents(batch, t)  # in units, as emd works (exact: powers of two)
    with open_kernels() as kernels:
        out = np.ldexp(_postprocess_rows(kernels, np.ldexp(batch, -ex), np.ldexp(t, -et)), ex)
    return out if a.ndim == 3 else out[0]


def _band(band) -> tuple[float, float]:
    try:
        low, high = (float(b) for b in band)
    except (TypeError, ValueError):
        low = high = float("nan")
    if not (np.isfinite(low) and np.isfinite(high) and low <= high):
        raise ValueError(f"band must be two finite frequencies, low <= high, not {band!r}")
    return low, high


def _children(seed, repeats: int) -> list:
    """The seeds of the repeats: children of SeedSequence(seed) for None or an int, of a copy of a SeedSequence
    (spawn counts the children it gave, so spawning from the caller's own would make the next run differ), or
    generators spawned by a Generator, which moves on as it does with every use."""
    if isinstance(seed, np.random.Generator):
        return list(seed.spawn(repeats))
    if isinstance(seed, np.random.SeedSequence):
        seed = np.random.SeedSequence(
            seed.entropy, spawn_key=seed.spawn_key, pool_size=seed.pool_size, n_children_spawned=seed.n_children_spawned
        )
        return seed.spawn(repeats)
    try:
        return np.random.SeedSequence(seed).spawn(repeats)
    except TypeError:
        raise ValueError(f"seed must be None, an int, a SeedSequence or a Generator, not {seed!r}") from None


def _window(x, t) -> tuple[np.ndarray, np.ndarray, float]:
    x = as_signal(x, min_samples=8)
    t = as_times(t, x)
    dt = float(t[1] - t[0])
    if not np.allclose(np.diff(t), dt, rtol=1e-6, atol=0.0):  # the frequency is read with one dt
        raise ValueError("t must be evenly spaced")
    return x, t, dt


def _ceemd_rows(kernels, x: np.ndarray, t: np.ndarray, children, n_ensemble: int, noise_std: float) -> np.ndarray:
    """The CEEMD averages of x for each child seed, all trials in one batch: (repeats, K, n).

    Repeat r is eemd(x, t, n_ensemble, noise_std, complementary=True, seed=children[r]) before eemd drops the rows
    no trial produced: the same draws in the same order, and the average taken in trial order.
    """
    n, k_max = x.size, default_max_imfs(x.size)
    noise = np.array([noise_draws(np.random.default_rng(c), n_ensemble, x, noise_std) for c in children])
    trials = noisy_trials(x, noise, (1.0, -1.0))  # per repeat: +w, -w of draw 0, then of draw 1, ...
    done = kernels.emd_rows(trials, t, k_max, _SIFT).imfs.reshape(len(children), 2 * n_ensemble, k_max, n)
    average = np.zeros((len(children), k_max, n))
    for trial in range(2 * n_ensemble):
        average += done[:, trial]
    return average / (2 * n_ensemble)


def repeat_ceemd(
    x: ArrayLike,
    t: ArrayLike | None = None,
    *,
    band: tuple[float, float],
    reference: float,
    repeats: int = 1000,
    n_ensemble: int = 10,
    noise_std: float = 0.2,
    rule: str = "continuity",
    lag: int = 48,
    post: bool = True,
    seed=None,
    n_jobs: int = 1,
    chunk: int = 64,
) -> RepeatResult:
    """Repeat the CEEMD of the window x ``repeats`` times with different noise, and follow one IMF in each.

    Every repeat is a complete CEEMD (``eemd`` with ``complementary=True``: n_ensemble draws of white noise of
    standard deviation noise_std * std(x), each used as +w and -w), followed, if ``post``, by :func:`postprocess`.
    Then the IMF to follow is chosen among the components whose median instantaneous frequency lies in ``band``:
    the one nearest to ``reference`` (rule "continuity"), or the most energetic (rule "energy"). Its frequency is
    read from the phase of its analytic signal by :func:`phase_rate` over ``lag`` samples, and its amplitude is the
    modulus of the analytic signal.

    The noise of repeat r comes from the r-th child of ``numpy.random.SeedSequence(seed)``, so a run is
    reproducible and no two repeats share a draw. The repeats are computed ``chunk`` at a time on the kernels (the
    compiled core when it is built) with ``n_jobs`` workers (-1 for all cores); neither changes the result.

    x, t : the window: at least 8 samples, evenly spaced (t defaults to 0, 1, 2, ...).
    band, reference : in the unit of 1 / t.
    Returns a RepeatResult with one entry per repeat.
    """
    x, t, dt = _window(x, t)
    repeats = as_count(repeats, "repeats", 1)
    n_ensemble = as_count(n_ensemble, "n_ensemble", 1)
    chunk = as_count(chunk, "chunk", 1)
    noise_std = as_noise_std(noise_std)
    lag = as_count(lag, "lag", 2)
    if rule not in FOLLOW_RULES:
        raise ValueError(f"rule must be one of {FOLLOW_RULES}, not {rule!r}")
    if not isinstance(post, (bool, np.bool_)):
        raise ValueError(f"post must be True or False, not {post!r}")
    settings = FollowSettings(dt, as_finite(reference, "reference"), _band(band), rule, lag)
    jobs = as_jobs(n_jobs)

    ex = unit_exponent(float(np.max(np.abs(x))))  # the decomposition in units, as emd works (exact: a power of two)
    et = unit_exponent(dt)
    xu, tu = np.ldexp(x, -ex), np.ldexp(t, -et)
    children = _children(seed, repeats)
    parts = []
    with open_kernels(jobs) as kernels:
        for start in range(0, repeats, chunk):
            rows = _ceemd_rows(kernels, xu, tu, children[start : start + chunk], n_ensemble, noise_std)
            if post:
                rows = _postprocess_rows(kernels, rows, tu)
            parts.append(kernels.follow_rows(np.ldexp(rows, ex), settings))
    return RepeatResult(*(np.concatenate([getattr(p, f) for p in parts]) for f in RepeatResult._fields))
