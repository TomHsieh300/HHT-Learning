"""Empirical Mode Decomposition (EMD), NumPy-only reference implementation.

x(t) = sum_k imf_k(t) + residue(t)

Design choices (each one is a knob worth understanding):

* Extrema: strict local maxima/minima of the samples. A plateau counts as one
  extremum located at its LAST sample. Endpoints are never extrema.
* Envelopes: natural cubic spline through the extrema, after mirror-extending
  the extrema about both endpoints to tame the end effect.
* Stopping criterion for sifting: the normalised-energy "SD" criterion,
      SD = sum(mean_envelope**2) / sum(h**2)  <  sd_threshold,
  plus a hard cap on the number of sifts. Because h_new = h - mean_envelope,
  this equals sum((h - h_new)**2) / sum(h**2): a ratio of sums, not Huang's
  (1998) SD, which sums the pointwise ratios (h - h_new)**2 / h**2. The two
  are different statistics, so Huang's 0.2-0.3 thresholds do not carry over.
* Stopping criterion for decomposition: the residue has fewer than 3 extrema
  (essentially monotonic), or max_imfs is reached.

Optional variations (the defaults reproduce the behaviour above exactly):

* ``stopping="rilling"``: the stopping rule described by Rilling, Flandrin and
  Goncalves (NSIP 2003): the numbers of extrema and of zero crossings differ by
  at most one, and the two-threshold mean test holds, where
  sigma(t) = |m(t)| / a(t) with the mode amplitude a(t) = (e_max(t) - e_min(t)) / 2.
  The mean test is sigma < theta1 on a fraction (1 - alpha) of the samples and
  sigma < theta2 everywhere (sigma is infinite where the envelopes touch or cross).
* ``boundary="none"``: no mirror extension; the spline through the raw extrema
  is extended beyond its outermost knots.
* ``interpolation="linear"``: piecewise-linear envelopes instead of splines.
"""

from __future__ import annotations

from typing import NamedTuple

from numpy.typing import ArrayLike

import numpy as np

from ._input import as_count, as_signal, as_times, in_units
from ._kernels import SiftSettings, open_kernels, sum_squares
from .options import DEFAULT_MAX_SIFTS, DEFAULT_SD_THRESHOLD, Boundary, EMDOptions, Interpolation, Stopping
from .spline import reference_spline

# Each of these has a twin of the same name in the C core (_c/); tests/test_constants.py keeps them equal.
MIN_EXTREMA = 3  # fewer extrema than this and a signal is monotonic for EMD's purpose
MIRRORED = 2  # extrema mirrored about each end of the record
EXHAUSTED_ENERGY = 1e-24  # a residue below this share of the signal's energy is rounding noise
NO_PROGRESS_ENERGY = 1e-20  # an IMF below this share of the residue's energy is rounding noise


class EMDResult(NamedTuple):
    imfs: np.ndarray  # shape (n_imfs, n_samples), fastest oscillation first
    residue: np.ndarray  # shape (n_samples,)
    n_sifts: list[int]  # sifting iterations used by each IMF


def find_extrema(x) -> tuple[np.ndarray, np.ndarray]:
    """Return (maxima_idx, minima_idx) of interior local extrema of x."""
    return open_kernels().find_extrema(as_signal(x))


def reference_find_extrema(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """find_extrema in NumPy (the reference kernel)."""
    empty = np.empty(0, dtype=np.intp)
    if x.size < 3:
        return empty, empty

    s = np.sign(np.diff(x))  # s[i] = sign of x[i+1] - x[i]
    nonzero = s != 0
    if not nonzero.any():
        return empty, empty
    # Forward-fill zero slopes with the previous non-zero slope so a plateau
    # inherits the direction it was entered with. Leading zeros stay zero.
    last_nz = np.maximum.accumulate(np.where(nonzero, np.arange(s.size), 0))
    s = s[last_nz]

    maxima = np.nonzero((s[:-1] > 0) & (s[1:] < 0))[0] + 1
    minima = np.nonzero((s[:-1] < 0) & (s[1:] > 0))[0] + 1
    return maxima, minima


def _mirror_extend(t: np.ndarray, idx: np.ndarray, x: np.ndarray, n_mirror: int = MIRRORED):
    """Knots (position, value) of the extrema, padded by mirroring about the ends."""
    pos = t[idx]
    val = x[idx]

    left = np.nonzero(pos > t[0])[0][:n_mirror]
    right = np.nonzero(pos < t[-1])[0][-n_mirror:]

    left_pos = (2.0 * t[0] - pos[left])[::-1]
    left_val = val[left][::-1]
    right_pos = (2.0 * t[-1] - pos[right])[::-1]
    right_val = val[right][::-1]

    return (
        np.concatenate([left_pos, pos, right_pos]),
        np.concatenate([left_val, val, right_val]),
    )


def _envelope(
    t: np.ndarray,
    x: np.ndarray,
    idx: np.ndarray,
    opts: EMDOptions = EMDOptions(),  # frozen, so a shared default is safe
) -> np.ndarray:
    if opts.boundary == "mirror":
        kx, ky = _mirror_extend(t, idx, x)
    else:  # "none": raw extrema only
        kx, ky = t[idx], x[idx]
        if kx.size < 2:  # nothing to interpolate: hold the single value
            return np.full(t.shape, ky[0] if ky.size else 0.0)
    if opts.interpolation == "linear":
        return _linear(kx, ky, t)
    return reference_spline(kx, ky, t)


def _linear(kx: np.ndarray, ky: np.ndarray, t: np.ndarray) -> np.ndarray:
    """The piecewise-linear interpolant through (kx, ky) at t, held constant beyond the end knots.

    Written out rather than np.interp, which is compiled with fused multiply-add on some platforms (arm64 macOS):
    each operation here rounds on its own, as in the C core (built with -ffp-contract=off), so the two agree to the
    last bit on every platform, and the sift counts, which a last-bit difference can change, agree with them.
    """
    i = np.clip(np.searchsorted(kx, t, side="right") - 1, 0, kx.size - 2)
    inside = ky[i] + (ky[i + 1] - ky[i]) / (kx[i + 1] - kx[i]) * (t - kx[i])
    return np.where(t <= kx[0], ky[0], np.where(t >= kx[-1], ky[-1], inside))


def _is_exhausted(residue: np.ndarray, total_energy: float) -> bool:
    """True when the residue is monotonic (< MIN_EXTREMA extrema) or only rounding noise is left."""
    maxima, minima = reference_find_extrema(residue)
    return bool(
        maxima.size + minima.size < MIN_EXTREMA
        or float(sum_squares(residue)) <= EXHAUSTED_ENERGY * total_energy
    )


def _made_no_progress(mode: np.ndarray, residue: np.ndarray) -> bool:
    """True when sifting collapsed to rounding noise.

    The residue is then already as simple as EMD can make it. Without this guard
    a smooth residue that still has >= 3 tiny wiggles would loop forever.
    """
    return float(sum_squares(mode)) <= NO_PROGRESS_ENERGY * float(sum_squares(residue))


def _sd_converged(h: np.ndarray, mean: np.ndarray, sd_threshold: float) -> bool:
    """The SD test (a ratio-of-sums variant of Huang's): the mean envelope carries a negligible share of h's energy."""
    energy = float(sum_squares(h))
    sd = float(sum_squares(mean)) / energy if energy > 0.0 else 0.0
    return sd < sd_threshold


def _zero_crossings(h: np.ndarray) -> int:
    """Sign changes between successive nonzero samples: a run of zeros between a positive and a negative sample is
    one crossing, a zero touched without a change of sign is none. The signs are compared, not the products, which
    underflow to zero for tiny values."""
    s = np.sign(h)
    s = s[s != 0]
    return int(np.count_nonzero(s[:-1] != s[1:]))


def _rilling_converged(
    h: np.ndarray, upper: np.ndarray, lower: np.ndarray, n_extrema: int, opts: EMDOptions
) -> bool:
    """Rilling-Flandrin test, sigma = |mean| / amplitude (see the module docstring)."""
    mean = 0.5 * (upper + lower)
    amp = 0.5 * (upper - lower)
    with np.errstate(divide="ignore", invalid="ignore"):
        sigma = np.where(amp > 0.0, np.abs(mean) / amp, np.inf)
    n_zc = _zero_crossings(h)
    return bool(
        abs(n_extrema - n_zc) <= 1
        and np.mean(sigma < opts.theta1) >= 1.0 - opts.alpha
        and np.all(sigma < opts.theta2)
    )


def _sift(
    t: np.ndarray,
    x: np.ndarray,
    sd_threshold: float,
    max_sifts: int,
    opts: EMDOptions,
):
    """Extract one IMF from x. Returns (imf, number_of_sifts_done)."""
    h = x.copy()
    done = 0
    for _ in range(max_sifts):
        maxima, minima = reference_find_extrema(h)
        if maxima.size + minima.size < MIN_EXTREMA:
            break
        upper = _envelope(t, h, maxima, opts)
        lower = _envelope(t, h, minima, opts)
        mean = 0.5 * (upper + lower)
        if opts.stopping == "rilling":
            converged = _rilling_converged(h, upper, lower, maxima.size + minima.size, opts)
        else:
            converged = _sd_converged(h, mean, sd_threshold)
        h = h - mean
        done += 1
        if converged:
            break
    return h, done


def emd(
    x: ArrayLike,
    t: ArrayLike | None = None,
    max_imfs: int | None = None,
    sd_threshold: float = DEFAULT_SD_THRESHOLD,
    max_sifts: int = DEFAULT_MAX_SIFTS,
    stopping: Stopping = EMDOptions.stopping,
    theta1: float = EMDOptions.theta1,
    theta2: float = EMDOptions.theta2,
    alpha: float = EMDOptions.alpha,
    boundary: Boundary = EMDOptions.boundary,
    interpolation: Interpolation = EMDOptions.interpolation,
) -> EMDResult:
    """Decompose x into IMFs plus a residue.

    Parameters
    ----------
    x : 1-D signal.
    t : sample times (strictly increasing). Defaults to 0, 1, 2, ...
        Passing real times allows uneven sampling.
    max_imfs : stop after this many IMFs (None = until the residue is monotonic).
    sd_threshold : sifting stops when the SD criterion drops below this value.
    max_sifts : hard cap on sifting iterations per IMF.
    stopping : "sd" (default; uses sd_threshold) or "rilling" (uses theta1,
        theta2, alpha; sd_threshold is then ignored).
    theta1, theta2, alpha : thresholds of the "rilling" criterion. Sifting stops
        when |#extrema - #zero crossings| <= 1, sigma < theta1 on at least a
        fraction 1 - alpha of the samples and sigma < theta2 on all of them.
    boundary : "mirror" (default) mirrors the extrema about both endpoints;
        "none" uses the raw extrema only and extrapolates the spline beyond the
        outermost extrema. On clean signals it can give smaller end errors than
        "mirror", but on noisy data the extrapolation can produce very large end
        errors, so "mirror" is the safer default (see docs/emd_algorithms.md).
    interpolation : "cubic" (default, natural cubic spline) or "linear".
    """
    settings = SiftSettings(EMDOptions(stopping, theta1, theta2, alpha, boundary, interpolation), sd_threshold, max_sifts)
    max_imfs = None if max_imfs is None else as_count(max_imfs, "max_imfs", 1)
    x = as_signal(x)
    x, t, ex = in_units(x, as_times(t, x))
    done = _emd_in_chunks(open_kernels(), x, t, max_imfs, settings)
    return EMDResult(np.ldexp(done.imfs, ex), np.ldexp(done.residue, ex), done.n_sifts)


def _default_chunk(n: int) -> int:
    """IMFs asked of the kernels per call when the number is not limited: about log2(n), the usual count."""
    return max(4, int(np.log2(max(n, 2))))


def _emd_in_chunks(kernels, x: np.ndarray, t: np.ndarray, max_imfs: int | None, settings: SiftSettings) -> EMDResult:
    """EMD of x, asking the kernels for a few IMFs at a time so that no buffer is sized by an unknown count."""
    residue, energy = x, None
    imfs: list[np.ndarray] = []
    n_sifts: list[int] = []
    while max_imfs is None or len(imfs) < max_imfs:
        want = _default_chunk(x.size) if max_imfs is None else min(_default_chunk(x.size), max_imfs - len(imfs))
        got = kernels.emd_rows(residue[None, :], t, want, settings, energy)
        found = int(got.counts[0])
        imfs.extend(got.imfs[0, :found])
        n_sifts.extend(int(s) for s in got.n_sifts[0, :found])
        residue, energy = got.residue[0], got.energy
        if found < want:
            break
    stacked = np.vstack(imfs) if imfs else np.empty((0, x.size))
    return EMDResult(stacked, residue.copy(), n_sifts)
