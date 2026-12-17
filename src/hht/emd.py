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
  this equals sum((h - h_new)**2) / sum(h**2), the successive-iterate form of
  Huang's SD.
* Stopping criterion for decomposition: the residue has fewer than 3 extrema
  (essentially monotonic), or max_imfs is reached.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from .spline import natural_cubic_spline


class EMDResult(NamedTuple):
    imfs: np.ndarray  # shape (n_imfs, n_samples), fastest oscillation first
    residue: np.ndarray  # shape (n_samples,)
    n_sifts: list[int]  # sifting iterations used by each IMF


def find_extrema(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (maxima_idx, minima_idx) of interior local extrema of x."""
    x = np.asarray(x, dtype=float)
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


def _mirror_extend(t: np.ndarray, idx: np.ndarray, x: np.ndarray, n_mirror: int = 2):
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


def _envelope(t: np.ndarray, x: np.ndarray, idx: np.ndarray) -> np.ndarray:
    kx, ky = _mirror_extend(t, idx, x)
    return natural_cubic_spline(kx, ky, t)


def _sift(t: np.ndarray, x: np.ndarray, sd_threshold: float, max_sifts: int):
    """Extract one IMF from x. Returns (imf, number_of_sifts_done)."""
    h = x.copy()
    done = 0
    for _ in range(max_sifts):
        maxima, minima = find_extrema(h)
        if maxima.size + minima.size < 3:
            break
        mean = 0.5 * (_envelope(t, h, maxima) + _envelope(t, h, minima))
        energy = float(np.sum(h * h))
        sd = float(np.sum(mean * mean)) / energy if energy > 0.0 else 0.0
        h = h - mean
        done += 1
        if sd < sd_threshold:
            break
    return h, done


def emd(
    x,
    t=None,
    max_imfs: int | None = None,
    sd_threshold: float = 0.05,
    max_sifts: int = 100,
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
    """
    x = np.asarray(x, dtype=float)
    if x.ndim != 1:
        raise ValueError("x must be 1-D")
    if not np.all(np.isfinite(x)):
        raise ValueError("x contains NaN or inf")
    t = np.arange(x.size, dtype=float) if t is None else np.asarray(t, dtype=float)
    if t.shape != x.shape:
        raise ValueError("t and x must have the same shape")

    total_energy = float(np.sum(x * x))
    residue = x.copy()
    imfs: list[np.ndarray] = []
    n_sifts: list[int] = []

    while max_imfs is None or len(imfs) < max_imfs:
        maxima, minima = find_extrema(residue)
        if maxima.size + minima.size < 3:
            break
        if float(np.sum(residue * residue)) <= 1e-24 * total_energy:
            break
        imf, done = _sift(t, residue, sd_threshold, max_sifts)
        # No progress: sifting collapsed to rounding noise, so the residue is
        # already as simple as EMD can make it. Without this guard a smooth
        # residue that still has >= 3 tiny wiggles would loop forever.
        if float(np.sum(imf * imf)) <= 1e-20 * float(np.sum(residue * residue)):
            break
        imfs.append(imf)
        n_sifts.append(done)
        residue = residue - imf

    stacked = np.vstack(imfs) if imfs else np.empty((0, x.size))
    return EMDResult(stacked, residue, n_sifts)
