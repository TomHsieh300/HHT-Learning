"""Hilbert spectrum and marginal spectrum.

Given IMFs c_k(t) with instantaneous amplitude a_k(t) and frequency f_k(t), the
Hilbert spectrum is the time-frequency distribution

    H(f, t) = sum_k  a_k(t)^p   evaluated at  f = f_k(t),

with p = 2 (energy, the default) or p = 1 (amplitude). It is built by binning
every (f_k(t), a_k(t)^p) sample into a grid.

Normalisation. H is returned as a DENSITY in both frequency and time, so that

    marginal h(f) = sum_t H(f, t) * dt_j          (see marginal_spectrum)
    sum_f h(f) * df = sum over valid samples of a^p / fs,

i.e. for p = 2 the integral of the marginal spectrum is the total energy
(time-integrated squared amplitude) of the IMFs that fell inside the grid.

Honesty about what is dropped. An instantaneous frequency is only meaningful for
a genuine IMF. Samples whose frequency is NaN, negative, or outside
[fmin, fmax) cannot be placed on the grid and are EXCLUDED. The fraction of
weight excluded is returned as `dropped`; a large value means the input was
not a clean set of IMFs (or the grid does not cover the signal). Trim the ends
with `trim`: the first and last few cycles of each IMF are affected by the end
effect of both EMD and the FFT-based Hilbert transform.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from numpy.typing import ArrayLike

from ._input import as_count, as_finite, as_positive, as_rate, as_real
from .analytic import instantaneous_frequency


class HilbertSpectrum(NamedTuple):
    spectrum: np.ndarray  # (n_freq, n_time), density per unit frequency and time
    freq: np.ndarray  # (n_freq,) bin centres
    time: np.ndarray  # (n_time,) mean time of the samples in each bin
    df: float  # frequency-bin width
    dt: np.ndarray  # (n_time,) time-bin widths (last bin may be shorter)
    dropped: float  # fraction of the total weight that could not be placed


def _as_imf_matrix(imfs: ArrayLike) -> np.ndarray:
    x = np.asarray(imfs, dtype=float)
    if x.ndim == 1:
        x = x[None, :]
    if x.ndim != 2:
        raise ValueError("imfs must be 1-D or 2-D (n_imfs, n_samples)")
    return x


def _check_spectrum_arguments(n, fmin, fmax, n_freq, trim, power) -> None:
    if not (np.isfinite(fmin) and np.isfinite(fmax)):
        raise ValueError("fmin and fmax must be finite")
    if not fmax > fmin:
        raise ValueError("fmax must be greater than fmin")
    as_count(n_freq, "n_freq", 1)
    if as_count(trim, "trim", 0) * 2 >= n:
        raise ValueError("trim must satisfy 0 <= trim and 2*trim < n_samples")
    as_positive(power, "power")


# The grid is filled sparsely when it has more than this many cells per sample
# placed. With one time bin per sample (n_time=None) it has n_freq cells per
# sample, and a dense pass per IMF over all of them is most of the cost.
_SPARSE_RATIO = 16


def _add_dense(grid: np.ndarray, flat: np.ndarray, weights: np.ndarray) -> None:
    """grid[c] += the sum of the weights whose flat index is c, one pass over the whole grid."""
    grid += np.bincount(flat, weights=weights, minlength=grid.size)


def _add_sparse(grid: np.ndarray, flat: np.ndarray, weights: np.ndarray) -> None:
    """The same sums, touching only the cells that receive a weight.

    Each cell's weights are added in the same order as in _add_dense, and a cell
    that receives none is left alone (adding 0.0 would not change it), so the
    result is bit-for-bit the same.
    """
    cells, inverse = np.unique(flat, return_inverse=True)
    grid[cells] += np.bincount(inverse, weights=weights, minlength=cells.size)


def _add_to_grid(grid: np.ndarray, flat: np.ndarray, weights: np.ndarray) -> None:
    add = _add_sparse if grid.size > _SPARSE_RATIO * flat.size else _add_dense
    add(grid, flat, weights)


def _time_blocks(n: int, n_time: int) -> tuple[int, int]:
    """(number of time bins, samples per bin) when n samples go into n_time bins."""
    if not 1 <= n_time <= n:
        raise ValueError("n_time must be between 1 and the number of samples")
    block = -(-n // n_time)  # ceil: samples per time bin
    return -(-n // block), block


def hilbert_spectrum(
    imfs: ArrayLike,
    fs: float = 1.0,
    *,
    n_freq: int = 128,
    fmin: float = 0.0,
    fmax: float | None = None,
    n_time: int | None = None,
    power: float = 2.0,
    trim: int = 0,
    t0: float = 0.0,
) -> HilbertSpectrum:
    """Build the Hilbert spectrum of one or more IMFs.

    Parameters
    ----------
    imfs : array of shape (K, N), or (N,) for a single IMF. Uniformly sampled.
        Do not pass a raw multi-component signal (see module docstring).
    fs : sampling rate. Frequencies are in the same time unit (fs in Hz -> Hz).
    n_freq : number of linear frequency bins covering [fmin, fmax).
    fmin, fmax : frequency range; fmax defaults to the Nyquist frequency fs / 2.
    n_time : number of time bins. None keeps one bin per sample, which makes a
        dense (n_freq, N) array. Give a smaller value for long records.
    power : exponent p of the amplitude weight a**p (2 = energy, 1 = amplitude).
    trim : samples excluded at each end of every IMF (end effect).
    t0 : time of the first sample.
    """
    x = _as_imf_matrix(imfs)
    n_imf, n = x.shape
    fs = as_rate(fs)
    power, t0 = as_positive(power, "power"), as_finite(t0, "t0")
    fmin, fmax = as_real(fmin, "fmin"), fs / 2.0 if fmax is None else as_real(fmax, "fmax")
    _check_spectrum_arguments(n, fmin, fmax, n_freq, trim, power)
    n_time, block = _time_blocks(n, n if n_time is None else as_count(n_time, "n_time", 1))
    starts = np.arange(n_time) * block
    counts = np.minimum(block, n - starts)

    df = (fmax - fmin) / n_freq
    grid = np.zeros(n_freq * n_time)
    total = 0.0
    placed = 0.0
    sample_bin = np.arange(n) // block
    keep = np.zeros(n, dtype=bool)
    keep[trim : n - trim] = True

    for k in range(n_imf):
        r = instantaneous_frequency(x[k], fs)
        w = r.amplitude**power
        f = r.frequency
        total += float(np.sum(w[keep]))
        ok = keep & np.isfinite(f) & (f >= fmin) & (f < fmax)
        fi = np.minimum(((f[ok] - fmin) / df).astype(np.intp), n_freq - 1)
        flat = fi * n_time + sample_bin[ok]
        _add_to_grid(grid, flat, w[ok])
        placed += float(np.sum(w[ok]))

    dt = counts / fs
    # density: weight * (1/fs) summed in the bin, divided by df and by the bin width
    spectrum = grid.reshape(n_freq, n_time) / (fs * df * dt[None, :])

    t = t0 + np.arange(n) / fs
    time = np.add.reduceat(t, starts) / counts
    freq = fmin + (np.arange(n_freq) + 0.5) * df
    dropped = 0.0 if total == 0.0 else 1.0 - placed / total
    return HilbertSpectrum(spectrum, freq, time, df, dt, dropped)


def marginal_spectrum(hs: HilbertSpectrum) -> np.ndarray:
    """Marginal spectrum h(f) = integral of H(f, t) dt, shape (n_freq,).

    Unlike a Fourier spectrum, h(f) says how much weight (energy for power=2)
    the signal spent AT instantaneous frequency f, not how much of a fixed
    sinusoid of frequency f it contains.
    """
    if not isinstance(hs, HilbertSpectrum):
        raise TypeError(f"marginal_spectrum takes the HilbertSpectrum returned by hilbert_spectrum, not {type(hs).__name__}")
    return np.sum(hs.spectrum * hs.dt[None, :], axis=1)
