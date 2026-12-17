"""Hilbert transform and instantaneous frequency, NumPy-only.

For a real signal x(t) the analytic signal is

    z(t) = x(t) + i H[x](t) = a(t) exp(i theta(t)),

where H is the Hilbert transform. The instantaneous amplitude is a = |z| and
the instantaneous frequency is f = (1 / 2 pi) d theta / dt.

The transform is computed in the Fourier domain (keep positive frequencies,
double them, drop negative ones). Consequences worth knowing:

* The samples must be uniformly spaced; an FFT has no notion of time stamps.
* The FFT treats the record as periodic, so the first and last few cycles of
  the result are affected by the discontinuity at the ends (an end effect, in
  addition to the one EMD has). Discard them before drawing conclusions.
* The phase derivative is only meaningful for a signal with ONE local
  oscillation, i.e. an IMF. Apply it to a raw multi-component signal and the
  result can swing wildly and even go negative.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np


class InstantaneousFrequency(NamedTuple):
    frequency: np.ndarray  # same unit as fs (cycles per unit time)
    amplitude: np.ndarray  # |z|
    phase: np.ndarray  # unwrapped phase in radians


def _as_signal(x) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    if x.ndim != 1:
        raise ValueError("x must be 1-D")
    if x.size < 2:
        raise ValueError("x needs at least 2 samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("x contains NaN or inf")
    return x


def analytic_signal(x) -> np.ndarray:
    """Return the complex analytic signal z = x + i H[x] (FFT method)."""
    x = _as_signal(x)
    n = x.size
    weights = np.zeros(n)
    weights[0] = 1.0  # DC is kept once
    if n % 2 == 0:
        weights[n // 2] = 1.0  # Nyquist is kept once
        weights[1 : n // 2] = 2.0
    else:
        weights[1 : (n + 1) // 2] = 2.0
    return np.fft.ifft(np.fft.fft(x) * weights)


def hilbert(x) -> np.ndarray:
    """Return the Hilbert transform H[x] (e.g. H[cos] = sin)."""
    return analytic_signal(x).imag


def instantaneous_frequency(x, fs: float = 1.0) -> InstantaneousFrequency:
    """Instantaneous frequency, amplitude and phase of a real signal.

    Parameters
    ----------
    x : 1-D uniformly sampled signal. Meaningful for an IMF, not for a raw
        multi-component signal.
    fs : sampling rate. The returned frequency is in the same time unit
        (fs in Hz gives Hz).

    The phase is differentiated with central differences (np.gradient), which
    is second-order accurate in the interior and first-order at the two ends.
    """
    if not fs > 0:
        raise ValueError("fs must be positive")
    z = analytic_signal(x)
    phase = np.unwrap(np.angle(z))
    frequency = np.gradient(phase) * fs / (2.0 * np.pi)
    return InstantaneousFrequency(frequency, np.abs(z), phase)
