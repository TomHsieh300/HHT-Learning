"""Which IMF of a repeat to follow, and its frequency and amplitude: the NumPy code behind ``Kernels.follow_rows``.

The same arithmetic as ``instantaneous_frequency`` (analytic signal by FFT, unwrapped phase, central differences), done
for every component of every repeat of a batch at once, then the choice among the components (docs/realtime_hht.md).
"""

from __future__ import annotations

import numpy as np

from ._kernels import FollowResult, FollowSettings, sum_squares
from .analytic import analytic_rows

TWO_PI = 2 * np.pi


def phase_rate(phase, dt, lag):
    """Frequency (Hz) from the phase by a difference over `lag` samples, centred, one-sided at the ends.

    At the last sample only the past is available, so the estimate there is a backward difference over
    lag/2 samples: it is the average frequency of the last lag/2 samples, and it lags the true one.
    """
    n = np.shape(phase)[-1]
    k = np.arange(n)
    lo = np.maximum(0, k - lag // 2)
    hi = np.minimum(n - 1, k + lag // 2)
    return (phase[..., hi] - phase[..., lo]) / ((hi - lo) * dt) / TWO_PI


def _median_frequency(phase, dt):
    """Median over time of the instantaneous frequency of every row of phase (np.gradient: central differences)."""
    return np.median(np.gradient(phase, axis=-1) * (1 / dt) / TWO_PI, axis=-1)


def _chosen_component(rows, median, settings: FollowSettings):
    """(found, index): per repeat, whether some component has its median in the band, and the first best one."""
    if settings.rule == "continuity":
        score = np.abs(median - settings.reference)
    else:
        score = -sum_squares(rows)
    in_band = (settings.band[0] <= median) & (median <= settings.band[1])
    return in_band.any(axis=-1), np.argmin(np.where(in_band, score, np.inf), axis=-1)


def follow_rows(rows: np.ndarray, settings: FollowSettings) -> FollowResult:
    """select_imf, then the frequency (phase_rate) and amplitude of the chosen component, for a (repeats, components, n) batch."""
    z = analytic_rows(rows)
    phase = np.unwrap(np.angle(z), axis=-1)
    found, k = _chosen_component(rows, _median_frequency(phase, settings.dt), settings)
    r = np.nonzero(found)[0]
    freq, amp = np.zeros(rows.shape[::2]), np.zeros(rows.shape[::2])
    freq[r] = phase_rate(phase[r, k[r]], settings.dt, settings.lag)
    amp[r] = np.abs(z[r, k[r]])
    medians = np.zeros(len(rows))
    medians[r] = np.median(freq[r], axis=-1)
    return FollowResult(found, np.where(found, k, 0).astype(np.int64), freq, amp, medians)
