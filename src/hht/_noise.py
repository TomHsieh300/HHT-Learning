"""The noise of the noise-assisted methods: how many modes to ask for, the draws, and the rows signal + noise.

eemd and repeat_ceemd build their trials here, so that a repeat of repeat_ceemd is, by construction, the CEEMD that
eemd(..., complementary=True) computes with the same seed.
"""

from __future__ import annotations

import numpy as np


def default_max_imfs(n: int) -> int:
    """floor(log2 n) - 1, at least 1: the modes an ensemble asks of every trial when max_imfs is not given."""
    return max(1, int(np.floor(np.log2(n))) - 1)


def noise_draws(rng: np.random.Generator, count: int, x: np.ndarray, noise_std: float) -> np.ndarray:
    """count draws of white noise of standard deviation noise_std * std(x), one per row, in the order of rng."""
    with np.errstate(over="ignore", invalid="ignore"):  # a noise far too strong is refused by check_noisy
        return (noise_std * float(np.std(x))) * rng.standard_normal((count, x.size))


def check_noisy(rows: np.ndarray) -> np.ndarray:
    """rows (signal plus noise), or ValueError when their energy overflows: the noise is then far too strong."""
    with np.errstate(over="ignore", invalid="ignore"):
        energy = np.einsum("ij,ij->i", rows, rows)
    if not np.all(np.isfinite(energy)):
        raise ValueError("noise_std is too large: the signal plus the noise overflows")
    return rows


def noisy_trials(x: np.ndarray, draws: np.ndarray, signs: tuple[float, ...]) -> np.ndarray:
    """The trials x + s * w, one row each, for every draw w (the last axis of draws holds the samples) and then
    every sign: x + w0, x - w0, x + w1, ... for signs (1, -1). Checked by check_noisy."""
    rows = np.stack([x + s * draws for s in signs], axis=-2)
    return check_noisy(rows.reshape(-1, x.size))
