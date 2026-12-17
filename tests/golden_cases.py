"""Fixed-input outputs of the public API, used to pin its behaviour.

``python tests/golden_cases.py --write`` regenerates tests/golden/golden.npz.
Only do that on purpose: the tutorials quote numbers produced by this code.
"""

from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np

import hht

GOLDEN = Path(__file__).parent / "golden" / "golden.npz"

_N = 256
_T = np.arange(_N) / 64.0
_RNG = np.random.default_rng(20240607)
X = (
    np.cos(2 * np.pi * 9 * _T)
    + 0.6 * np.cos(2 * np.pi * 2 * _T + 0.3) * (1 + 0.3 * np.cos(2 * np.pi * 0.5 * _T))
    + 0.15 * _RNG.standard_normal(_N)
)
FS = 64.0

_EMD_OPTIONS = {
    "stopping": ("sd", "rilling"),
    "boundary": ("mirror", "none"),
    "interpolation": ("cubic", "linear"),
}


def _emd_cases():
    for stopping, boundary, interpolation in itertools.product(*_EMD_OPTIONS.values()):
        r = hht.emd(X, stopping=stopping, boundary=boundary, interpolation=interpolation)
        name = f"emd_{stopping}_{boundary}_{interpolation}"
        yield name + "_imfs", r.imfs
        yield name + "_residue", r.residue
        yield name + "_n_sifts", np.array(r.n_sifts)
    r = hht.emd(X, t=_T, max_imfs=2, sd_threshold=0.2, max_sifts=7)
    yield "emd_knobs_imfs", r.imfs
    yield "emd_knobs_n_sifts", np.array(r.n_sifts)
    r = hht.emd(X, stopping="rilling", theta1=0.1, theta2=0.7, alpha=0.2)
    yield "emd_rilling_thresholds_imfs", r.imfs
    yield "emd_rilling_thresholds_n_sifts", np.array(r.n_sifts)


def _ensemble_cases():
    for name, run in {
        "eemd": lambda: hht.eemd(X, n_ensemble=4, seed=3),
        "ceemd": lambda: hht.eemd(X, n_ensemble=3, complementary=True, seed=3),
        "eemd_opts": lambda: hht.eemd(
            X, n_ensemble=3, max_imfs=3, seed=5,
            emd_options={"stopping": "rilling", "interpolation": "linear"},
        ),
        "ceemdan": lambda: hht.ceemdan(X, n_ensemble=4, seed=3),
        "ceemdan_opts": lambda: hht.ceemdan(
            X, n_ensemble=3, max_imfs=3, seed=5, emd_options={"boundary": "none"},
        ),
    }.items():
        r = run()
        yield name + "_imfs", r.imfs
        yield name + "_residue", r.residue
        yield name + "_std", np.zeros(1) if r.imfs_std is None else r.imfs_std


def _transform_cases():
    yield "hilbert", hht.hilbert(X)
    z = hht.analytic_signal(X[:-1])  # odd length takes the other branch
    yield "analytic_odd_re", z.real
    yield "analytic_odd_im", z.imag
    f = hht.instantaneous_frequency(hht.emd(X, max_imfs=1).imfs[0], FS)
    yield "if_frequency", f.frequency
    yield "if_amplitude", f.amplitude
    yield "if_phase", f.phase
    yield "spline", hht.natural_cubic_spline(_T[::16], X[::16], _T)


def _spectrum_cases():
    imfs = hht.emd(X).imfs
    for name, kw in {
        "hs": {},
        "hs_binned": {"n_freq": 32, "n_time": 40, "fmax": 20.0, "trim": 8, "power": 1.0, "t0": 2.0},
    }.items():
        hs = hht.hilbert_spectrum(imfs, FS, **kw)
        yield name + "_spectrum", hs.spectrum
        yield name + "_freq", hs.freq
        yield name + "_time", hs.time
        yield name + "_dt", hs.dt
        yield name + "_scalars", np.array([hs.df, hs.dropped])
        yield name + "_marginal", hht.marginal_spectrum(hs)


# Each group is computed inside its own test, so that a mutation-testing tool
# can attribute the library functions to the golden test that exercises them.
GROUPS = {
    "emd": _emd_cases,
    "ensemble": _ensemble_cases,
    "transform": _transform_cases,
    "spectrum": _spectrum_cases,
}


def cases() -> dict[str, np.ndarray]:
    return {name: arr for gen in GROUPS.values() for name, arr in gen()}


if __name__ == "__main__":
    if "--write" not in sys.argv:
        sys.exit("pass --write to overwrite the golden file")
    GOLDEN.parent.mkdir(exist_ok=True)
    np.savez_compressed(GOLDEN, **cases())
    print(f"wrote {len(cases())} arrays to {GOLDEN}")
