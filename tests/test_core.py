"""The optional compiled core against the Python reference.

Sifting makes discrete decisions (which samples are extrema, when to stop), so a last-bit difference in a
sum can in principle change an IMF by far more than rounding. The checks are therefore three: fixed signals
compared to a tight tolerance, an aggregate over many repeats compared loosely, and exact equality between
runs of the core itself. Skipped when the core is not built, unless HHT_CORE=1 (a run that must exercise it).
"""

from __future__ import annotations

import os
import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "docs"))

from hht import _core, eemd, emd  # noqa: E402
from _realtime import postprocess  # noqa: E402

REQUIRED = os.environ.get("HHT_CORE") == "1"
if REQUIRED:
    _core.wanted()  # raises when the core is missing: a run that must test it does not skip it
pytestmark = pytest.mark.skipif(not _core.available(), reason="compiled core not built (python -m hht._build_core)")


def signal(n, seed, dt=1.0):
    t = np.arange(n) * dt
    rng = np.random.default_rng(seed)
    return t, np.sin(2 * np.pi * t / 25 / dt) + 0.6 * np.sin(2 * np.pi * t / 9 / dt + 0.7) + rng.normal(0, 0.8, n)


@pytest.mark.parametrize("n", [20, 64, 250, 500, 1001])
def test_emd_agrees_with_the_python_reference(n):
    for seed in range(4):
        t, x = signal(n, seed)
        ref = emd(x, t=t)
        got = _core.emd(x, t=t, max_imfs=ref.imfs.shape[0] + 3)
        assert got.imfs.shape == ref.imfs.shape
        assert np.allclose(got.imfs, ref.imfs, rtol=0, atol=1e-9 * np.abs(x).max())
        assert np.allclose(got.residue, ref.residue, rtol=0, atol=1e-9 * np.abs(x).max())


def test_emd_of_a_plateau_and_of_a_monotonic_signal_follows_the_reference():
    t = np.arange(40.0)
    x = np.sin(t / 3.0)
    x[10:13] = x[10]  # a plateau: one extremum at its last sample
    for sig in (x, t.copy(), np.zeros(40)):
        ref = emd(sig, t=t)
        got = _core.emd(sig, t=t, max_imfs=6)
        assert got.imfs.shape[0] == ref.imfs.shape[0]
        assert np.allclose(got.imfs, ref.imfs, atol=1e-9)


def reference_ceemd(x, t, children, pairs, k_max, post):
    """The Python path of docs/_realtime.py for each child seed: eemd (CEEMD) and postprocess."""
    out = []
    for child in children:
        imfs = eemd(x, t=t, n_ensemble=pairs, noise_std=0.2, complementary=True, seed=child).imfs
        out.append(postprocess(imfs, t) if post else imfs)
    return np.array(out)


def core_ceemd(x, t, children, pairs, post):
    n = x.size
    scale = 0.2 * float(np.std(x))
    noise = np.array([scale * np.random.default_rng(c).standard_normal((pairs, n)) for c in children])
    return _core.ceemd(x, t, noise, max(1, int(np.floor(np.log2(n))) - 1), post)


@pytest.mark.parametrize("post", [False, True])
def test_ceemd_rows_agree_with_eemd_and_postprocess(post):
    t, x = signal(250, 1, dt=0.01)
    children = np.random.SeedSequence(7).spawn(5)
    ref = reference_ceemd(x, t, children, 4, 6, post)
    got = core_ceemd(x, t, children, 4, post)
    assert got.shape == ref.shape
    assert np.allclose(got, ref, rtol=0, atol=1e-8 * np.abs(x).max())


def test_ceemd_results_do_not_depend_on_how_the_repeats_are_split():
    t, x = signal(250, 2, dt=0.01)
    children = np.random.SeedSequence(3).spawn(6)
    whole = core_ceemd(x, t, children, 3, True)
    parts = np.concatenate([core_ceemd(x, t, children[i : i + 2], 3, True) for i in (0, 2, 4)])
    assert np.array_equal(whole, parts)
