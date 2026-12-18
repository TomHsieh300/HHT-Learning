"""The ensemble methods on the two backends: same answer to rounding, batched calls, no dependence on n_jobs."""

import numpy as np
import pytest

from hht import _core, ceemdan, eemd
from hht import ensemble as ensemble_module
from hht._kernels import open_kernels

pytestmark = pytest.mark.reference_only  # compares the backends itself

needs_core = pytest.mark.skipif(not _core.available(), reason="compiled core not built (python -m hht._build_core)")

T = np.arange(256) / 100.0
X = np.sin(2 * np.pi * 5 * T) + 1.5 * np.sin(2 * np.pi * 0.7 * T) + 0.3 * np.random.default_rng(0).standard_normal(256)
CASES = {
    "eemd": lambda **kw: eemd(X, T, n_ensemble=6, seed=3, **kw),
    "ceemd": lambda **kw: eemd(X, T, n_ensemble=6, seed=3, complementary=True, **kw),
    "ceemdan": lambda **kw: ceemdan(X, T, n_ensemble=6, seed=3, **kw),
}


def run(case, backend, monkeypatch, **kw):
    monkeypatch.setenv("HHT_CORE", backend)
    return CASES[case](**kw)


@needs_core
@pytest.mark.parametrize("case", CASES)
def test_core_and_reference_agree_to_rounding(case, monkeypatch):
    ref, core = run(case, "0", monkeypatch), run(case, "1", monkeypatch)
    assert ref.imfs.shape == core.imfs.shape and ref.n_trials == core.n_trials
    np.testing.assert_allclose(core.imfs, ref.imfs, rtol=0, atol=1e-9)
    np.testing.assert_allclose(core.residue, ref.residue, rtol=0, atol=1e-9)
    if ref.imfs_std is not None:
        np.testing.assert_allclose(core.imfs_std, ref.imfs_std, rtol=0, atol=1e-8)


@needs_core
@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("jobs", [2, 3, -1])
def test_core_result_is_identical_for_every_n_jobs(case, jobs, monkeypatch):
    base, other = run(case, "1", monkeypatch), run(case, "1", monkeypatch, n_jobs=jobs)
    np.testing.assert_array_equal(base.imfs, other.imfs)
    np.testing.assert_array_equal(base.residue, other.residue)


@needs_core
@pytest.mark.parametrize("case", ["ceemd", "ceemdan"])
def test_core_reconstruction_is_exact_to_rounding(case, monkeypatch):
    r = run(case, "1", monkeypatch)
    np.testing.assert_allclose(r.imfs.sum(0) + r.residue, X, rtol=0, atol=1e-10)


@pytest.mark.parametrize("case,expected", [("eemd", 1), ("ceemd", 1), ("ceemdan", 1)])
def test_a_batch_of_trials_is_one_call_of_the_kernels(case, expected, monkeypatch):
    """The cost of crossing into the kernels is paid per batch, not per trial."""
    calls = []
    real = ensemble_module.open_kernels

    def spy(n_jobs=1):
        session = real(n_jobs)
        emd_rows = session.emd_rows

        def counted(rows, *args, **kw):
            calls.append(len(rows))
            return emd_rows(rows, *args, **kw)

        session.emd_rows = counted
        return session

    monkeypatch.setattr(ensemble_module, "open_kernels", spy)
    monkeypatch.setenv("HHT_CORE", "0")
    CASES[case]()
    assert calls[0] == {"eemd": 6, "ceemd": 12, "ceemdan": 6}[case]  # every trial of the first batch at once
    assert len(calls) == expected
