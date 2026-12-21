"""The two implementations of the kernel interface agree, and the compiled core keeps its contract.

Sifting makes discrete decisions (which samples are extrema, when to stop), so a last-bit difference in a sum
can in principle change an IMF by far more than rounding. Equivalence is therefore checked on a fixed corpus
by tolerance; properties (reconstruction, thread-count independence) are asserted on the core alone.
"""

import itertools

import numpy as np
import pytest

from hht import EMDOptions, _core
from hht._kernels import FollowSettings, SiftSettings, open_kernels
from hht._reference import ReferenceKernels

pytestmark = pytest.mark.reference_only  # compares both implementations itself; the backend fixture would only repeat it

needs_core = pytest.mark.skipif(not _core.available(), reason="compiled core not built (python -m hht._build_core)")

OPTION_GRID = [
    EMDOptions(stopping=s, boundary=b, interpolation=i)
    for s, b, i in itertools.product(("sd", "rilling"), ("mirror", "none"), ("cubic", "linear"))
]


def signal(n, seed, dt=1.0):
    t = np.arange(n) * dt
    rng = np.random.default_rng(seed)
    return t, np.sin(2 * np.pi * t / 25 / dt) + 0.6 * np.sin(2 * np.pi * t / 9 / dt + 0.7) + rng.normal(0, 0.8, n)


def settings(options=EMDOptions(), sd=0.05, max_sifts=100):
    return SiftSettings(options, sd, max_sifts)


@pytest.fixture
def both():
    """(reference, core) kernels."""
    if not _core.available():
        pytest.skip("compiled core not built")
    return ReferenceKernels(), _core.CoreKernels()


def odd_signals():
    plateau = np.sin(np.arange(40.0) / 3.0)
    plateau[10:13] = plateau[10]
    return {
        "empty": np.empty(0), "one": np.array([1.0]), "two": np.array([1.0, 2.0]), "three": np.array([0.0, 1.0, 0.0]),
        "constant": np.ones(30), "zeros": np.zeros(30), "monotone": np.arange(30.0), "plateau": plateau,
        "flat top": np.array([0.0, 1.0, 1.0, 1.0, 0.0, -1.0, -1.0, 0.0]), "leading flat": np.array([1.0, 1.0, 0.0, 1.0, 0.0]),
    }


# ---------- extrema ----------

@pytest.mark.parametrize("name", list(odd_signals()))
def test_extrema_agree_on_degenerate_signals(both, name):
    ref, core = both
    x = odd_signals()[name]
    for a, b in zip(ref.find_extrema(x), core.find_extrema(x)):
        np.testing.assert_array_equal(a, b)


def test_extrema_agree_on_random_signals(both):
    ref, core = both
    for seed in range(20):
        x = np.random.default_rng(seed).integers(-2, 3, 200).astype(float)  # many plateaus
        for a, b in zip(ref.find_extrema(x), core.find_extrema(x)):
            np.testing.assert_array_equal(a, b)


# ---------- spline ----------

def test_spline_agrees_for_sorted_unsorted_and_outside_queries(both):
    ref, core = both
    rng = np.random.default_rng(1)
    xk = np.cumsum(rng.uniform(0.5, 2.0, 12))
    yk = rng.normal(size=12)
    queries = {"sorted": np.linspace(xk[0] - 3, xk[-1] + 3, 80), "unsorted": rng.uniform(xk[0] - 3, xk[-1] + 3, 80)}
    queries["matrix"] = queries["unsorted"].reshape(8, 10)
    for name, q in queries.items():
        np.testing.assert_allclose(core.spline(xk, yk, q), ref.spline(xk, yk, q), rtol=0, atol=1e-12, err_msg=name)


@pytest.mark.parametrize("xk", [[0.0, 1.0, 1.0, 2.0], [0.0, 2.0, 1.0, 3.0]], ids=["duplicate", "decreasing"])
def test_spline_rejects_knots_that_do_not_increase_like_the_reference(both, xk):
    for kernels in both:
        with pytest.raises(ValueError, match="strictly increasing"):
            kernels.spline(np.array(xk), np.zeros(4), np.linspace(0, 2, 5))


def test_spline_of_two_knots_is_the_straight_line(both):
    for kernels in both:
        np.testing.assert_allclose(kernels.spline(np.array([0.0, 2.0]), np.array([1.0, 5.0]), np.array([0.0, 1.0, 2.0, 3.0])), [1, 3, 5, 7])


def test_linear_envelope_rounds_each_operation_as_the_core_does():
    """One rounding per operation, as Python floats do and the core (no contraction) does; np.interp on arm64 macOS
    fuses the multiply-add, and the last-bit difference changed the sift counts there."""
    from hht.decomposition import _linear

    rng = np.random.default_rng(4)
    kx = np.cumsum(rng.uniform(0.1, 1.0, 40))
    ky = rng.normal(size=40)
    t = np.concatenate([[kx[0] - 1.0], kx, rng.uniform(kx[0], kx[-1], 500), [kx[-1] + 1.0]])

    def one(q: float) -> float:
        if q <= kx[0]:
            return float(ky[0])
        if q >= kx[-1]:
            return float(ky[-1])
        i = int(np.searchsorted(kx, q, side="right")) - 1
        return float(ky[i]) + (float(ky[i + 1]) - float(ky[i])) / (float(kx[i + 1]) - float(kx[i])) * (q - float(kx[i]))

    np.testing.assert_array_equal(_linear(kx, ky, t), [one(float(q)) for q in t])


# ---------- sift and emd ----------

@pytest.mark.parametrize("options", OPTION_GRID, ids=lambda o: f"{o.stopping}-{o.boundary}-{o.interpolation}")
@pytest.mark.parametrize("n", [20, 64, 250, 1001])
def test_emd_rows_agree_for_every_option_combination(both, options, n):
    ref, core = both
    t, x0 = signal(n, 0)
    rows = np.array([signal(n, seed)[1] for seed in range(3)])
    cfg = settings(options)
    a, b = ref.emd_rows(rows, t, 6, cfg), core.emd_rows(rows, t, 6, cfg)
    np.testing.assert_array_equal(a.counts, b.counts)
    np.testing.assert_array_equal(a.n_sifts, b.n_sifts)
    np.testing.assert_array_equal(b.imfs, a.imfs)  # the same operations in the same order: equal to the last bit
    np.testing.assert_array_equal(b.residue, a.residue)
    np.testing.assert_array_equal(b.energy, a.energy)


@pytest.mark.parametrize("seed", range(12))
def test_a_threshold_between_two_summation_orders_is_decided_alike(both, seed):
    """SD is a ratio of sums of squares. Summed pairwise (np.sum) and in sequence (the core) they can differ in the
    last bit; with the threshold set to the larger of the two, the two orders stop after different numbers of sifts."""
    from hht.decomposition import _envelope

    ref, core = both
    n = 250
    t = np.arange(float(n))
    x = np.random.default_rng(seed).normal(size=n) + np.sin(t / 6)
    opts = EMDOptions(interpolation="linear")
    maxima, minima = ref.find_extrema(x)
    mean = 0.5 * (_envelope(t, x, maxima, opts) + _envelope(t, x, minima, opts))
    pairwise = float(np.sum(mean * mean)) / float(np.sum(x * x))
    in_order = float(np.add.accumulate(mean * mean)[-1]) / float(np.add.accumulate(x * x)[-1])
    cfg = SiftSettings(opts, max(pairwise, in_order), 50)
    assert ref.sift_rows(x[None], t, cfg)[1][0] == core.sift_rows(x[None], t, cfg)[1][0]


@pytest.mark.parametrize("seed", range(12))
def test_components_of_equal_energy_are_chosen_alike(both, seed):
    """A tone and its time reversal have the same energy, up to the order of the sum: the rule "energy" must pick
    the same one of the two in both implementations."""
    rng = np.random.default_rng(seed)
    x = rng.uniform(0.5, 2) * np.cos(2 * np.pi * 0.0425 * np.arange(250) + rng.uniform(0, 6))
    rows = np.stack([x, x[::-1].copy()])[None]
    cfg = FollowSettings(5.0, 0.0085, (0.004, 0.014), "energy", 48)
    ref, core = both
    assert ref.follow_rows(rows, cfg).component[0] == core.follow_rows(rows, cfg).component[0]


@pytest.mark.parametrize("name", list(odd_signals()))
def test_emd_rows_agree_on_degenerate_signals(both, name):
    ref, core = both
    x = odd_signals()[name][None, :]
    t = np.arange(x.shape[1], dtype=float)
    a, b = ref.emd_rows(x, t, 4, settings()), core.emd_rows(x, t, 4, settings())
    np.testing.assert_array_equal(a.counts, b.counts)
    np.testing.assert_allclose(b.imfs, a.imfs, atol=1e-12)
    np.testing.assert_allclose(b.residue, a.residue, atol=1e-12)


@pytest.mark.parametrize("options", OPTION_GRID, ids=lambda o: f"{o.stopping}-{o.boundary}-{o.interpolation}")
def test_sift_rows_agree(both, options):
    ref, core = both
    t = np.arange(300.0)
    rows = np.array([signal(300, seed)[1] for seed in range(4)])
    a, b = ref.sift_rows(rows, t, settings(options)), core.sift_rows(rows, t, settings(options))
    np.testing.assert_allclose(b[0], a[0], rtol=0, atol=1e-9)
    np.testing.assert_array_equal(b[1], a[1])


def test_uneven_sample_times_agree(both):
    ref, core = both
    rng = np.random.default_rng(5)
    t = np.cumsum(rng.uniform(0.5, 1.5, 300))
    rows = np.sin(t / 7.0)[None, :] + 0.3 * np.sin(t / 2.0)[None, :]
    a, b = ref.emd_rows(rows, t, 5, settings()), core.emd_rows(rows, t, 5, settings())
    np.testing.assert_array_equal(a.counts, b.counts)
    np.testing.assert_allclose(b.imfs, a.imfs, atol=1e-9)


def test_times_that_do_not_increase_are_rejected_like_the_reference(both):
    t = np.zeros(40)  # every time stamp the same: all knots coincide
    rows = np.sin(np.arange(40.0) / 3.0)[None, :]
    for kernels in both:
        with pytest.raises(ValueError, match="strictly increasing"):
            kernels.emd_rows(rows, t, 3, settings())


def test_resuming_on_the_residue_continues_the_decomposition(both):
    for kernels in both:
        t, x = signal(400, 3)
        whole = kernels.emd_rows(x[None, :], t, 8, settings())
        first = kernels.emd_rows(x[None, :], t, 3, settings())
        rest = kernels.emd_rows(first.residue, t, 5, settings(), first.energy)
        np.testing.assert_allclose(np.vstack([first.imfs[0], rest.imfs[0]]), whole.imfs[0], atol=1e-9)
        assert first.counts[0] + rest.counts[0] == whole.counts[0]


def test_unused_imf_slots_are_zero_even_in_a_dirty_buffer(both):
    for kernels in both:
        t = np.arange(30.0)
        r = kernels.emd_rows(np.ones((2, 30)), t, 4, settings())
        assert r.counts.tolist() == [0, 0] and not r.imfs.any() and not r.n_sifts.any()
        np.testing.assert_array_equal(r.residue, np.ones((2, 30)))


# ---------- the compiled core on its own ----------

@needs_core
def test_core_reconstruction_is_exact_to_rounding():
    core = _core.CoreKernels()
    for n in (64, 250, 1001):
        t, x = signal(n, 7)
        r = core.emd_rows(x[None, :], t, 30, settings())
        k = r.counts[0]
        np.testing.assert_allclose(r.imfs[0, :k].sum(0) + r.residue[0], x, rtol=0, atol=1e-10 * np.abs(x).max())


@needs_core
@pytest.mark.parametrize("jobs", [2, 3, 8])
def test_core_result_does_not_depend_on_the_number_of_threads(jobs):
    t = np.arange(120.0)
    rows = np.array([signal(120, seed)[1] for seed in range(37)])
    base = _core.CoreKernels(1).emd_rows(rows, t, 6, settings())
    with _core.CoreKernels(jobs) as pooled:
        got = pooled.emd_rows(rows, t, 6, settings())
        sifted = pooled.sift_rows(rows, t, settings())
    for a, b in zip(base, got):
        np.testing.assert_array_equal(a, b)
    np.testing.assert_array_equal(sifted[0], _core.CoreKernels(1).sift_rows(rows, t, settings())[0])


@needs_core
def test_core_rejects_buffers_of_the_wrong_size_instead_of_overrunning_them():
    core = _core.CoreKernels()
    with pytest.raises(ValueError):
        core.emd_rows(np.zeros((2, 10)), np.arange(9.0), 3, settings())
    with pytest.raises(ValueError):
        core.emd_rows(np.zeros(10), np.arange(10.0), 3, settings())
    with pytest.raises(ValueError):
        core.emd_rows(np.zeros((2, 10)), np.arange(10.0), 3, settings(), energy=np.zeros(5))
    with pytest.raises(ValueError):
        core.find_extrema(np.zeros((3, 3)))


def test_open_kernels_follows_hht_core(monkeypatch):
    monkeypatch.setenv("HHT_CORE", "0")
    assert isinstance(open_kernels(), ReferenceKernels)
    monkeypatch.setenv("HHT_CORE", "bogus")
    with pytest.raises(ValueError, match="HHT_CORE"):
        open_kernels()
    monkeypatch.setenv("HHT_CORE", "1")
    if _core.available():
        assert isinstance(open_kernels(), _core.CoreKernels)
    else:
        with pytest.raises(RuntimeError, match="not built"):
            open_kernels()


# ---------- why the core is not available ----------

@pytest.fixture
def fresh_loader(monkeypatch):
    """The loader with an empty cache, restored afterwards."""
    _core._open.cache_clear()
    yield
    monkeypatch.undo()
    _core._open.cache_clear()


def test_a_missing_library_is_reported_as_not_built(fresh_loader, monkeypatch, tmp_path):
    monkeypatch.setattr(_core, "LIBRARY", tmp_path / "nothing.dll")
    assert not _core.available()
    assert "not built" in _core.unavailable_reason()


def test_a_library_that_does_not_load_is_reported_as_such(fresh_loader, monkeypatch, tmp_path):
    broken = tmp_path / "broken.dll"
    broken.write_text("this is not a shared library")
    monkeypatch.setattr(_core, "LIBRARY", broken)
    assert not _core.available()
    assert "could not be loaded" in _core.unavailable_reason()


@needs_core
def test_a_library_of_another_abi_version_is_reported_as_stale(fresh_loader, monkeypatch):
    monkeypatch.setattr(_core, "ABI_VERSION", _core.ABI_VERSION + 1)
    assert not _core.available()
    assert "rebuild" in _core.unavailable_reason()


def test_requiring_the_core_says_why_it_is_missing(fresh_loader, monkeypatch, tmp_path):
    monkeypatch.setattr(_core, "LIBRARY", tmp_path / "nothing.dll")
    monkeypatch.setenv("HHT_CORE", "1")
    with pytest.raises(RuntimeError, match="HHT_CORE=1.*not built"):
        open_kernels()


@needs_core
def test_core_spreads_a_batch_over_the_threads_that_were_asked_for():
    import threading

    t = np.arange(200.0)
    rows = np.array([signal(200, seed)[1] for seed in range(400)])
    seen = set()
    with _core.CoreKernels(4) as kernels:
        real = kernels._lib.hht_emd_rows

        class Spy:
            def __getattr__(self, name):
                return getattr(kernels._lib_real, name)

            def hht_emd_rows(self, *args):
                seen.add(threading.get_ident())
                return real(*args)

        kernels._lib_real, kernels._lib = kernels._lib, Spy()
        kernels.emd_rows(rows, t, 6, settings())
    assert len(seen) > 1


@needs_core
def test_a_small_batch_is_not_cut_into_blocks_that_cost_more_than_they_compute():
    """A block of a few rows takes less time to hand to a thread than to run: 64 rows of 250 samples are one block."""
    with _core.CoreKernels(22) as kernels:
        assert kernels._blocks(64, 250) == [slice(0, 64)]


@needs_core
def test_blocks_cover_the_rows_once_and_each_holds_enough_work_but_the_last():
    with _core.CoreKernels(22) as kernels:
        for rows, n in ((1280, 250), (1000, 250), (30, 20000), (3, 20000), (1, 250)):
            blocks = kernels._blocks(rows, n)
            assert [i for b in blocks for i in range(b.start, b.stop)] == list(range(rows))
            floor = -(-_core._MIN_BLOCK_SAMPLES // n)
            assert all(b.stop - b.start >= min(floor, rows) for b in blocks[:-1])
        assert len(kernels._blocks(1280, 250)) > 1 and len(kernels._blocks(30, 20000)) > 1  # still spread when it pays
    with _core.CoreKernels(1) as serial:
        assert serial._blocks(1280, 250) == [slice(0, 1280)]


# ---------- decisions at the edge (found by mutating the C sources, tools/mutate_c.py) ----------

def test_a_residue_of_rounding_noise_ends_the_decomposition(both):
    """Exhausted: the residue holds less than 1e-24 of the energy of the signal it came from."""
    t = np.arange(100.0)
    wiggle = 1e-12 * np.sin(t / 3.0)[None, :]  # many extrema, but its energy is 1e-22 against 1e6
    for kernels in both:
        assert kernels.emd_rows(wiggle, t, 3, settings(), energy=np.array([1e6])).counts[0] == 0
        assert kernels.emd_rows(wiggle, t, 3, settings()).counts[0] >= 1  # the same wiggle on its own is a signal


def test_sifting_that_collapses_to_rounding_noise_extracts_no_mode(both):
    """No progress: the IMF is below 1e-20 of the energy of the residue, so the residue stays the signal."""
    t = np.arange(64.0)
    x = (1e6 + 1e-6 * np.sin(t / 3.0))[None, :]
    for kernels in both:
        got = kernels.emd_rows(x, t, 3, settings())
        assert got.counts[0] == 0
        np.testing.assert_array_equal(got.residue, x)


def test_an_extremum_at_the_time_of_the_first_or_last_sample_is_not_mirrored(both):
    """Only extrema strictly inside the time range are mirrored about its ends."""
    t = np.arange(30.0)
    t[1] = t[0]  # the extremum at index 1 has the time of the first sample
    t[-2] = t[-1]  # and the one at index 28 the time of the last
    x = np.sin(np.arange(30.0) * 1.3)[None, :]
    x[0, 1], x[0, 28] = 2.0, -2.0  # a maximum at index 1, a minimum at index 28
    results = []
    for kernels in both:
        try:
            results.append(("ok", kernels.sift_rows(x, t, settings())[0]))
        except ValueError as exc:
            results.append(("error", str(exc)))
    assert results[0][0] == results[1][0]
    if results[0][0] == "ok":
        np.testing.assert_allclose(results[1][1], results[0][1], atol=1e-9)


@pytest.mark.parametrize("name,x", [
    ("offset", 5.0 + np.sin(np.arange(120.0) / 3.0)),  # many extrema, no zero crossing
    ("zigzag", np.tile([0.0, 1.0, 0.0, -1.0], 30)),  # exact zeros between the extrema
    ("zeros between", np.sin(np.pi * np.arange(100.0) / 4.0).round(12)),
])
def test_rilling_agrees_on_signals_with_exact_zeros_and_no_crossings(both, name, x):
    ref, core = both
    t = np.arange(float(x.size))
    for options in (EMDOptions(stopping="rilling"), EMDOptions(stopping="rilling", boundary="none", interpolation="linear")):
        a, b = ref.sift_rows(x[None, :], t, settings(options)), core.sift_rows(x[None, :], t, settings(options))
        np.testing.assert_array_equal(a[1], b[1])
        np.testing.assert_allclose(b[0], a[0], atol=1e-9)


@pytest.mark.parametrize("max_sifts", [2**31, 2**33, 2**62])
def test_a_max_sifts_beyond_32_bits_is_a_cap_that_is_never_reached_on_both_implementations(both, max_sifts):
    """It must not wrap around to a small cap (2**33 once became 0 sifts and an empty IMF without an error)."""
    ref, core = both
    t, x = signal(200, 4)
    a, b = ref.emd_rows(x[None, :], t, 3, settings(max_sifts=max_sifts)), core.emd_rows(x[None, :], t, 3, settings(max_sifts=max_sifts))
    assert b.counts[0] >= 1
    np.testing.assert_array_equal(a.counts, b.counts)
    np.testing.assert_array_equal(a.n_sifts, b.n_sifts)


@pytest.mark.parametrize("max_sifts", [0, -5])
def test_a_cap_below_one_sift_cannot_reach_either_implementation(max_sifts):
    """No sifting would hand back the signal itself as an IMF: the settings refuse it before any kernel runs."""
    with pytest.raises(ValueError, match="max_sifts must be at least 1"):
        settings(max_sifts=max_sifts)


@pytest.mark.parametrize("make", [ReferenceKernels, lambda jobs: _core.CoreKernels(jobs)], ids=["reference", "core"])
def test_workers_that_were_asked_for_but_never_started_are_an_error_not_a_serial_run(make):
    if make is not ReferenceKernels and not _core.available():
        pytest.skip("compiled core not built")
    t, x = signal(60, 6)
    rows = np.stack([x, x])
    kernels = make(3)  # not entered with `with`: no pool exists
    calls = {
        "sift_rows": lambda: kernels.sift_rows(rows, t, settings()),
        "emd_rows": lambda: kernels.emd_rows(rows, t, 3, settings()),
        "analytic_rows": lambda: kernels.analytic_rows(rows),
        "follow_rows": lambda: kernels.follow_rows(rows[None], FollowSettings(1.0, 0.1, (0.0, 1.0), "continuity", 4)),
    }
    for name, call in calls.items():  # every method that spreads rows over workers, on both implementations alike
        with pytest.raises(RuntimeError, match="with"):
            call()


def exact_zero_signals():
    """Signals on a coarse grid, so that samples of h = x - mean come out as exact zeros: the Rilling stopping rule counts the
    zero crossings of h, and a product that is exactly 0 is not one."""
    rng = np.random.default_rng(0)
    for trial in range(400):
        n = int(rng.integers(12, 60))
        if trial % 3 == 0:
            yield rng.integers(-3, 4, n).astype(float)
        elif trial % 3 == 1:
            yield np.tile([0.0, 1, 0, -1], n)[:n] + np.tile([0.0, 0, 2, 0, 0, -2], n)[:n]
        else:
            yield np.round(rng.normal(size=n) * 2) / 2


def test_sifting_agrees_on_signals_with_exact_zero_samples(both):
    ref, core = both
    for x in exact_zero_signals():
        t = np.arange(x.size, dtype=float)
        cases = [(EMDOptions(stopping="rilling"), 0.05), (EMDOptions(stopping="rilling", boundary="none", interpolation="linear"), 0.05),
                 (EMDOptions(), 0.0), (EMDOptions(), 0.05)]  # sd == 0.0 exactly when the mean envelope is exactly zero
        for options, sd in cases:
            a, b = ref.sift_rows(x[None], t, settings(options, sd)), core.sift_rows(x[None], t, settings(options, sd))
            np.testing.assert_allclose(b[0], a[0], rtol=0, atol=1e-9)
            np.testing.assert_array_equal(b[1], a[1])


def test_auto_falls_back_to_the_reference_when_the_core_is_missing(monkeypatch):
    """What a user installing without a C compiler relies on."""
    import hht

    monkeypatch.setenv("HHT_CORE", "auto")
    monkeypatch.setattr(_core, "available", lambda: False)
    assert hht.backend() == "reference"
    assert hht.emd(np.sin(np.arange(64) / 3.0)).imfs.shape[0] >= 1
