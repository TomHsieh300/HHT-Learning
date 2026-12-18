# The compiled core

The hot paths of the package, the extrema, the spline envelopes, the sifting and the loops of the ensemble methods,
exist twice: as NumPy code (the **reference**, the definition of what is correct) and as a C library (the **core**).
The public functions are the same either way; `hht.backend()` says which one serves the next call.

* [Build and selection](#build-and-selection)
* [Layers](#layers)
* [Memory rules](#memory-rules)
* [Determinism](#determinism)
* [What is not in C, and why](#what-is-not-in-c-and-why)
* [Speed](#speed)
* [Proof](#proof)

## Build and selection

```powershell
python -m hht._build_core
```

The command compiles `src/hht/_c/*.c` with the first compiler it finds (`$CC`, then gcc, clang and cc; on Windows
MSVC through the Visual Studio build tools first) into `src/hht/_lib/`, with floating-point contraction and fast-math
off, because the core is meant to agree with the reference to rounding. `HHT_WERROR=1` turns warnings into errors.
`pip install` itself never needs a compiler: an installation without the library runs on the reference.

The environment variable `HHT_CORE` is read at every call:

| value | meaning |
|---|---|
| `auto` (default) | the core when its library is built and loads, otherwise the reference |
| `0` | the reference, always |
| `1` | the core, or `RuntimeError` that says why it is unavailable: not built, cannot be loaded, or built for another version of the interface |

A run that must exercise the core (the `core` job of the CI) sets `HHT_CORE=1`, so a missing core fails the run
instead of silently testing the reference.

## Layers

```text
public API            validation, option objects, result types, documentation   (decomposition.py, ensemble.py, ...)
  |
Kernels interface     _kernels.py: find_extrema, spline, sift_rows, emd_rows; open_kernels(n_jobs)
  |                         |
ReferenceKernels         CoreKernels
_reference.py            _core.py   <- the only module that imports ctypes
(NumPy code in place)       |
                         src/hht/_c/   extrema, spline, envelope, sift, emd
```

The kernels work on a batch of rows: `emd_rows` decomposes every row of a matrix, `sift_rows` takes the first IMF of
every row. `eemd`, `ceemd` and `ceemdan` draw their noise with NumPy, build the rows of a batch, hand them to the kernels
and combine the results in trial order; a new decomposition built from these two calls needs no new C.
`decompose` looks its method up in a registry (`hht.methods.METHODS`).

## Memory rules

* The core never allocates, frees or returns a pointer. Every buffer, the scratch space included, is allocated by NumPy
  and freed by NumPy; the C functions read and write inside the sizes the bridge passes, sized by
  `hht_scratch_doubles(n)` and `hht_scratch_ints(n)`. There is nothing to leak and no allocation to fail.
* There is no global or static mutable state. Each call (each thread) has its own scratch.
* Every function returns a status. Knots that do not increase give `ValueError`, as in the reference; a bad buffer size
  is refused by the bridge before the C code runs. Too few extrema end a decomposition, they are not an error.
* Sizes and indices are `int64_t`.

## Determinism

Rows are independent and each is written to its own place, so the result does not depend on how many threads ran them
or how the rows were split. The sums over trials are taken in trial order in NumPy. `n_jobs` therefore changes only the
time. Core and reference agree to rounding (the tests demand 1e-9 on the corpus), not bit for bit: sifting makes
discrete decisions, and a last-bit difference in a sum can in principle flip one.

## What is not in C, and why

* **Hilbert transform, analytic signal, instantaneous frequency.** The FFT is already compiled (NumPy's pocketfft), and
  the rest is a few vectorised calls; the measured ratio is 1.0 (see [Speed](#speed)).
* **Spectrum binning.** A profile of `hilbert_spectrum` for six IMFs of 20000 samples (`python docs/solutions/core_speed.py
  spectrum`) gives 14 % of the time to the binning (`_add_sparse`), 18 % to the FFT, 10 % to sorting, 13 % to `unwrap`
  and `angle`, and the rest to the division of the grid. Moving the binning to C would give at most 1.2 times and would
  have to sum the weights of each cell in groups to stay bit-equal with the NumPy version.

## Speed

Milliseconds per call, the median of five rounds in which the two columns alternate, on Windows 11 with MSVC and 22
threads (`n_jobs=None`). The last column is the lowest and highest round, because the speed of a desktop machine drifts.
Produced by `python docs/solutions/core_speed.py`.

| function | reference ms | core ms | speed-up | range over the rounds, reference / core ms |
|---|---:|---:|---:|---|
| find_extrema (n=2000) | 0.055 | 0.025 | 2.2x | 0.048-0.081 / 0.025-0.029 |
| natural_cubic_spline (200 knots, 2000 queries) | 0.466 | 0.034 | 13.7x | 0.457-0.743 / 0.034-0.038 |
| emd (n=2000) | 17.220 | 0.800 | 21.5x | 16.773-19.530 / 0.715-1.109 |
| emd (n=20000) | 217.257 | 13.231 | 16.4x | 192.000-239.621 / 12.658-14.636 |
| emd, rilling/none/linear (n=2000) | 143.576 | 21.144 | 6.8x | 113.216-270.597 / 19.338-21.480 |
| eemd (n=2000, 20 draws) | 858.523 | 22.080 | 38.9x | 435.109-879.103 / 19.425-23.223 |
| eemd complementary (n=2000, 20 draws) | 1748.409 | 42.690 | 41.0x | 852.357-1862.476 / 39.470-45.209 |
| ceemdan (n=2000, 20 draws) | 1568.150 | 115.111 | 13.6x | 1035.344-1882.352 / 57.325-121.823 |
| decompose method=ceemd (n=2000, 20 draws) | 1727.085 | 94.580 | 18.3x | 953.572-1861.781 / 43.307-97.110 |
| analytic_signal (n=2000) | 0.208 | 0.212 | 1.0x | 0.128-0.212 / 0.094-0.221 |
| instantaneous_frequency (n=2000) | 0.641 | 0.660 | 1.0x | 0.313-0.654 / 0.259-0.668 |
| hilbert_spectrum (6 IMFs, n=20000) | 147.837 | 166.892 | 0.9x | 95.327-162.855 / 80.316-178.744 |
| marginal_spectrum (n_freq=128) | 1.986 | 2.223 | 0.9x | 1.264-2.286 / 1.093-2.404 |

The ranges of the reference column are wide for the ensemble methods; the ratio between the medians is therefore
uncertain by about a factor of two there, and the core column is steadier. Functions that are not in C stay at 1.0, and
their differences are noise.

The sizes of `docs/bench_parallel.py`, two rounds (`python docs/solutions/core_speed.py big`):

| function | reference ms | core ms | speed-up |
|---|---:|---:|---:|
| eemd (n=2000, 100 draws) | 2594 | 58.9 | 44x |
| ceemdan (n=2000, 100 draws) | 5595 | 134.9 | 41x |
| eemd (n=20000, 100 draws) | 31612 | 1730 | 18x |

The tutorial scripts of `docs/` end to end, one run each (`python docs/solutions/core_speed.py demos`):

| script | reference s | core s | speed-up |
|---|---:|---:|---:|
| demo_emd_algorithms.py | 11.4 | 2.1 | 5.4x |
| demo_ensemble.py | 118.3 | 6.7 | 17.5x |
| demo_realtime.py | 613.9 | 21.8 | 28.2x |
| demo_hilbert_spectrum.py | 1.7 | 1.5 | 1.1x |
| demo_user_guide.py | 12.1 | 2.1 | 5.8x |

The speed-up of the ensemble methods comes from the C loops and from the threads together; with `n_jobs=1` the core is
a single thread. Where the time of a call is mostly FFT, sorting and binning, as in the Hilbert spectrum, the core changes
nothing.

## Proof

* `tests/test_kernels.py`, `tests/test_ensemble_backends.py`, `tests/test_realtime_batched.py`: core against reference
  on the corpus, all eight option combinations, degenerate signals, uneven times, bad knots; reconstruction; independence
  from the number of threads.
* `tests/c/run_sanitizers.sh`: a standalone driver with exact-size buffers under AddressSanitizer, UBSan, LeakSanitizer
  and, where installed, valgrind; the scratch buffer has poisoned gaps between its arrays under AddressSanitizer.
* `tests/test_memory.py`: resident memory does not grow over hundreds of calls, the failing path included.
* `tools/crap.py`, `tools/mutate_c.py`: CRAP of the Python functions, and a mutation pass over the C sources.
