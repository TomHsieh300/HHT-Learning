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

Milliseconds per call, the median of seven rounds in which the two columns alternate, on Windows 11 with MSVC. The last
column is the lowest and highest round. `n_jobs=None` is a serial run on both backends, so the rows without `n_jobs` and
those with `n_jobs=1` are the same computation. Produced by `python docs/solutions/core_speed.py` on an otherwise idle machine;
on a busy one the reference column in particular can double.

| function | reference ms | core ms | speed-up | range over the rounds, reference / core ms |
|---|---:|---:|---:|---|
| find_extrema (n=2000) | 0.027 | 0.014 | 2.0x | 0.027-0.028 / 0.014-0.014 |
| natural_cubic_spline (200 knots, 2000 queries) | 0.262 | 0.019 | 13.6x | 0.259-0.268 / 0.019-0.020 |
| emd (n=2000) | 9.280 | 0.461 | 20.1x | 8.943-11.355 / 0.449-0.467 |
| emd (n=20000) | 125.361 | 7.545 | 16.6x | 112.605-131.858 / 7.346-8.299 |
| emd, rilling/none/linear (n=2000) | 70.201 | 12.144 | 5.8x | 68.412-77.942 / 11.784-12.772 |
| eemd (n=2000, 20 draws) | 243.824 | 12.521 | 19.5x | 235.831-370.598 / 12.072-15.100 |
| eemd complementary (n=2000, 20 draws) | 499.120 | 25.047 | 19.9x | 485.633-1179.789 / 24.248-26.584 |
| ceemdan (n=2000, 20 draws) | 525.396 | 32.173 | 16.3x | 514.762-1312.239 / 30.559-36.723 |
| eemd (n=2000, 20 draws, n_jobs=1) | 250.863 | 12.946 | 19.4x | 229.838-644.435 / 12.414-16.393 |
| ceemdan (n=2000, 20 draws, n_jobs=1) | 528.070 | 29.336 | 18.0x | 503.410-1312.166 / 27.341-32.010 |
| decompose method=ceemd (n=2000, 20 draws) | 509.895 | 25.594 | 19.9x | 484.130-1314.667 / 23.405-27.141 |
| analytic_signal (n=2000) | 0.045 | 0.046 | 1.0x | 0.045-0.093 / 0.046-0.047 |
| instantaneous_frequency (n=2000) | 0.133 | 0.136 | 1.0x | 0.133-0.448 / 0.132-0.138 |
| hilbert_spectrum (6 IMFs, n=20000) | 40.845 | 40.663 | 1.0x | 35.938-127.817 / 35.870-45.023 |
| marginal_spectrum (n_freq=128) | 0.656 | 0.671 | 1.0x | 0.638-1.496 / 0.654-0.676 |

Isolated slow rounds, mostly of the reference, come from other programs on the machine and move the range, not the median.
Functions that are not in C stay at 1.0.

The sizes of `docs/bench_parallel.py`, two rounds, serial (`python docs/solutions/core_speed.py big`):

| function | reference ms | core ms | speed-up |
|---|---:|---:|---:|
| eemd (n=2000, 100 draws) | 1230 | 66.0 | 19x |
| ceemdan (n=2000, 100 draws) | 2412 | 159.7 | 15x |
| eemd (n=20000, 100 draws) | 11930 | 872 | 14x |

The tutorial scripts of `docs/` end to end, one run each (`python docs/solutions/core_speed.py demos`):

| script | reference s | core s | speed-up |
|---|---:|---:|---:|
| demo_emd_algorithms.py | 9.0 | 2.4 | 3.8x |
| demo_ensemble.py | 69.5 | 5.7 | 12.3x |
| demo_realtime.py | 345.3 | 24.0 | 14.4x |
| demo_hilbert_spectrum.py | 1.9 | 1.8 | 1.1x |
| demo_user_guide.py | 12.2 | 2.0 | 6.1x |

The speed-up of the ensemble methods is that of the C loops: the default run is serial, and `n_jobs` adds threads on top
(the section on real-time CEEMD in [realtime_hht.md](realtime_hht.md) shows the scaling). Where the time of a call is
mostly FFT, sorting and binning, as in the Hilbert spectrum, the core changes nothing.

## Proof

* `tests/test_kernels.py`, `tests/test_ensemble_backends.py`, `tests/test_realtime_batched.py`: core against reference
  on the corpus, all eight option combinations, degenerate signals, uneven times, bad knots; reconstruction; independence
  from the number of threads.
* `tests/c/run_sanitizers.sh`: a standalone driver with exact-size buffers under AddressSanitizer, UBSan, LeakSanitizer
  and, where installed, valgrind; the scratch buffer has poisoned gaps between its arrays under AddressSanitizer.
* `tests/test_memory.py`: resident memory does not grow over hundreds of calls, the failing path included.
* `tools/crap.py`, `tools/mutate_c.py`: CRAP of the Python functions, and a mutation pass over the C sources.
