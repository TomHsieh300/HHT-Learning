# The compiled core

The hot paths of the package, the extrema, the spline envelopes, the sifting, the loops of the ensemble methods and the
Hilbert-transform stage of the repeated CEEMD of the [real-time tutorial](realtime_hht.md), exist twice: as NumPy code (the **reference**, the definition of what is correct) and as a C library (the **core**).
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
Kernels interface     _kernels.py: find_extrema, spline, sift_rows, emd_rows, analytic_rows, follow_rows; open_kernels(n_jobs)
  |                         |
ReferenceKernels         CoreKernels
_reference.py            _core.py   <- the only module that imports ctypes
(NumPy code in place)       |
                         src/hht/_c/   extrema, spline, envelope, sift, emd, fft, analytic, phase, follow
```

The kernels work on a batch of rows: `emd_rows` decomposes every row of a matrix, `sift_rows` takes the first IMF of
every row. `eemd`, `ceemd` and `ceemdan` draw their noise with NumPy, build the rows of a batch, hand them to the kernels
and combine the results in trial order; a new decomposition built from these two calls needs no new C.
`decompose` looks its method up in a registry (`hht.methods.METHODS`).

`follow_rows` takes the components of a batch of repeats, a `(repeats, components, n)` array, and does what the tracker does
with each repeat: the analytic signal of every component by FFT, its unwrapped phase, the median of its instantaneous
frequency, the choice of the component (the first whose median lies in the band and that is nearest to the reference
frequency, or the most energetic one), and the frequency and the amplitude of that component. It returns, per repeat,
whether a component was found, which one, the frequency and amplitude over the window and the median of that frequency;
a repeat without a component in the band is all zero. `analytic_rows` is the analytic signal of the rows of a matrix
by itself. The FFT of the core accepts any length: a Stockham FFT of radix 4, 2, 3 and 5 for lengths whose prime factors
are 2, 3 and 5 (250, 500, 2500), and Bluestein's algorithm on that FFT for the others (844 = 4 · 211). The tables of the
transform (twiddle factors, and for Bluestein the chirp and its spectrum) are built once per call, into a buffer that NumPy
owns, and only read afterwards, so the threads share them.

## Memory rules

* The core never allocates, frees or returns a pointer. Every buffer, the scratch space included, is allocated by NumPy
  and freed by NumPy; the C functions read and write inside the sizes the bridge passes, sized by
  `hht_scratch_doubles(n)` and `hht_scratch_ints(n)`, and for the Hilbert stage `hht_plan_doubles(n)` (the tables of the FFT, built
  by `hht_plan_build` and shared read-only by all threads) and `hht_analytic_scratch_doubles(n)` or
  `hht_follow_scratch_doubles(n)` (one buffer per thread). There is nothing to leak and no allocation to fail.
* There is no global or static mutable state. Each call (each thread) has its own scratch.
* Every function returns a status. Knots that do not increase give `ValueError`, as in the reference; a bad buffer size
  is refused by the bridge before the C code runs. Too few extrema end a decomposition, they are not an error.
* Sizes and indices are `int64_t`.

## Determinism

Rows are independent and each is written to its own place, so the result does not depend on how many threads ran them
or how the rows were split. The sums over trials are taken in trial order in NumPy. `n_jobs` therefore changes only the
time. The decompositions of core and reference are equal to the last bit (the tests demand `assert_array_equal` for
every option combination): both do the same operations in the same order, the sums of squares of the stopping rules
added from the first sample to the last, the cubes of the spline as `a*a*a` and the linear envelope written out, and
the core is built without contraction. That matters because sifting makes discrete decisions, and a last-bit
difference in a sum compared with a threshold changes the number of sifts.

`follow_rows` is the same: each repeat is written to its own place, and neither the number of threads nor the way the
repeats are cut into blocks changes a bit of the result (the tests compare 1, 2, 3, 8 and 40 threads with
`assert_array_equal`). Against the NumPy code the frequency agrees to 1e-12 Hz and the amplitude to 1e-10 on the corpus, and
the analytic signal to 1e-11 for lengths up to 4099, primes included (the FFTs differ). Three discrete decisions can in principle differ at a
rounding boundary: a step of the phase of almost exactly half a turn (`unwrap`), a median frequency at the very edge of the
band, and two components of the same score (the first wins in both; the energies are summed in the same order). A zero that the transform leaves as -0 would turn `atan2(0, -0)` into π, so the core makes
every zero of the analytic signal +0. The FFT of NumPy gives -0 for silent rows of some lengths (211, 844); that leaves
the median frequency of such a row at 0, so the choice is the same.

## What is not in C, and why

* **The public Hilbert transform: `analytic_signal`, `instantaneous_frequency`, the spectrum.** They stay in NumPy: a call is
  one FFT of NumPy's compiled pocketfft, and the FFT of the core is not faster than it on one thread (the speed of
  `analytic_rows` is in [Speed](#speed)). What the core gains in the real-time tutorial is the stage as a whole,
  `follow_rows`, which runs on all threads instead of in the calling thread, with the unwrap, the median and the choice done
  without intermediate arrays.
* **The noise of the repeated CEEMD.** It is drawn by `numpy.random.default_rng` for each `SeedSequence` child. The same draw
  from C would need SeedSequence, PCG64 and the ziggurat sampler of NumPy, with their tables and the `log` and `exp` of the
  platform. It takes about 0.03 ms of the 1.1 ms of a repeat of 250 samples (see [realtime_hht.md](realtime_hht.md)), so it stays in NumPy.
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

The Hilbert stage of the real-time CEEMD, one thread, 64 repeats of 9 components and 576 rows (`python docs/solutions/core_speed.py hilbert`):

| function | reference ms | core ms | speed-up | range over the rounds, reference / core ms |
|---|---:|---:|---:|---|
| follow_rows (64 repeats of 9 components, n=250) | 15.489 | 7.299 | 2.1x | 14.466-15.938 / 7.195-9.043 |
| analytic_rows (576 rows, n=250) | 3.671 | 4.060 | 0.9x | 3.435-3.917 / 3.991-4.432 |
| follow_rows (64 repeats of 9 components, n=500) | 29.613 | 13.933 | 2.1x | 28.944-31.815 / 13.420-14.521 |
| analytic_rows (576 rows, n=500) | 7.352 | 6.988 | 1.1x | 7.241-8.135 / 6.841-7.186 |
| follow_rows (64 repeats of 9 components, n=844) | 82.198 | 84.867 | 1.0x | 74.773-86.777 / 81.858-93.409 |
| analytic_rows (576 rows, n=844) | 42.135 | 72.751 | 0.6x | 39.271-42.629 / 69.190-76.266 |
| follow_rows (64 repeats of 9 components, n=2500) | 247.571 | 82.224 | 3.0x | 199.101-315.429 / 78.334-93.109 |
| analytic_rows (576 rows, n=2500) | 88.074 | 117.043 | 0.8x | 67.892-90.797 / 100.682-138.211 |

`follow_rows` is faster than the NumPy stage at 250, 500 and 2500 samples, where it saves the intermediate arrays and the unwrap, and equal at 844 samples (1.0 times). `analytic_rows` alone is not faster than pocketfft: for lengths with a large prime factor (844 = 4 x 211) the core uses Bluestein's algorithm, which costs about two transforms of a larger, 5-smooth length, and it is slower there (0.6 times). The gain of the real-time tutorial comes from running the stage on all threads, not from the transform.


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
mostly FFT, sorting and binning, as in the Hilbert spectrum, the core changes nothing. The `demo_realtime.py` row was measured before the Hilbert stage moved to C and has not been measured again.

## Proof

* `tests/test_kernels.py`, `tests/test_ensemble_backends.py`, `tests/test_realtime_batched.py`: core against reference
  on the corpus, all eight option combinations, degenerate signals, uneven times, bad knots; reconstruction; independence
  from the number of threads.
* `tests/c/run_sanitizers.sh`: a standalone driver with exact-size buffers under AddressSanitizer, UBSan, LeakSanitizer
  and, where installed, valgrind; the scratch buffer has poisoned gaps between its arrays under AddressSanitizer.
* `tests/test_memory.py`: resident memory does not grow over hundreds of calls, the failing path included.
* `tests/test_follow_rows.py`, `tests/test_follow_core.py`: `analytic_rows` and `follow_rows` against the NumPy oracle for both rules, ties, the edges of the band, lag and length limits, FFT lengths up to 4099 including large primes; results bit-identical for 1, 2, 3, 8 and 40 threads.
* `tests/c/driver_hilbert.c`: the FFT, unwrap, median and selection with exact-size buffers, plan and scratch sizes pinned, refusals checked; every line of the new sources is run, and the poisoned gaps are written to under AddressSanitizer.
* `tools/mutate_c.py` over `fft.c`, `analytic.c`, `phase.c`, `follow.c` and `scratch.c`: 262 of 274 mutants are caught. The other 12 give the same result: a comparison moved onto its tie (`<` for `<=`, `>` for `>=`) where both branches yield one value (`phase.c`: the unwrap at a jump of exactly half a turn, the extremes of the median, the lower index of `phase_rate`), `+π` for `-π` modulo a turn, radix 4 against two radix-2 stages (the same transform, rounded differently), and `<` for `<=` in loops of `fft.c` that write one element of a neighbouring scratch slot which is overwritten afterwards.
* `tools/crap.py`, `tools/mutate_c.py`: CRAP of the Python functions, and a mutation pass over the C sources.
