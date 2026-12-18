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
  the rest is a few vectorised calls; the measured ratio is 1.0.
* **Spectrum binning.** In a Hilbert spectrum of six IMFs of 20000 samples, the binning is about a quarter of the time and the FFT,
  unwrap and the division of the grid the rest; moving it to C would give at most 1.3 times and would have to sum each cell's
  weights in groups to stay bit-equal with the NumPy version.

## Speed

<!-- SPEED -->

## Proof

* `tests/test_kernels.py`, `tests/test_ensemble_backends.py`, `tests/test_realtime_batched.py`: core against reference
  on the corpus, all eight option combinations, degenerate signals, uneven times, bad knots; reconstruction; independence
  from the number of threads.
* `tests/c/run_sanitizers.sh`: a standalone driver with exact-size buffers under AddressSanitizer, UBSan, LeakSanitizer
  and valgrind; the scratch buffer has poisoned gaps between its arrays under AddressSanitizer.
* `tests/test_memory.py`: resident memory does not grow over hundreds of calls, the failing path included.
* `tools/crap.py`, `tools/mutate_c.py`: CRAP of the Python functions, and a mutation pass over the C sources.
