# User guide: from a signal to a Hilbert spectrum

A practical walk through the whole pipeline with one entry point, `decompose`: pick a method,
get the IMFs, read their frequencies, build a spectrum. It is a how-to, not a derivation; the
theory is in the [tutorials](../README.md#tutorials), and every function is specified in
[api.md](api.md). The numbers in the method comparison, the reproducibility table, the cost ratios and the pitfalls are printed by [demo_user_guide.py](demo_user_guide.py); the parallel and numba timings are printed by [bench_parallel.py](bench_parallel.py); the memory figures are computed from the formula given with them.

* [Install and build the compiled core](#install-and-build-the-compiled-core)
* [The pipeline in five lines](#the-pipeline-in-five-lines)
* [One call, four methods](#one-call-four-methods)
* [The same signal through all four](#the-same-signal-through-all-four)
* [Which method should I use?](#which-method-should-i-use)
* [Reproducibility and cost](#reproducibility-and-cost)
* [Pitfalls](#pitfalls)
* [Reproduce the numbers](#reproduce-the-numbers)

## Install and build the compiled core

Python 3.10 or newer, with NumPy (1.25 or newer) as the only runtime dependency. From a checkout:

```powershell
pip install .            # as a library
pip install -e ".[dev]"  # for development: editable, with pytest and matplotlib
```

That is enough for every function: without the compiled core they run on the NumPy code. The
compiled core makes `emd`, `eemd`, `ceemd` and `ceemdan` 6 to 20 times faster
([compiled_core.md](compiled_core.md#speed)). `pip install` does not compile it; build it once
after installing:

```powershell
python -m hht._build_core
```

On success the command prints the path of the library it wrote, for example
`...\src\hht\_lib\hhtcore.dll` (`hhtcore.so` on Linux, `hhtcore.dylib` on macOS). It goes into the
`_lib` folder of the installed package: inside the checkout for an editable install, inside
`site-packages` otherwise, so that folder must be writable (a virtual environment is). Where it is
not, set `HHT_LIBRARY` to a writable path, both when building and when running: the build writes
the library there and the package loads it from there. A wheel never contains the library, since
it would tie the wheel to one platform; every installation builds its own.

### A C compiler

| system | what to install | found as |
|---|---|---|
| Windows | Visual Studio Build Tools (or Visual Studio) with the workload "Desktop development with C++", which brings the component "MSVC x64/x86 build tools" | located through `vswhere`, so no Developer Command Prompt is needed; `cl` already on `PATH` is used directly |
| Windows, no MSVC | gcc or clang on `PATH` (MinGW-w64, LLVM) | tried after MSVC |
| macOS | the Command Line Tools: `xcode-select --install` | `clang` / `cc` |
| Linux | gcc from the distribution, e.g. `sudo apt install build-essential` | `gcc` |

The search order is MSVC (Windows only), then `$CC`, `gcc`, `clang`, `cc`. Set `CC` to pick a
compiler: `$env:CC = "clang"` in PowerShell, `CC=clang python -m hht._build_core` in a POSIX shell.
On Windows MSVC comes first because a library built by MinGW gcc may need MinGW's runtime DLLs on
`PATH` to load.

### Check that the core is used

```powershell
python -c "import hht; print(hht.backend())"
```

`core` means the compiled core serves the calls, `reference` means the NumPy code does. Start a new
Python process after building: a running process checks for the library once, at its first call,
and keeps that answer.

To force a choice, set `HHT_CORE` before the call: `0` always uses NumPy, `1` requires the core
and raises `RuntimeError` with the reason when it is missing, `auto` (the default) uses the core
when it loads. `HHT_CORE=1` is also the quickest way to find out why `backend()` says
`reference`:

```powershell
$env:HHT_CORE = "1"; python -c "import hht; hht.backend()"; Remove-Item Env:HHT_CORE
```

### When to rebuild

* **After every change to `src/hht/_c`**, including a `git pull` or an upgrade of `hht` that brings
  one. The build writes the digest of the sources next to the library (`hhtcore.dll.sha256`), and
  the loader refuses a library whose digest differs from the sources it finds, so a stale library
  is reported instead of running old code. `pip` does not remove the library on an upgrade,
  because it did not install it. A library built by hand, without that file, is not checked.
  Rebuilding works while another process (a notebook, a test run) has the library loaded: the new
  one is compiled in a temporary folder and put in place, the old one is moved aside and deleted
  by a later build once no process holds it, and a failed build leaves the old one as it was.
* **On another operating system or processor architecture.** The library is native code for the
  machine that built it.
* **Not** for a new Python version as such: the library is loaded through `ctypes` and does not
  depend on the Python ABI. An installation of `hht` into another Python's `site-packages` is a
  new copy of the package, though, and needs its own build.

### Troubleshooting

| what you see | cause | what to do |
|---|---|---|
| `no C compiler found (set CC, or install gcc or clang)` | no MSVC and none of `$CC`, `gcc`, `clang`, `cc` on `PATH` | install a compiler from the table above, open a new terminal so that `PATH` is reloaded, build again |
| `cl failed:` or `gcc failed:` followed by compiler output | the sources did not compile | the lines after it are the compiler's own messages; report them with the compiler version. Warnings alone do not fail the build unless `HHT_WERROR=1` is set |
| `PermissionError` from the build | the package folder is not writable (a system Python) | use a virtual environment or an editable install |
| `backend()` says `reference` right after a successful build | the same Python process checked before the build, or `HHT_CORE=0` is set | start a new process; unset `HHT_CORE` |
| `HHT_CORE=1 but the compiled core is unavailable: not built (hhtcore.dll is missing)` | the library is not where the package looks | build it; if `HHT_LIBRARY` is set, it names the file loaded instead, so build to that path or unset it |
| `... could not be loaded (...)` | the file exists but the system cannot load it: built for another architecture, or a MinGW build missing its runtime DLLs | build with MSVC on Windows, or with the compiler of this machine |
| `... has ABI version N, expected M` | the library was built from other sources than the installed Python code | build again |
| `... was built from other sources than these` | the C sources changed since the build (a `git pull`, an upgrade) | build again |

## The pipeline in five lines

```python
import numpy as np
from hht import decompose, instantaneous_frequency, hilbert_spectrum, marginal_spectrum

fs = 100.0
t = np.arange(0, 20, 1 / fs)
x = ...                                              # your uniformly sampled signal

res = decompose(x, t, method="ceemdan", n_ensemble=30, seed=0)   # IMFs + residue
f = instantaneous_frequency(res.imfs[1], fs)                      # frequency, amplitude, phase of one IMF
hs = hilbert_spectrum(res.imfs, fs, fmax=20.0, trim=100)          # time-frequency picture of all IMFs
h = marginal_spectrum(hs)                                         # how much weight at each frequency
```

`trim=100` drops the first and last 100 samples (1 s here) of every IMF: both EMD and the
FFT-based Hilbert transform are unreliable at the ends of the record.

## One call, four methods

`decompose(x, t=None, *, method="emd", **options)` calls the function of that name and returns its
result unchanged:

| `method` | Same as | Result | Options it takes |
|---|---|---|---|
| `"emd"` (default) | `emd(x, t, ...)` | `EMDResult` | `max_imfs`, `sd_threshold`, `max_sifts`, `stopping`, `theta1`, `theta2`, `alpha`, `boundary`, `interpolation` |
| `"eemd"` | `eemd(x, t, ...)` | `EnsembleResult` | `n_ensemble`, `noise_std`, `complementary`, `max_imfs`, `seed`, `sd_threshold`, `max_sifts`, `emd_options`, `n_jobs` |
| `"ceemd"` | `eemd(x, t, complementary=True, ...)` | `EnsembleResult` | as `eemd`, without `complementary` |
| `"ceemdan"` | `ceemdan(x, t, ...)` | `EnsembleResult` | as `eemd`, without `complementary` |

Both result types have `.imfs` (one row per IMF, fastest first) and `.residue`. Only
`EMDResult` has `.n_sifts`; only `EnsembleResult` has `.n_trials` and `.imfs_std`. An option the
chosen method does not take is a `TypeError`.

## The same signal through all four

The test signal is a slow 0.5 Hz tone plus a 12 Hz burst that lasts only from 8 s to 12 s, plus
a little white noise (sd 0.05). The burst is intermittent, which is the classic way to make
plain EMD mix modes. All four methods were run with `decompose` on the same data; the ensemble
methods use 30 noisy copies (`ceemd`: 15 draws, each used as `+w` and `-w`).

| method | result type | #IMF | max&#124;sum − x&#124; | corr with slow tone | corr with burst | burst found in IMF | rms of that IMF outside the burst |
|---|---|---|---|---|---|---|---|
| `emd` | `EMDResult` | 6 | 4.4e-16 | 0.798 | 0.960 | 1 | 0.043 |
| `eemd` | `EnsembleResult` | 9 | 1.5e-01 | 0.990 | 0.958 | 2 | 0.026 |
| `ceemd` | `EnsembleResult` | 9 | 8.9e-16 | 0.993 | 0.973 | 2 | 0.021 |
| `ceemdan` | `EnsembleResult` | 8 | 4.4e-16 | 0.994 | 0.977 | 2 | 0.023 |

![The IMF that best matches the burst, per method](figures/guide_methods.png)

What the table shows:

* **All four find the burst** (correlation 0.96 to 0.98), so on this signal the burst is not what
  separates them.
* **The slow tone is what plain EMD handles worst.** The best match to it, among the IMFs and
  the residue, has correlation 0.80 for `emd` against 0.99 for each ensemble method.
* **Where the noise goes differs.** In `emd` the burst IMF is IMF 1 and still carries more of the
  background noise (rms 0.043 outside the burst). In the ensemble methods IMF 1 absorbs the
  noise, the burst is IMF 2, and its rms outside the burst is lower (0.021 to 0.026).
* **`eemd` does not add up exactly.** `imfs.sum(0) + residue` differs from `x` by up to 0.15, the
  average of the added noise. `ceemd` cancels it (to 9e-16) and `ceemdan` is exact by construction.
* **The number of IMFs differs** (6, 9, 9, 8), so IMF 2 of one method is not IMF 2 of another.
  Find the IMF you want by its content, as the correlation columns do.

No method wins on every count. Inside the burst, the median instantaneous amplitude of the
burst IMF is 0.51 for `emd` (the true amplitude is 0.5) but only 0.31 to 0.38 for the ensemble
methods, and the burst IMF holds 0.41 to 0.59 of the energy that the true burst has there
(1.04 for `emd`, which also contains noise). Part of the rest sits in IMF 1: 18% of the burst
energy for `eemd`, 14% for `ceemd`, 8% for `ceemdan`. The ensemble methods buy better separation
and a cleaner slow tone at the cost of amplitude fidelity, and of speed.

## Which method should I use?

| Situation | Method | Why |
|---|---|---|
| A first look, a clean signal, or you need speed | `emd` | One decomposition, deterministic, exact reconstruction. |
| Intermittent components or noise, and you want the IMFs to sum to `x` | `ceemd` or `ceemdan` | Less mode mixing; exact (or rounding-level) reconstruction. |
| The same, and you want the number of modes not to depend on the noise draw | `ceemdan` | Every mode is the average of `n_ensemble` sifts. It is the slowest. |
| You want a spread of each IMF over the trials | `eemd` or `ceemd` | They return `imfs_std`; `ceemdan` returns `None`. |
| Plain averaging is fine and the leftover noise is acceptable | `eemd` | The simplest ensemble; the reconstruction error is of the order `noise_std * std(x) / sqrt(n_ensemble)`. |

These are defaults to start from, not rules. Judge the result on your data: do the IMFs have the
frequencies you expect, and do the surprising ones disappear when you change `seed` or
`n_ensemble`? The mechanisms are derived in [ensemble_emd.md](ensemble_emd.md).

## Reproducibility and cost

`emd` is deterministic. The ensemble methods are random and reproduce only for a fixed `seed`:

| method | max &#124;difference&#124;, same seed twice | max &#124;difference&#124;, seed 1 vs 2 |
|---|---|---|
| `emd` | 0 | 0 |
| `eemd` | 0 | 0.47 |
| `ceemd` | 0 | 0.42 |
| `ceemdan` | 0 | 0.31 |

Always pass `seed` when a result will be quoted, and report `n_ensemble` and `noise_std` with it.
A difference of that size between seeds on a few-second signal is the noise-assisted methods
being sensitive to the draw, so increase `n_ensemble` until the quantity you care about stops
changing.

The costs below are those of the NumPy reference (`HHT_CORE=0`). With the compiled core built
([Install and build the compiled core](#install-and-build-the-compiled-core)), `emd`, `eemd`, `ceemd` and `ceemdan` run 6 to 20 times faster and the
numba switch below no longer applies; see [compiled_core.md](compiled_core.md#speed).

Cost: an ensemble run is `n_ensemble` decompositions (`ceemd`: twice the number of draws).
On this 2000-sample signal with `n_ensemble=30`, `eemd` and `ceemd` took about 36 and 37 times as
long as `emd`, and `ceemdan` about 63 times (0.01 s, 0.37 s, 0.38 s and 0.65 s on the machine that
printed these numbers; the ratios are indicative, the seconds are not). The spline solver is a
Python loop, so the cost grows with the record length. 
With numba installed, `HHT_NUMBA=1` compiles that loop and the evaluation of the spline (see
[api.md](api.md#natural_cubic_spline)). [bench_parallel.py](bench_parallel.py) `numba` times the same
calls with it off and on (second of three runs, the compile done before timing; the speed-up was
2.2 to 3.8 times in every run) and checks that the IMFs are identical:

| call | `HHT_NUMBA` unset | `HHT_NUMBA=1` | speed-up | identical IMFs |
|---|---|---|---|---|
| `emd`, 20000 samples | 0.12 s | 0.04 s | 3.09x | yes |
| `emd`, 1000000 samples, 4 IMFs | 6.38 s | 1.75 s | 3.64x | yes |
| `eemd`, 2000 samples, 30 draws | 0.40 s | 0.16 s | 2.55x | yes |
| `ceemdan`, 2000 samples, 30 draws | 0.83 s | 0.34 s | 2.42x | yes |
| `eemd`, 20000 samples, 30 draws | 3.80 s | 1.31 s | 2.90x | yes |
| `ceemdan`, 20000 samples, 30 draws | 8.03 s | 2.88 s | 2.79x | yes |

Only those two steps are compiled and the rest stays NumPy, so a whole run is 2 to 4 times faster,
not tens of times. It is independent of `n_jobs`, and the two can be combined.

**The spectrum grid.** With the default `n_time=None`, `hilbert_spectrum` builds a grid with
`n_freq * N` cells, and filling it densely once per IMF used to be most of its time. The package
now touches only the cells that receive weight whenever the grid has more than 16 cells per sample,
with no change to the result; this needs no numba. `bench_parallel.py spectrum` times it against
the dense fill (10 and 12 IMFs of a noisy record, `fmax=25`):

| samples | dense fill | default | speed-up | identical fields |
|---|---|---|---|---|
| 20000 | 0.108 s | 0.043 s | 2.48x | yes |
| 200000 | 1.435 s | 0.614 s | 2.34x | yes |

With a coarse `n_time` the grid is small and the dense fill is used.

**Memory.** `ceemdan` keeps the noise modes of every draw in memory: about `n_ensemble * floor(log2(n)) * n * 8` bytes with the default `max_imfs` (that many modes, plus one extra noise mode per draw), which is about 0.22 GB for 20,000 samples but about 15 GB for 1,000,000 samples and the default 100 draws. Lower `n_ensemble` or `max_imfs` for long records.

**Parallel runs.** `n_jobs` spreads the trials of `eemd`, `ceemd` and `ceemdan` over worker
processes (over threads on the compiled core, with no start-up cost), and for a given `seed` the IMFs
are bit-for-bit the same for every value on the same backend
(`decompose(..., method="ceemdan", n_jobs=8)` works the same way). Starting the pool costs about a
second, so it pays only when the serial run takes several seconds.
[bench_parallel.py](bench_parallel.py) timed `n_ensemble=100` on a 22-core machine, on the reference:

| method | samples | `n_jobs=1` | 2 | 4 | 8 | 16 | -1 (all 22) |
|---|---|---|---|---|---|---|---|
| `eemd` | 2000 | 1.10 s | 1.28 s | 1.01 s | 0.95 s | 1.48 s | 2.05 s |
| `ceemdan` | 2000 | 5.84 s | 2.19 s | 1.24 s | 1.20 s | 1.82 s | 2.26 s |
| `eemd` | 20000 | 26.4 s | 11.6 s | 5.3 s | 3.2 s | 3.2 s | 3.9 s |
| `ceemdan` | 20000 | 49.0 s | - | - | 6.4 s | - | - |

On the short `eemd` run the pool does not pay: 2 to 4 workers are no faster than one and
all cores is slower. On the runs that take tens of seconds it gives 8.4x (`eemd`) and 7.7x
(`ceemdan`) with 8 workers, and more workers than that do not help (16 and all-cores are no
faster). Use a moderate number such as 4 to 8, not `-1` by default. The seconds depend on the
machine; the ratios are indicative. A script that sets `n_jobs > 1` needs the usual
`if __name__ == "__main__":` guard whenever the start method is "spawn" or "forkserver": the default on
Windows and macOS, and on Linux from Python 3.14.

## Pitfalls

* **Do not take the instantaneous frequency of the raw signal.** For this two-component signal
  it swings from −4.6 Hz to +4.0 Hz, which is nonsense. Decompose first and use it on one IMF:
  inside the burst, the burst IMF of `ceemdan` has a median frequency of 11.98 Hz.
* **Trim the ends.** `hilbert_spectrum(..., trim=...)` excludes the end samples of every IMF.
  With `trim=100` the weight that could not be placed on the grid was 0.2% (`hs.dropped`); a large
  `dropped` means the input was not a clean set of IMFs or the frequency range is too narrow.
* **Do not compare IMFs by index** across methods or across `seed`s (see above).
* **Uniform sampling for the Hilbert part.** `decompose` accepts uneven `t`, but
  `instantaneous_frequency` and `hilbert_spectrum` assume uniform samples and take `fs`.
* **The residue is part of the decomposition.** A slow component can end up in it rather than in
  an IMF (the slow-tone correlation above includes the residue for that reason).
* **Check the options you did not set.** The defaults (`sd_threshold=0.05`, mirror boundary,
  cubic splines, `noise_std=0.2`, `n_ensemble=100`) are reasonable starting points, not
  tuned for your data; the effect of the EMD ones is measured in
  [emd_algorithms.md](emd_algorithms.md) and of the ensemble ones in [ensemble_emd.md](ensemble_emd.md).

## Reproduce the numbers

```powershell
python docs/demo_user_guide.py
```

It takes about 30 seconds, prints every number in this guide and writes
`docs/figures/guide_methods.png`. The timings depend on the machine.
