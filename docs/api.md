# API reference

Everything listed here is importable from the top-level package (`from hht import ...`) and is
the supported public surface. Modules and names that start with an underscore are internal and
may change without notice. How the pieces fit together is in [architecture.md](architecture.md).

* [Conventions](#conventions)
* [Choosing a method](#choosing-a-method): `decompose`
* [Decomposition](#decomposition): `emd`, `EMDOptions`, `EMDResult`, `find_extrema`
* [Ensemble methods](#ensemble-methods): `eemd`, `ceemdan`, `EnsembleResult`
* [Hilbert transform and instantaneous frequency](#hilbert-transform-and-instantaneous-frequency): `analytic_signal`, `hilbert`, `instantaneous_frequency`, `InstantaneousFrequency`
* [Hilbert spectrum](#hilbert-spectrum): `hilbert_spectrum`, `marginal_spectrum`, `HilbertSpectrum`
* [Following an IMF over repeats](#following-an-imf-over-repeats): `postprocess`, `phase_rate`, `repeat_ceemd`, `RepeatResult`, `FOLLOW_RULES`
* [Interpolation](#interpolation): `natural_cubic_spline`
* [Package metadata](#package-metadata): `__version__`, `backend`
* [Errors](#errors)

## Conventions

* **Signals** are 1-D arrays (anything `numpy.asarray` accepts) of finite floats. NaN or infinity
  is rejected with `ValueError`.
* **Sample times** `t` default to `0, 1, 2, ...`. They must be finite and strictly increasing
  (`ValueError` otherwise). `emd`, `eemd` and `ceemdan` accept uneven times;
  the Hilbert-transform functions need uniform sampling (they use an FFT) and take a sampling
  rate `fs` instead.
* **Frequencies** are in cycles per unit of the time axis (`fs` in Hz gives Hz).
* **Results** are `NamedTuple`s, so they can be unpacked (`imfs, residue, n_sifts = emd(x)`) or
  read by field name (`res.imfs`).
* **Randomness** comes only from the `seed` argument of `eemd`, `ceemdan` and `repeat_ceemd`;
  with the same seed the output is reproducible. `emd` and everything else is deterministic.
* **Numbers** given as arguments (`fs`, `dt`, `power`, `t0`, `noise_std`, frequencies) must be
  real numbers, and a bool is not one; counts must be integers.
* **Backends.** The numerical kernels (extrema, spline, sifting, the ensemble loops) run on the NumPy reference or, when it is built, on a compiled C core; see [compiled_core.md](compiled_core.md). The decompositions are equal to the last bit; the Hilbert transform of the core uses its own FFT and agrees to rounding. `backend()` says which one serves the next call.
* **Inputs are validated once, where they enter** (the public functions). Code behind them trusts
  what it receives.

## Choosing a method

### `decompose`

```python
decompose(x, t=None, *, method="emd", **options) -> EMDResult | EnsembleResult
```

One entry point for the four methods. It is a thin dispatcher: it calls the function of that
name with `x`, `t` and `options`, and returns its result unchanged.

| `method` | Calls | Returns |
|---|---|---|
| `"emd"` (default) | `emd(x, t, **options)` | [`EMDResult`](#emdresult) |
| `"eemd"` | `eemd(x, t, **options)` | [`EnsembleResult`](#ensembleresult) |
| `"ceemd"` | `eemd(x, t, complementary=True, **options)` | `EnsembleResult` |
| `"ceemdan"` | `ceemdan(x, t, **options)` | `EnsembleResult` |

**Raises** `ValueError` for an unknown `method` (the message lists the choices) and for passing
`complementary` together with `"ceemd"`, which already implies it. An option the chosen method
does not take (`n_ensemble` with `"emd"`, `complementary` with `"ceemdan"`) raises `TypeError`,
exactly as calling that method directly would. The result type depends on the method; use the
`isinstance` check or the method name you passed if you need to tell them apart.

```python
from hht import decompose

res = decompose(x, t, method="ceemdan", n_ensemble=50, seed=0)
```

## Decomposition

### `emd`

```python
emd(x, t=None, max_imfs=None, sd_threshold=0.05, max_sifts=100,
    stopping="sd", theta1=0.05, theta2=0.5, alpha=0.05,
    boundary="mirror", interpolation="cubic") -> EMDResult
```

Decompose `x` into intrinsic mode functions (IMFs) plus a residue, so that
`imfs.sum(axis=0) + residue` reproduces `x` to rounding error.

| Parameter | Meaning |
|---|---|
| `x` | 1-D signal. |
| `t` | Sample times, same shape as `x`, finite and strictly increasing. Default `0, 1, 2, ...`. Uneven sampling is allowed. |
| `max_imfs` | Stop after this many IMFs. `None` means until the residue is monotonic. |
| `sd_threshold` | Sifting stops when the SD criterion drops below this value (used when `stopping="sd"`). |
| `max_sifts` | Hard cap on sifting iterations per IMF. |
| `stopping` | `"sd"` or `"rilling"`. |
| `theta1`, `theta2`, `alpha` | Thresholds of the Rilling criterion; ignored unless `stopping="rilling"`. |
| `boundary` | `"mirror"` mirrors the extrema about both ends; `"none"` uses the raw extrema. |
| `interpolation` | `"cubic"` (natural cubic spline) or `"linear"`. |

The last six parameters are exactly the fields of [`EMDOptions`](#emdoptions); `emd` builds one
from them, so the defaults and the validation live in one place.

**Returns** an [`EMDResult`](#emdresult).
**Raises** `ValueError` for a signal that is not 1-D or contains NaN/inf, for `t` whose shape
differs from `x` or that is not finite and strictly increasing, for `max_imfs` or `max_sifts` that is not an integer of at least 1, for `sd_threshold` that is negative or not finite, and for an unknown `stopping`, `boundary` or `interpolation`. With
`stopping="rilling"` it also rejects non-positive `theta1`/`theta2` and `alpha` outside `[0, 1]`.

```python
import numpy as np
from hht import emd

t = np.arange(0, 10, 0.01)
x = np.cos(2 * np.pi * 10 * t) + 2 * np.cos(2 * np.pi * t)
imfs, residue, n_sifts = emd(x, t=t)
```

Behaviour that is easy to miss: extrema are strict local maxima/minima and a plateau counts as one
extremum at its last sample; the decomposition ends when the residue has fewer than 3 extrema,
carries only rounding noise, or `max_imfs` is reached. The reasoning behind each choice is in
[emd_algorithms.md](emd_algorithms.md).

### `EMDOptions`

```python
EMDOptions(stopping="sd", theta1=0.05, theta2=0.5, alpha=0.05,
           boundary="mirror", interpolation="cubic")
EMDOptions.coerce(value) -> EMDOptions
```

A frozen dataclass bundling the sifting options. It validates itself on construction (the same
rules and messages as the matching `emd` arguments), so an `EMDOptions` that exists is valid.
It does not contain `sd_threshold` or `max_sifts`: the ensemble methods manage those themselves.

`EMDOptions.coerce(value)` turns `None` (all defaults), a mapping of option names, or an
`EMDOptions` into an `EMDOptions`. A mapping with an unknown key raises `ValueError`; any other
type raises `TypeError`.

### `EMDResult`

| Field | Type | Meaning |
|---|---|---|
| `imfs` | `ndarray (n_imfs, n_samples)` | IMFs, fastest oscillation first. Shape `(0, n_samples)` if there are none. |
| `residue` | `ndarray (n_samples,)` | What is left after removing the IMFs. |
| `n_sifts` | `list[int]` | Sifting iterations used for each IMF. |

### `find_extrema`

```python
find_extrema(x) -> (maxima_idx, minima_idx)
```

Indices of the interior strict local maxima and minima of `x` (integer arrays). A plateau counts
once, at its last sample; the first and last samples are never extrema. Fewer than 3 samples
gives two empty arrays. **Raises** `ValueError` for `x` that is not 1-D or contains NaN/inf.

## Ensemble methods

Both methods average many noise-perturbed decompositions to reduce mode mixing; the theory is in
[ensemble_emd.md](ensemble_emd.md).

### `eemd`

```python
eemd(x, t=None, n_ensemble=100, noise_std=0.2, *, complementary=False,
     max_imfs=None, seed=None, sd_threshold=0.05, max_sifts=100,
     emd_options=None, n_jobs=1) -> EnsembleResult
```

Ensemble EMD; with `complementary=True`, CEEMD (every noise draw is used as `+w` and `-w`).

| Parameter | Meaning |
|---|---|
| `n_ensemble` | Number of noise draws (at least 1). With `complementary=True`, `2 * n_ensemble` decompositions are averaged. |
| `noise_std` | Standard deviation of the added white noise as a fraction of `std(x)` (non-negative). `0` reproduces plain EMD. |
| `complementary` | Use paired `+w`/`-w` noise (CEEMD). |
| `max_imfs` | Most IMFs kept; default `floor(log2 N) - 1`. Trials with fewer IMFs are padded with zeros; IMFs that no trial produced are left out. |
| `seed` | Anything accepted by `numpy.random.default_rng`. |
| `sd_threshold`, `max_sifts` | As in `emd`, applied to every inner decomposition. |
| `emd_options` | An `EMDOptions` or a dict of its fields, applied to every inner decomposition. |
| `n_jobs` | Workers: `1` (default) runs in the calling thread, a larger integer uses that many worker threads on the compiled core or worker processes on the NumPy reference, `-1` uses every core. |

**Returns** an [`EnsembleResult`](#ensembleresult) with `imfs_std` filled in. `imfs.sum(0) +
residue` equals `x` up to the averaged noise (EEMD) or up to rounding (CEEMD).
**Raises** `ValueError` if `x` has fewer than 8 samples, `n_ensemble`, `max_imfs` or `max_sifts` is not an integer of at least 1, `noise_std` is negative or not finite
(or so large that the noisy signal overflows), `sd_threshold` is negative or not finite, `n_jobs` is not a positive integer or `-1`, `t` is rejected as in `emd`, or `emd_options` contains an unknown
key or an invalid value.

**Parallel runs.** On a given backend the result for a given `seed` is bit-for-bit the same for every `n_jobs`: the noise
is drawn in the calling process in the same order, and the trials are combined in the same order.
With the NumPy reference a script that uses `n_jobs > 1` must protect its entry point with `if __name__ == "__main__":` whenever the start method is "spawn" or "forkserver": the default on Windows and macOS, and on Linux from Python 3.14 (it was "fork" before). Starting
the pool costs about a second, so it pays only for runs that take several seconds; see the
measurements in [user_guide.md](user_guide.md#reproducibility-and-cost).

### `ceemdan`

```python
ceemdan(x, t=None, n_ensemble=100, noise_std=0.2, *, max_imfs=None, seed=None,
        sd_threshold=0.05, max_sifts=100, emd_options=None, n_jobs=1) -> EnsembleResult
```

Improved complete ensemble EMD with adaptive noise (Colominas et al. 2014). The arguments and the
errors, including `n_jobs`, are those of `eemd`, minus `complementary`. The modes sum to `x` exactly by construction
and their number does not depend on the noise draw. `imfs_std` is `None`.

**Memory.** `ceemdan` keeps the noise modes of every draw in memory: about `n_ensemble * floor(log2(n)) * n * 8` bytes with the default `max_imfs` (that many modes, plus one extra noise mode per draw), which is about 0.22 GB for 20,000 samples but about 15 GB for 1,000,000 samples and the default 100 draws. Lower `n_ensemble` or `max_imfs` for long records.

### `EnsembleResult`

| Field | Type | Meaning |
|---|---|---|
| `imfs` | `ndarray (n_imfs, n_samples)` | Ensemble-averaged IMFs, fastest first. |
| `residue` | `ndarray (n_samples,)` | Averaged residue. |
| `imfs_std` | `ndarray (n_imfs, n_samples)` or `None` | Spread of each IMF over the trials (`eemd`); `None` for `ceemdan`. |
| `n_trials` | `int` | Decompositions that were averaged. |

## Hilbert transform and instantaneous frequency

The samples must be uniformly spaced. The FFT treats the record as periodic, so the first and
last few cycles are affected by an end effect; discard them before drawing conclusions
([hilbert_transform.md](hilbert_transform.md)).

### `analytic_signal`

```python
analytic_signal(x) -> ndarray (complex)
```

`z = x + i H[x]`, computed by keeping and doubling the positive-frequency part of the FFT.
**Raises** `ValueError` for a signal that is not 1-D, has fewer than 2 samples, or is not finite.

### `hilbert`

```python
hilbert(x) -> ndarray
```

The Hilbert transform `H[x]`, the imaginary part of `analytic_signal(x)` (`H[cos] = sin`).
Same errors as `analytic_signal`.

### `instantaneous_frequency`

```python
instantaneous_frequency(x, fs=1.0) -> InstantaneousFrequency
```

Instantaneous frequency, amplitude and phase of `x`. Meaningful for an IMF, not for a raw
multi-component signal ([instantaneous_frequency.md](instantaneous_frequency.md)). The phase is
unwrapped and differentiated with central differences.
**Raises** `ValueError` if `fs` is not positive and finite, or for the input errors of `analytic_signal`.

### `InstantaneousFrequency`

| Field | Meaning |
|---|---|
| `frequency` | Same unit as `fs` (cycles per unit time). |
| `amplitude` | `abs(z)`. |
| `phase` | Unwrapped phase in radians. |

## Hilbert spectrum

### `hilbert_spectrum`

```python
hilbert_spectrum(imfs, fs=1.0, *, n_freq=128, fmin=0.0, fmax=None,
                 n_time=None, power=2.0, trim=0, t0=0.0) -> HilbertSpectrum
```

Time-frequency distribution built by binning every `(f_k(t), a_k(t) ** power)` sample of the
IMFs onto a grid, returned as a density in both frequency and time.

| Parameter | Meaning |
|---|---|
| `imfs` | Array `(K, N)`, or `(N,)` for one IMF. Uniformly sampled; not a raw multi-component signal. |
| `fs` | Sampling rate (must be positive). |
| `n_freq` | Number of linear frequency bins over `[fmin, fmax)` (at least 1). |
| `fmin`, `fmax` | Frequency range; `fmax` defaults to the Nyquist frequency `fs / 2` and must exceed `fmin`. |
| `n_time` | Number of time bins; `None` keeps one per sample. Between 1 and `N`. With one bin per sample the grid has `n_freq * N` cells, and only the cells that receive weight are touched when filling it; the result is the same as filling it densely. |
| `power` | Exponent of the amplitude weight (`2` energy, `1` amplitude); positive. |
| `trim` | Samples excluded at each end of every IMF (end effect); `0 <= trim` and `2 * trim < N`. |
| `t0` | Time of the first sample. |

Samples whose frequency is NaN, negative or outside `[fmin, fmax)` cannot be placed and are
excluded; the excluded fraction of the weight is returned as `dropped`.
**Raises** `ValueError` for any argument outside the ranges above (counts such as `n_freq`, `n_time`
and `trim` must be integers; `fs`, `fmin`, `fmax`, `power` and `t0` finite, `power` positive), for
`imfs` that is not 1-D or 2-D, and for non-finite IMFs.

### `marginal_spectrum`

```python
marginal_spectrum(hs: HilbertSpectrum) -> ndarray (n_freq,)
```

The time integral of the Hilbert spectrum: how much weight the signal spent at each
instantaneous frequency. For `power=2` its integral over frequency is the total energy of the
IMFs that fell inside the grid ([hilbert_spectrum.md](hilbert_spectrum.md)). **Raises**
`TypeError` for anything but a `HilbertSpectrum`.

### `HilbertSpectrum`

| Field | Type | Meaning |
|---|---|---|
| `spectrum` | `ndarray (n_freq, n_time)` | Density per unit frequency and time. |
| `freq` | `ndarray (n_freq,)` | Bin centres. |
| `time` | `ndarray (n_time,)` | Mean time of the samples in each bin. |
| `df` | `float` | Frequency-bin width. |
| `dt` | `ndarray (n_time,)` | Time-bin widths (the last bin may be shorter). |
| `dropped` | `float` | Fraction of the total weight that could not be placed. |

## Following an IMF over repeats

A noise-assisted decomposition is one draw of a random process. Repeating it with different noise
and following the same IMF in every repeat gives the mean frequency and its spread; the theory and
the measurements are in [realtime_hht.md](realtime_hht.md).

### `postprocess`

```python
postprocess(imfs, t=None) -> ndarray
```

Post-processing EMD of ensemble averages, which need not be IMFs. Going from the fastest component
to the slowest, the first IMF (by `emd` with its defaults) of the component plus what the previous
ones left over is kept, and the rest is carried on; what is left after the last component is one
more row. `imfs` is `(K, n)` and the result `(K + 1, n)`, whose rows add up to the sum of the input;
a `(repeats, K, n)` batch gives `(repeats, K + 1, n)`, each entry on its own. `t` is as in `emd`.
Section 8 of [ensemble_emd.md](ensemble_emd.md) explains what it changes and what it does not.

**Raises** `ValueError` for `imfs` that is not 2-D or 3-D, has no component, or is not finite, and
for `t` rejected as in `emd`.

### `phase_rate`

```python
phase_rate(phase, dt, lag) -> ndarray
```

Frequency (in the unit of `1 / dt`) from an unwrapped phase in radians, by a difference over `lag`
samples over the last axis: centred inside, one-sided over `lag // 2` samples at the ends. At the
newest sample the estimate is the average frequency of the last `lag // 2` samples, so it lags the
true one. **Raises** `ValueError` if `phase` has fewer than 2 samples along its last axis or is not
finite, `lag` is not an integer of at least 2, or `dt` is not positive and finite. The difference
never reaches past the ends, so a `lag` as long as the record or longer gives its average frequency
at every sample.

### `repeat_ceemd`

```python
repeat_ceemd(x, t=None, *, band, reference, repeats=1000, n_ensemble=10, noise_std=0.2,
             rule="continuity", lag=48, post=True, seed=None, n_jobs=1, chunk=64) -> RepeatResult
```

The CEEMD of the window `x` (`eemd` with `complementary=True`), `repeats` times with different
noise, each followed by `postprocess` when `post`; then, in every repeat, the IMF to follow among
the components whose median instantaneous frequency lies in `band`: the one nearest to `reference`
(`rule="continuity"`) or the most energetic (`rule="energy"`). Its frequency comes from
`phase_rate` over `lag` samples and its amplitude from the analytic signal.

| Argument | Meaning |
|---|---|
| `x`, `t` | The window: at least 8 samples, evenly spaced. |
| `band`, `reference` | `(low, high)` and the frequency the "continuity" rule stays close to, in the unit of `1 / t`. |
| `repeats`, `n_ensemble`, `noise_std` | Repeats; noise draws per CEEMD, each used as `+w` and `-w`; noise as a fraction of `std(x)`. |
| `seed` | `None`, an int or a `SeedSequence`: repeat `r` draws from the `r`-th child of `numpy.random.SeedSequence(seed)` (or of the given one), exactly as `eemd(..., seed=child)` does. A `Generator` spawns the children itself, so equal generators give equal runs. |
| `n_jobs`, `chunk` | Workers (as in `eemd`) and repeats per batch on the kernels; neither changes the result. |

**Raises** `ValueError` for a window rejected as in `eemd` or not evenly spaced, counts that are not
integers of at least 1 (`lag` at least 2), `noise_std` negative or not
finite, an unknown `rule`, a `band` that is not two finite frequencies with `low <= high`, a
`reference` that is not a finite number, a `post` that is not `True` or `False`, and a `seed` of
another kind.

### `RepeatResult`

| Field | Type | Meaning |
|---|---|---|
| `found` | `ndarray (repeats,)` bool | Some component had its median frequency in the band. |
| `component` | `ndarray (repeats,)` int | Row of the chosen IMF. |
| `freq`, `amp` | `ndarray (repeats, n)` | Its frequency and amplitude. |
| `medians` | `ndarray (repeats,)` | Median of `freq` over the window. |

Where `found` is false, the other entries of that repeat are zero.

### `FOLLOW_RULES`

The values `rule` of `repeat_ceemd` accepts: `("continuity", "energy")`.

## Interpolation

### `natural_cubic_spline`

```python
natural_cubic_spline(xk, yk, xq) -> ndarray
```

Evaluate the natural cubic spline (zero second derivative at both end knots) through the knots
`(xk, yk)` at the query positions `xq`, using the Thomas algorithm for the tridiagonal system.
Outside `[xk[0], xk[-1]]` the end segments are extended.
**Raises** `ValueError` if there are fewer than 2 knots, `len(xk) != len(yk)`, `xk` or `yk` is not
1-D, `xk` is not strictly increasing, or any of `xk`, `yk`, `xq` contains NaN or inf.

**Optional acceleration.** The tridiagonal solve (a Python loop) and the evaluation of the spline at
every query point are the two largest costs of `emd`. With numba installed (`pip install ".[fast]"`)
and the environment variable `HHT_NUMBA=1`, both are compiled, the same code without `fastmath`, so floating-point operations keep their order. The code uses only additions, multiplications and divisions (the cubes are `a*a*a`, not `pow`, whose last bit depends on the platform's math library), so the two paths give the same numbers to the last bit; `tests/test_spline_accel.py` demands it, and [bench_parallel.py](bench_parallel.py) `numba` prints the `array_equal` comparison. It is off by
default because importing numba and compiling take about a second, which is more than a short
decomposition costs; with `HHT_NUMBA=1` and no numba installed, the first call raises `ImportError`
instead of silently running the slow path. Worker processes of `n_jobs > 1` inherit the variable. The compiled evaluation takes queries that are
in increasing order (what EMD passes); any other `xq` (unsorted or not 1-D) is evaluated
by NumPy as without `HHT_NUMBA`.

## Package metadata

`hht.__version__` is the installed distribution's version, or `"0+unknown"` when the package is
imported from a source tree that is not installed.

### `backend`

```python
backend() -> str
```

`"core"` when the compiled core serves calls, `"reference"` when the NumPy code does. The environment variable `HHT_CORE` decides: `auto` (default) uses the core when it is built, `0` never does, `1` requires it and
raises `RuntimeError` (naming why: not built, cannot be loaded, or built for another version) instead of falling back.
The choice is made at every call; whether the library loads is checked once per process, at the first call, so a
process that started before the build keeps answering `"reference"`.

**Building the core.** `pip install` does not compile it. Build it once per installation:

```powershell
python -m hht._build_core
```

It needs a C compiler (MSVC through the Visual Studio Build Tools on Windows, else `$CC`, `gcc`, `clang` or
`cc`), writes `_lib/hhtcore.dll` (`.so`, `.dylib`) into the installed package, prints that path, and exits with a
nonzero status and the reason when it fails. Rebuild after any change to `src/hht/_c`, including an upgrade of
`hht`: the build records the digest of the sources next to the library, and the loader refuses a library built from
other sources than the ones it finds. Compilers to install, how to check the result, and the error messages with their fixes are in
[user_guide.md](user_guide.md#install-and-build-the-compiled-core).

**Environment variables.** All are optional:

| variable | read by | effect |
|---|---|---|
| `HHT_CORE` | every public call | `auto` (default), `0` or `1`, as above; any other value raises `ValueError` |
| `HHT_LIBRARY` | the loader and the build, at import | path of the library to load, and to write when building, instead of `_lib/hhtcore.*` (for sanitizer builds, or an installation whose `site-packages` is not writable); a wrong path makes the core unavailable |
| `HHT_NUMBA` | the NumPy reference | `1` compiles its spline with numba ([natural_cubic_spline](#natural_cubic_spline)); no effect on the core |
| `HHT_WERROR` | `python -m hht._build_core` | `1` turns compiler warnings into errors |
| `CC` | `python -m hht._build_core` | the compiler to try first after MSVC |

## Errors

The library raises only standard exceptions:

| Exception | When |
|---|---|
| `ValueError` | A signal, time axis or option is outside what the function accepts (the cases are listed per function above). |
| `TypeError` | `EMDOptions.coerce` (and so `emd_options`) is given something that is neither `None`, a mapping nor an `EMDOptions`. |
