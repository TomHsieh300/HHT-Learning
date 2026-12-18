# Architecture

How the `hht` package is organised: which module owns what, who depends on whom, how data flows
from a signal to a Hilbert spectrum, and how the code is tested and shipped. The signatures and
the contracts of every public function are in [api.md](api.md); the mathematics is in the
[tutorials](../README.md#tutorials). The diagrams are [Mermaid](https://mermaid.js.org/) and
render on GitHub.

* [Design goals](#design-goals)
* [Packages and modules](#packages-and-modules)
* [Module dependencies](#module-dependencies)
* [Data types](#data-types)
* [Data flow](#data-flow)
* [EMD in detail](#emd-in-detail)
* [Ensemble methods in detail](#ensemble-methods-in-detail)
* [Design decisions](#design-decisions)
* [Tests and quality gates](#tests-and-quality-gates)
* [Build and release](#build-and-release)

## Design goals

* **Readable from scratch.** NumPy is the only runtime dependency; the spline, the sifting and the
  Hilbert transform are written out so every step can be inspected and quoted in a tutorial.
* **Stable numbers.** The tutorials quote results of the code, so refactoring must not change any
  output; a golden test pins them.
* **Small public surface.** Seventeen public names (plus `__version__`) in `hht.__all__`; everything else is private.
* **Fail early, trust inside.** Inputs are validated once at the public boundary; internal
  functions assume valid data.

## Packages and modules

```text
src/hht/
├── __init__.py       public API: re-exports, __version__
├── options.py        EMDOptions: the sifting options, validated once
├── decomposition.py  emd, find_extrema, EMDResult; sifting and stopping rules
├── methods.py        decompose: one entry point for the four methods
├── ensemble.py       eemd, ceemdan, EnsembleResult
├── analytic.py       analytic_signal, hilbert, instantaneous_frequency
├── spectrum.py       hilbert_spectrum, marginal_spectrum, HilbertSpectrum
├── spline.py         natural_cubic_spline
├── _kernels.py       the Kernels interface and the choice of implementation (private)
├── _reference.py     the kernels as NumPy code (private)
├── _core.py          the kernels in C, through ctypes (private)
├── _library.py       where the compiled library lives (private)
├── _build_core.py    python -m hht._build_core: compile src/hht/_c
├── _c/               the C sources of the core
├── _input.py         as_signal, as_times: the input boundary (private)
└── py.typed          marks the package as typed
```

| Module | Responsibility | Public names |
|---|---|---|
| `options` | The six sifting options, their defaults and their validation, in one frozen value. | `EMDOptions` |
| `decomposition` | Extrema, envelopes, sifting, the two stopping rules, the EMD loop. | `emd`, `find_extrema`, `EMDResult` |
| `methods` | Thin dispatcher from a `method` name to `emd`, `eemd` or `ceemdan`. | `decompose` |
| `ensemble` | Noise-assisted averaging of many decompositions. | `eemd`, `ceemdan`, `EnsembleResult` |
| `analytic` | Fourier-domain analytic signal and the instantaneous quantities. | `analytic_signal`, `hilbert`, `instantaneous_frequency`, `InstantaneousFrequency` |
| `spectrum` | Binning instantaneous frequency and amplitude into a time-frequency density; a grid with many cells per sample is filled sparsely. | `hilbert_spectrum`, `marginal_spectrum`, `HilbertSpectrum` |
| `spline` | Natural cubic spline via the Thomas algorithm (the reference); the solve and the evaluation can be compiled with numba. | `natural_cubic_spline` |
| `_input` | The one place where outside signals and time axes are checked. | none (private) |
| `_kernels` | The narrow interface (`Kernels`: extrema, spline, `sift_rows`, `emd_rows`) between the public modules and the numerical code, and the choice of implementation at each call (`HHT_CORE`). | `backend` |
| `_reference` | The kernels as NumPy code: adapters over `decomposition` and `spline`, with a process pool for `n_jobs`. | none (private) |
| `_core`, `_c/` | The kernels in C, and the only module that imports `ctypes`; threads for `n_jobs`. See [compiled_core.md](compiled_core.md). | none (private) |

No public name equals a submodule name, so `import hht.decomposition` always returns the module and
`hht.emd` always returns the function.

## Module dependencies

Arrows point from a module to what it imports. The public modules depend on `_kernels`, the interface, and not on `ctypes` or on the C code. `_kernels` imports the two implementations only when a call is made, which is what keeps the one arrow that points back up (`_reference` uses the NumPy functions of `decomposition` and `spline`) from being an import cycle; `options`, `_input` and `_kernels` themselves import nothing above them.

```mermaid
flowchart TB
    subgraph API["public API (hht)"]
        init["__init__"]
    end
    subgraph high["high level"]
        methods["methods"]
        ensemble["ensemble"]
        spectrum["spectrum"]
    end
    subgraph mid["core algorithms"]
        decomposition["decomposition"]
        analytic["analytic"]
    end
    subgraph leaf["leaves"]
        options["options"]
        spline["spline"]
        input["_input"]
    end
    init --> methods & ensemble & spectrum & decomposition & analytic & options & spline
    methods --> decomposition
    methods --> ensemble
    ensemble --> decomposition
    ensemble --> options
    ensemble --> input
    spectrum --> analytic
    decomposition --> options
    decomposition --> spline
    decomposition --> input
    analytic --> input
    kernels["_kernels"]
    reference["_reference"]
    core["_core (ctypes)"]
    clib[("src/hht/_c")]
    decomposition --> kernels
    spline --> kernels
    ensemble --> kernels
    kernels -. "imported at call" .-> reference
    kernels -. "imported at call" .-> core
    reference --> decomposition
    reference --> spline
    core --> clib
    numpy[("NumPy")]
    leaf -.-> numpy
    mid -.-> numpy
    high -.-> numpy
```

## Data types

The results are `NamedTuple`s (immutable, unpackable); the options are a frozen dataclass.

```mermaid
classDiagram
    class EMDOptions {
        <<dataclass>>
        +stopping: str
        +theta1: float
        +theta2: float
        +alpha: float
        +boundary: str
        +interpolation: str
        +coerce(value) EMDOptions
    }
    class EMDResult {
        <<NamedTuple>>
        +imfs: ndarray
        +residue: ndarray
        +n_sifts: list
    }
    class EnsembleResult {
        <<NamedTuple>>
        +imfs: ndarray
        +residue: ndarray
        +imfs_std: ndarray or None
        +n_trials: int
    }
    class InstantaneousFrequency {
        <<NamedTuple>>
        +frequency: ndarray
        +amplitude: ndarray
        +phase: ndarray
    }
    class HilbertSpectrum {
        <<NamedTuple>>
        +spectrum: ndarray
        +freq: ndarray
        +time: ndarray
        +df: float
        +dt: ndarray
        +dropped: float
    }
    class decompose {
        <<function>>
    }
    class emd {
        <<function>>
    }
    class eemd {
        <<function>>
    }
    class ceemdan {
        <<function>>
    }
    class instantaneous_frequency {
        <<function>>
    }
    class hilbert_spectrum {
        <<function>>
    }
    class marginal_spectrum {
        <<function>>
    }
    decompose ..> emd : method emd
    decompose ..> eemd : method eemd and ceemd
    decompose ..> ceemdan : method ceemdan
    emd ..> EMDOptions : builds from its keywords
    emd ..> EMDResult : returns
    eemd ..> EMDOptions : coerces emd_options
    ceemdan ..> EMDOptions : coerces emd_options
    eemd ..> EnsembleResult : returns
    ceemdan ..> EnsembleResult : returns
    instantaneous_frequency ..> InstantaneousFrequency : returns
    hilbert_spectrum ..> InstantaneousFrequency : uses per IMF
    hilbert_spectrum ..> HilbertSpectrum : returns
    marginal_spectrum ..> HilbertSpectrum : reads
```

## Data flow

From a measured signal to a time-frequency picture. Each box is one public call; the labels on the
arrows are the data that move between them.

```mermaid
flowchart LR
    x["signal x (and times t)"] -->|decompose, or emd / eemd / ceemdan directly| imfs["IMFs + residue"]
    imfs -->|instantaneous_frequency per IMF| inst["frequency, amplitude, phase"]
    inst -->|hilbert_spectrum bins them| hs["Hilbert spectrum H(f, t)"]
    hs -->|marginal_spectrum| marg["marginal spectrum h(f)"]
    x -.->|hilbert, analytic_signal| z["analytic signal"]
    z -.->|phase gradient: only valid for an IMF| inst
```

`hilbert_spectrum` takes the IMFs directly and calls `instantaneous_frequency` itself; the middle
box is shown separately because the same quantities are available on their own.

## EMD in detail

The control flow of `emd` and of one sift. The stopping rules and the two loop guards are pure
functions of arrays, so each can be tested on hand-built data.

```mermaid
flowchart TD
    start(["emd(x, t, ...)"]) --> check["as_signal, as_times, EMDOptions(...)"]
    check --> loop{"_is_exhausted(residue)?<br/>fewer than 3 extrema, or only rounding noise"}
    loop -- yes --> done(["return EMDResult"])
    loop -- no --> sift["_sift(residue)"]
    sift --> prog{"_made_no_progress(imf)?"}
    prog -- yes --> done
    prog -- no --> take["append imf; residue = residue - imf"]
    take --> cap{"max_imfs reached?"}
    cap -- yes --> done
    cap -- no --> loop

    subgraph one["one call of _sift"]
        direction TB
        s0["h = residue"] --> s1{"fewer than 3 extrema in h?"}
        s1 -- yes --> sout(["return h"])
        s1 -- no --> s2["upper and lower envelope<br/>mirror-extended extrema + spline"]
        s2 --> s3["mean = (upper + lower) / 2"]
        s3 --> s4{"stopping rule"}
        s4 -- "sd" --> s5["_sd_converged"]
        s4 -- "rilling" --> s6["_rilling_converged"]
        s5 --> s7["h = h - mean"]
        s6 --> s7
        s7 --> s8{"converged, or max_sifts reached?"}
        s8 -- yes --> sout
        s8 -- no --> s1
    end
    sift -.-> s0
```

### Sequence of one decomposition

```mermaid
sequenceDiagram
    participant U as caller
    participant E as emd
    participant I as _input
    participant O as EMDOptions
    participant S as _sift
    participant P as natural_cubic_spline
    U->>E: emd(x, t, ...)
    E->>I: as_signal(x), as_times(t, x)
    E->>O: EMDOptions(stopping, ..., interpolation)
    O-->>E: validated options (or ValueError)
    loop until exhausted
        E->>S: _sift(t, residue, sd_threshold, max_sifts, opts)
        loop until the stopping rule holds
            S->>P: upper and lower envelope
            P-->>S: envelope values
        end
        S-->>E: imf, number of sifts
    end
    E-->>U: EMDResult(imfs, residue, n_sifts)
```

## Ensemble methods in detail

`eemd` and `ceemdan` reuse the decomposition code and share their argument handling (`_setup`).
They differ in where the averaging happens. With `n_jobs > 1` the box "workers" is a pool of processes; with `n_jobs=1` it is the calling process itself and there is no pool.

```mermaid
sequenceDiagram
    participant U as caller
    participant G as eemd
    participant W as workers
    participant E as emd
    U->>G: eemd(x, n_ensemble, noise_std, seed, emd_options, n_jobs)
    G->>G: _setup: validate, EMDOptions.coerce, mode count
    loop n_jobs draws at a time
        G->>G: draw the noise here, in order
        G->>W: x + noise per draw, and x - noise if complementary
        W->>E: emd(x + noise, max_imfs, same options)
        E-->>W: imfs, residue
        W-->>G: results in submission order
    end
    G-->>U: EnsembleResult(mean imfs, mean residue, imfs_std, n_trials)
```

```mermaid
sequenceDiagram
    participant U as caller
    participant C as ceemdan
    participant W as workers
    participant E as emd
    participant S as _sift
    U->>C: ceemdan(x, n_ensemble, noise_std, seed, emd_options, n_jobs)
    C->>C: _setup: validate, EMDOptions.coerce, mode count
    C->>C: draw all the white noises here, in order
    C->>W: one white noise per draw, once
    W->>E: emd(white noise, max_imfs + 1)
    E-->>W: noise modes
    W-->>C: noise modes in submission order
    loop each mode, until exhausted
        C->>W: residue and the mode's noise, per draw (_ceemdan_stage)
        W->>S: _sift(residue + scaled noise mode)
        S-->>W: sifted signal, local mean = input minus sifted
        W-->>C: local means in submission order
        C->>C: new residue = average of local means, mode = residue minus new residue
    end
    C-->>U: EnsembleResult(modes, residue, None, n_trials)
```

## Design decisions

| Decision | Why |
|---|---|
| `EMDOptions` is a frozen dataclass that validates in `__post_init__`. | An invalid option set cannot exist; defaults and messages live in one place instead of four. `emd` keeps its keyword arguments, so the public signature did not change. |
| `sd_threshold` and `max_sifts` are not part of `EMDOptions`. | The ensemble methods manage them separately from the per-IMF options, and an `emd_options` mapping with those keys is rejected as unknown. |
| Inputs are checked in `_input` and nowhere else. | One decision in one place; internal functions stay free of defensive code. |
| Stopping rules and loop guards are pure functions. | They can be tested on hand-built arrays, and `emd` and `ceemdan` share the same guards. |
| Modules are named after what they hold (`decomposition`, `analytic`), not after a function. | A module named `emd` is shadowed by the function `emd` that the package exports. |
| Mirror extension is the default boundary treatment. | The raw-extrema alternative gave smaller end errors on clean signals but very large ones on noisy data (see [emd_algorithms.md](emd_algorithms.md)). |
| No SciPy. | The spline and the Hilbert transform are part of what the tutorials teach. |
| `n_jobs` parallelises over rows of a batch of trials (threads on the core, processes on the reference), with the noise drawn in the calling process and the results combined in trial order. | The output is bit-for-bit the same for every `n_jobs` on a given backend, so it never needs a separate golden file. |
| The kernels work on batches of rows (`emd_rows`, `sift_rows`), and the ensemble methods are composed from them in Python. | One call into C amortises the cost of crossing the boundary over a whole batch, the summation order stays in NumPy, and a new decomposition needs no new C. |
| The C core never allocates; NumPy owns every buffer. | There is nothing to leak and no allocation failure to handle in C; the proof is a sanitizer driver and a memory test, not a convention. |
| The numba path is opt-in (`HHT_NUMBA=1`) and compiles the same `_thomas` and `_eval_sorted` functions without `fastmath`; the evaluation computes `a**3` as `math.pow`, because `a*a*a` rounds differently from NumPy. | The reference stays readable Python, operation order is kept and `test_spline_accel.py` demands agreement to rounding between the two paths (`array_equal` with `HHT_ACCEL_EXACT=1`, which holds on the development machine and not on the GitHub runner), and the second of import and compile time is not charged to short runs. |

Known limits: the spline solver is a Python loop (a profile shows it is 40 to 50% of the time on noisy
signals and under 10% on clean ones; `HHT_NUMBA=1` removes most of it), and nothing here estimates uncertainty on an instantaneous
frequency (see the README). `ceemdan` keeps the noise modes of every draw in memory, about 15 GB for a million samples and 100 draws, and `n_jobs > 1` needs the `__main__` guard wherever the start method is spawn or forkserver (Windows, macOS, and Linux from Python 3.14).

## Tests and quality gates

```mermaid
flowchart BT
    unit["unit tests: stopping rules, options, input boundary, spline"] --> prop["property tests: IMFs sum to x, time shift, zero-noise ensemble equals EMD"]
    prop --> golden["golden test: 62 pinned arrays from the public API"]
    golden --> demos["slow smoke test: all 24 tutorial scripts run"]
```

| Layer | Files | What it protects |
|---|---|---|
| Unit | `test_stopping_rules.py`, `test_options.py`, `test_input.py`, `test_package.py`, `test_emd.py`, `test_hilbert.py`, `test_spectrum.py` | Boundaries of each rule, validation and error messages, the shape of the package. |
| Property | `test_emd.py`, `test_ensemble.py`, `test_stopping_rules.py` | Reconstruction, mode separation, invariances. |
| Golden | `test_golden.py`, `golden_cases.py`, `golden/golden.npz` | The numbers the tutorials quote. A tight tolerance by default, bit-for-bit with `HHT_GOLDEN_EXACT=1`. |
| Smoke (slow) | `test_demos.py` | Every `docs/demo_*.py` and `docs/solutions/*.py` still runs. |

The golden file is regenerated only on purpose, with `python tests/golden_cases.py --write`.

## Build and release

```mermaid
flowchart LR
    src["src/hht + pyproject.toml"] -->|python -m build| wheel["hht-x.y.z-py3-none-any.whl"]
    wheel -->|pip install, fresh environment| inst["installed hht"]
    inst --> test["pytest against the installed package"]
    inst --> smoke["import hht; hht.__version__"]
```

The version is declared once, in `pyproject.toml`; `hht.__version__` reads it from the installed
distribution's metadata. The wheel contains the nine modules and `py.typed`.
