# HHT-Learning

A **from-scratch, NumPy-only** implementation of the Hilbert–Huang Transform
(empirical mode decomposition + Hilbert spectral analysis), written as a learning
project, together with detailed tutorials that explain *why* each step works.

*繁體中文版：[README.zh-TW.md](README.zh-TW.md)*

The motivation is practical: analysing the frequency evolution of long,
non-stationary, noisy time series (originally X-ray light curves with a drifting
mHz quasi-periodic oscillation), without treating a black-box implementation as
ground truth.

## Status

| Component | State |
|---|---|
| Natural cubic spline (Thomas algorithm) | done, tested |
| EMD (sifting, mirror-extended envelopes, SD stopping) | done, tested |
| Analytic signal, Hilbert transform | done, tested |
| Instantaneous frequency (phase gradient) | done, tested |
| Hilbert spectrum, marginal spectrum | done, tested |
| EEMD, CEEMD, CEEMDAN | done, tested |
| Compiled core | optional C core for the extrema, the spline envelopes, the sifting and the ensemble loops (`python -m hht._build_core`, see [docs/compiled_core.md](docs/compiled_core.md)); the NumPy code stays the reference and the fallback; opt-in numba path for the spline of the reference (`HHT_NUMBA=1`) |
| Comparison against MATLAB `emd` | not done: the defaults differ, so the IMFs do not match value for value |
| Real-time (sliding window) | prototype and tutorial in `docs/` (`_realtime.py`), with the CEEMD repeated 1000 times; not in the package |

## Install and test

Python 3.10 or newer. The only runtime dependency is NumPy (1.25 or newer).

To use it as a library, install it (`pip install .` from a checkout, or build a
wheel with `python -m build`); `import hht` then works from any directory and
`hht.__version__` reports the installed version. For development:

```powershell
pip install -e ".[dev]"
python -m pytest
```

Optional speed-up, the compiled core: `python -m hht._build_core` compiles `src/hht/_c` with any C compiler (gcc, clang, or MSVC through the Visual Studio build tools) and the public functions then run their kernels on it, 6 to 20 times faster for `emd`, `eemd` and `ceemdan` ([docs/compiled_core.md](docs/compiled_core.md#speed) has the table). Without a compiler `pip install` works as before and everything runs on the NumPy code; `hht.backend()` says which one is in use and `HHT_CORE=0` or `1` forces it. Which compiler to install, when to rebuild and what the error messages mean: [docs/user_guide.md](docs/user_guide.md#install-and-build-the-compiled-core).

Optional speed-up of the reference: `pip install ".[fast]"` (from a checkout, as above; the name `hht` on PyPI is a different project) installs numba, and setting `HHT_NUMBA=1` compiles the spline's tridiagonal solve and its evaluation: 2.2 to 3.8 times faster end to end on the runs in [docs/bench_parallel.py](docs/bench_parallel.py), and that script compares the IMFs with `array_equal` (see [docs/api.md](docs/api.md#natural_cubic_spline)).

The tutorial demo scripts (`docs/demo_*.py`) have a slower smoke test that checks
they still run end to end (about 65 minutes, 33 of them for the real-time tutorial and 11 for the real data, with few repeats; figures are not rewritten):

```powershell
python -m pytest -m slow
```

(`pytest` is configured with `pythonpath = src`, so the tests also run from a
plain checkout without installing.)

## Quick start

```python
import numpy as np
from hht import emd, instantaneous_frequency

fs = 100.0
t = np.arange(0, 10, 1 / fs)
x = np.cos(2 * np.pi * 10 * t) + 2 * np.cos(2 * np.pi * 1 * t)   # two tones

res = emd(x, t=t)                       # res.imfs (K, N), res.residue (N,)
f1 = instantaneous_frequency(res.imfs[0], fs=fs)
print(np.median(f1.frequency[100:-100]))  # ~10.0 Hz (trim the ends)
```

Applying `instantaneous_frequency` to the raw `x` instead gives a frequency
that swings between about −6 and +4 Hz. That is the reason HHT decomposes first;
see the tutorials below.

### API

Step-by-step walk through the pipeline: [docs/user_guide.md](docs/user_guide.md). Full reference (parameters, return types, errors): [docs/api.md](docs/api.md). How the package is
built (modules, dependencies, UML and flow diagrams): [docs/architecture.md](docs/architecture.md).

| Function | Purpose |
|---|---|
| `emd(x, t=None, max_imfs=None, sd_threshold=0.05, max_sifts=100, stopping="sd", boundary="mirror", interpolation="cubic")` (plus `theta1`, `theta2`, `alpha` for `stopping="rilling"`) | decompose into IMFs plus a residue (`EMDResult`) |
| `decompose(x, t=None, *, method="emd", **options)` | one entry point: `method` is `"emd"`, `"eemd"`, `"ceemd"` or `"ceemdan"`; returns that method's result |
| `find_extrema(x)` | indices of interior maxima and minima |
| `natural_cubic_spline(xk, yk, xq)` | natural cubic spline interpolation |
| `analytic_signal(x)` | complex analytic signal $`x + i\mathcal H[x]`$ |
| `hilbert(x)` | Hilbert transform (imaginary part of the analytic signal) |
| `instantaneous_frequency(x, fs=1.0)` | frequency, amplitude and phase (`InstantaneousFrequency`) |
| `hilbert_spectrum(imfs, fs, n_freq=128, ...)` | energy (or amplitude) density on a time–frequency grid (`HilbertSpectrum`) |
| `marginal_spectrum(hs)` | time-integral of the Hilbert spectrum |
| `eemd(x, t, n_ensemble=100, noise_std=0.2, complementary=False, seed=None, emd_options=None, n_jobs=1)` | ensemble EMD; `complementary=True` gives CEEMD (`EnsembleResult`); `emd_options` (a dict or an `EMDOptions`) sets `stopping`, `boundary`, ... for the inner EMD |
| `EMDOptions(stopping="sd", theta1=0.05, theta2=0.5, alpha=0.05, boundary="mirror", interpolation="cubic")` | frozen, self-validating bundle of the sifting options; the single place their defaults live. `EMDOptions.coerce(x)` accepts `None`, a dict or an instance |
| `ceemdan(x, t, n_ensemble=100, noise_std=0.2, seed=None, emd_options=None, n_jobs=1)` | improved complete ensemble EMD with adaptive noise |

## Tutorials

Each tutorial is in English with a Traditional Chinese translation. Every number
and figure in the main text is regenerated by the `docs/demo_*.py` script named
in the table, and the numbers quoted in its worked solutions by `docs/solutions/<tutorial>.py`.
The measured timings in the solutions of the EMD tutorial depend on the machine.

| # | Topic | English | 繁體中文 | Script |
|---|---|---|---|---|
| 0 | History of HHT (start here) | [hht_history.md](docs/hht_history.md) | [繁中](docs/hht_history.zh-TW.md) |  |
| 1 | Fourier analysis (series, transform, DFT, windows, STFT) | [fourier_analysis.md](docs/fourier_analysis.md) | [繁中](docs/fourier_analysis.zh-TW.md) | `demo_fourier.py` |
| 2 | Wavelet analysis (CWT, Morlet, Haar) | [wavelet_analysis.md](docs/wavelet_analysis.md) | [繁中](docs/wavelet_analysis.zh-TW.md) | `demo_wavelet.py` |
| 3 | Non-linear and non-stationary signals (what the words mean, why HHT cares) | [nonlinear_nonstationary.md](docs/nonlinear_nonstationary.md) | [繁中](docs/nonlinear_nonstationary.zh-TW.md) | `demo_nonlinear_nonstationary.py` |
| 4 | Hilbert transform: definition, properties, examples | [hilbert_transform_basics.md](docs/hilbert_transform_basics.md) | [繁中](docs/hilbert_transform_basics.zh-TW.md) | `demo_hilbert_theory.py` |
| 5 | Analytic signal | [analytic_signal.md](docs/analytic_signal.md) | [繁中](docs/analytic_signal.zh-TW.md) | `demo_analytic_signal.py` |
| 6 | Hilbert transform in practice (discrete, end effect, causal) | [hilbert_transform.md](docs/hilbert_transform.md) | [繁中](docs/hilbert_transform.zh-TW.md) | `demo_hilbert_if.py` |
| 7 | Bedrosian's theorem (when the analytic signal is exact) | [bedrosian.md](docs/bedrosian.md) | [繁中](docs/bedrosian.zh-TW.md) | `demo_bedrosian.py` |
| 8 | Nuttall's theorem (how wrong is the quadrature approximation) | [nuttall.md](docs/nuttall.md) | [繁中](docs/nuttall.zh-TW.md) | `demo_nuttall.py` |
| 9 | Instantaneous frequency | [instantaneous_frequency.md](docs/instantaneous_frequency.md) | [繁中](docs/instantaneous_frequency.zh-TW.md) | `demo_hilbert_if.py` |
| 10 | Why EMD makes frequency readable | [why_emd_gives_frequency.md](docs/why_emd_gives_frequency.md) | [繁中](docs/why_emd_gives_frequency.zh-TW.md) | `demo_why_emd.py` |
| 11 | What an IMF is (worked examples) | [imf.md](docs/imf.md) | [繁中](docs/imf.zh-TW.md) | `demo_imf.py` |
| 12 | EMD in practice: sifting, stopping criteria, boundaries | [emd_algorithms.md](docs/emd_algorithms.md) | [繁中](docs/emd_algorithms.zh-TW.md) | `demo_emd_algorithms.py` |
| 13 | Instantaneous frequency in the HHT literature (Huang et al. 2009) | [huang_instantaneous_frequency.md](docs/huang_instantaneous_frequency.md) | [繁中](docs/huang_instantaneous_frequency.zh-TW.md) | `demo_huang_if.py` |
| 14 | Hilbert spectrum and marginal spectrum | [hilbert_spectrum.md](docs/hilbert_spectrum.md) | [繁中](docs/hilbert_spectrum.zh-TW.md) | `demo_hilbert_spectrum.py` |
| 15 | History of the Hilbert spectrum | [hilbert_spectrum_history.md](docs/hilbert_spectrum_history.md) | [繁中](docs/hilbert_spectrum_history.zh-TW.md) |  |
| 16 | EEMD, CEEMD and CEEMDAN | [ensemble_emd.md](docs/ensemble_emd.md) | [繁中](docs/ensemble_emd.zh-TW.md) | `demo_ensemble.py` |
| 17 | Fourier, wavelet and HHT compared (same signals, with numbers) | [fourier_wavelet_hht.md](docs/fourier_wavelet_hht.md) | [繁中](docs/fourier_wavelet_hht.zh-TW.md) | `demo_fourier_wavelet_hht.py` |
| 18 | HHT in real time: a sliding window on a drifting mHz QPO | [realtime_hht.md](docs/realtime_hht.md) | [繁中](docs/realtime_hht.zh-TW.md) | `demo_realtime.py` |
| 19 | HHT on real data: the mHz QPO of 4U 1636-53 in XMM-Newton light curves | [real_mhz_qpo.md](docs/real_mhz_qpo.md) | [繁中](docs/real_mhz_qpo.zh-TW.md) | `demo_real_qpo.py` |

Suggested reading order: *history* → *Fourier* → *wavelet* → *non-linear and non-stationary signals* → *Hilbert transform* → *analytic signal* → *Hilbert transform in practice* → *Bedrosian* → *Nuttall* → *instantaneous frequency* → *why EMD* → *IMF* → *EMD in practice* → *IF in the HHT literature* → *Hilbert spectrum* → *Hilbert spectrum history* → *EEMD / CEEMDAN* → *Fourier, wavelet and HHT compared* → *HHT in real time* → *HHT on real data*

Regenerate everything (figures go to `docs/figures/`):

```powershell
python docs/demo_fourier.py
python docs/demo_wavelet.py
python docs/demo_nonlinear_nonstationary.py
python docs/demo_why_emd.py
python docs/demo_imf.py
python docs/demo_hilbert_theory.py
python docs/demo_analytic_signal.py
python docs/demo_hilbert_if.py
python docs/demo_bedrosian.py
python docs/demo_nuttall.py
python docs/demo_emd_algorithms.py
python docs/demo_huang_if.py
python docs/demo_hilbert_spectrum.py
python docs/demo_ensemble.py
python docs/demo_fourier_wavelet_hht.py
python docs/demo_realtime.py
python docs/demo_real_qpo.py
python docs/demo_user_guide.py
```

## Design choices worth knowing

* **Extrema:** a plateau counts as one extremum at its last sample; endpoints are never extrema.
* **Envelopes:** natural cubic spline through the extrema, mirror-extended about both ends to soften the end effect.
* **Sifting stops** when $`\sum m^2/\sum h^2`$ < `sd_threshold` (default 0.05, stricter than the 0.2 used by MATLAB's `emd`, so results will not match it exactly) or after `max_sifts`. `stopping="rilling"` selects the Rilling–Flandrin criterion instead; `boundary="none"` turns off the mirror extension (see [emd_algorithms.md](docs/emd_algorithms.md)).
* **Decomposition stops** when the residue has fewer than 3 extrema, when an extracted IMF carries a negligible fraction of the residue energy, or at `max_imfs`.
* **Uneven sampling** is accepted by `emd(x, t=...)`, but the FFT-based Hilbert transform requires uniform samples.

## Known limitations

* On the NumPy reference the spline solver is a pure Python loop, but one decomposition is linear in the record length (about 6 s for a million samples and 4 IMFs on the machine used); the compiled core removes most of that. The ensemble methods multiply the cost by `n_ensemble`, and `ceemdan` also keeps every draw's noise modes in memory (about 15 GB for a million samples and 100 draws); `n_jobs` spreads it over threads (core) or processes (reference) (see [docs/user_guide.md](docs/user_guide.md#reproducibility-and-cost)).
* No uncertainty estimate on the instantaneous frequency. Judge significance by simulation.
* EMD suffers from mode mixing, end effects and noise sensitivity; the tutorials
  document these with measurements, including a case where plain EMD fails.
* Not yet validated against another implementation on real data.

## License

[MIT](LICENSE) © 2026 Tom Hsieh
