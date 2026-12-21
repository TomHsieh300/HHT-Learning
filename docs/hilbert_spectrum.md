# The Hilbert Spectrum and the Marginal Spectrum

*Companion to [imf.md](imf.md), [hilbert_transform.md](hilbert_transform.md),
[instantaneous_frequency.md](instantaneous_frequency.md) and
[bedrosian.md](bedrosian.md). 中文版：[hilbert_spectrum.zh-TW.md](hilbert_spectrum.zh-TW.md).
All numbers below are printed by [`demo_hilbert_spectrum.py`](demo_hilbert_spectrum.py).
Code: `hht.hilbert_spectrum`, `hht.marginal_spectrum`.*

*See also: [hilbert_spectrum_history.md](hilbert_spectrum_history.md) (where the Hilbert spectrum came from).*

---

## 1. Where we are in the pipeline

```text
x(t) --EMD--> IMFs c_k(t) --Hilbert--> a_k(t), f_k(t) --bin--> H(f,t) --integrate--> h(f)
```

By now each IMF $`c_k`$ has an instantaneous amplitude $`a_k(t)`$ and an
instantaneous frequency $`f_k(t)`$. The **Hilbert spectrum** is simply the way of
putting *all* of them on one time–frequency picture; the **marginal spectrum** is
that picture summed over time. Everything non-trivial in this tutorial is about
*what the picture means and what it does not mean*.

---

## 2. Definition

For $`K`$ IMFs, the Hilbert spectrum is the function that is non-zero only along the
curves $`f=f_k(t)`$, where it equals the weight $`a_k(t)^p`$:

```math
H(f,t)=\sum_{k=1}^{K}a_k(t)^{p}\;\delta\bigl(f-f_k(t)\bigr),\qquad p=2\ \text{(energy, default)}\ \text{or}\ p=1\ \text{(amplitude)}.
```

* It is a **distribution** (a sum of delta ridges), so in practice it is shown
  after smoothing it into bins. The binning is what the function
  `hilbert_spectrum` does.
* There is **no uncertainty principle** in the definition: at every instant each
  IMF has *one* frequency, so the ridge can be arbitrarily thin. The price is
  that this is only meaningful if each IMF really is one oscillation at a time
  (see [imf.md](imf.md) and [bedrosian.md](bedrosian.md)). It is a statement
  about the *decomposition*, not a free resolution gain.

The **marginal spectrum** integrates over time:

```math
h(f)=\int_0^{T}H(f,t)\,dt .
```

---

## 3. From IMFs to a grid: what the code does

`hilbert_spectrum(imfs, fs, n_freq=..., fmax=..., n_time=..., power=2, trim=...)`:

1. For each IMF compute $`a_k(t)`$ and $`f_k(t)`$ with
   `instantaneous_frequency` (the phase-gradient estimator of
   [instantaneous_frequency.md](instantaneous_frequency.md)).
2. Throw away the first and last `trim` samples (end effects, section 8).
3. Throw away any sample whose frequency is NaN, negative, or outside
   $`[f_\min,f_\max)`$; remember their total weight (`dropped`, section 8).
4. Put each remaining sample's weight $`a^p`$ into the bin
   (frequency bin of $`f_k(t)`$, time bin of $`t`$), summing over IMFs.
5. Divide by the bin sizes so the result is a **density** (next section).

The returned `HilbertSpectrum` holds `spectrum[n_freq, n_time]`, the bin-centre
axes `freq`, `time`, the widths `df`, `dt`, and `dropped`.

```python
import numpy as np
from hht import emd, hilbert_spectrum, marginal_spectrum

res = emd(x, t=t)                                   # x: your light curve, t: seconds
hs = hilbert_spectrum(res.imfs[:2], fs, n_freq=200, fmax=20.0, n_time=200, trim=300)
h = marginal_spectrum(hs)                           # shape (n_freq,)
print(hs.dropped)                                   # fraction of weight not placed
```

---

## 4. Amplitude or energy? (`power`)

Squared amplitude is energy for a wave, so $`p=2`$ is the default and the only
choice for which the marginal spectrum has an energy interpretation (section 5).
$`p=1`$ is sometimes preferred to keep weak components visible. Two IMFs of
amplitude 1 (10 Hz) and 3 (1 Hz) show the difference (S3):

| `power` | share of weight at 10 Hz | exact $`1/(1+3^p)`$ |
|---|---|---|
| 1 | 0.2500 | 0.2500 |
| 2 | 0.1000 | 0.1000 |

With $`p=2`$ the weak tone has 10% of the weight; with $`p=1`$ it has 25%. Neither
is "correct"; choose deliberately and **state it in any figure caption**. Colour
scales on Hilbert spectra are otherwise not comparable between papers.

---

## 5. Normalisation and the energy identity

Pick a frequency bin width $`\Delta f`$ and a time bin width $`\Delta t_j`$ (the
last bin may be shorter). A sample $`n`$ with weight $`w_n=a^p`$ is worth
$`w_n/f_s`$ (that is, $`w_n\,\Delta t_{\rm sample}`$) of "weight × time". Summing
those into bin $`(i,j)`$ and dividing by $`\Delta f\,\Delta t_j`$ gives

```math
H_{ij}=\frac{1}{f_s\,\Delta f\,\Delta t_j}\sum_{n\,\in\,(i,j)}w_n ,\qquad
h_i=\sum_j H_{ij}\,\Delta t_j .
```

Summing over everything, **the double integral of $`H`$ is the total weight**:

```math
\sum_{i,j}H_{ij}\,\Delta f\,\Delta t_j=\frac1{f_s}\sum_{n\ \text{placed}}a_n^{p}.
```

For $`p=2`$ this is the time-integrated squared amplitude of the placed samples,
and it does not depend on the bin sizes. This is a property worth testing,
because it catches bugs that make a spectrum look fine and be wrong. In the
three-component example (S1) the integral of the marginal spectrum is
**112.6933** and $`\sum a^2\,dt`$ over the same samples is **112.6933**; for
a 5.03 Hz tone the ratio is 1.000000 for every grid from 10 to 2000 frequency
bins (S4). The package's tests check the same identity for several `n_time`
choices.

---

## 6. A worked example

Signal (from [imf.md](imf.md)): an 8 Hz carrier with a 0.25 Hz amplitude
modulation, plus a 1→2.6 Hz chirp of amplitude 1.5, plus a linear trend 0.05 t;
40 s at 100 Hz. EMD returns three IMFs: the first two carry 31.8% and 68.1%
of the energy and the third (a spurious leftover) 0.06% (S1).

![hilbert spectrum](figures/hilbert_spectrum_3comp.png)

*Left: $`H(f,t)`$. The chirp is a thin line along the dashed true frequency; the
8 Hz carrier is a horizontal line whose brightness follows the 0.25 Hz amplitude
modulation. Right: the marginal spectrum and the Fourier periodogram of the same
data, with the trend removed.*

Measured:

* the marginal peak above 6 Hz is at **8.05 Hz** (true carrier 8.00; bin width 0.10 Hz);
* the chirp's ridge follows $`1+0.04t`$ with **RMS error 0.032 Hz**, maximum
  0.094 Hz, which is less than one frequency bin (the first and last 3 s are
  excluded by `trim`);
* `dropped` is 0 for both IMFs.

What the picture shows that a Fourier spectrum cannot: *when* the amplitude of the
8 Hz line varies, and *that* the low-frequency line is moving rather than a
smeared stationary line. What a Fourier spectrum shows that this picture cannot:
a calibrated statistical significance for the peaks (section 9).

---

## 7. Marginal spectrum versus Fourier spectrum

They answer different questions.

* **Fourier** $`|X(f)|^2`$: how much of the record is explained by a *stationary
  sinusoid* of frequency $`f`$ over the entire duration.
* **Marginal** $`h(f)`$: how much weight the signal *spent at* instantaneous
  frequency $`f`$, one instant at a time.

For a signal that really is a sum of constant sinusoids they agree. For a
chirp, both put the weight inside the swept band: a 3→7 Hz chirp over 100 s
puts 100.00% of the weight inside [3, 7.2] Hz in both (S2); the Hilbert
marginal is flat across the band (std/mean 0.023 over 3.5–6.5 Hz), as a
constant sweep rate demands, and the ridge recovers $`3+0.04t`$ with RMS error
0.030 Hz. The *additional* thing the Hilbert spectrum offers is the time axis.

The difference is dramatic for a non-sinusoidal waveform. Take
$`x=\cos(2\pi t+0.4\sin2\pi t)`$, a single IMF (S7):

| | Fourier | Hilbert marginal |
|---|---|---|
| weight at 1 Hz (±0.2) | 89.3% | (no single line: the weight is spread over a band) |
| weight at 2 Hz (±0.2) | 3.5% | 0.0% above 1.8 Hz |
| weight at 3 Hz (±0.2) | 0.04% | none |
| where 98% of the weight lies | three harmonic lines | **[0.62, 1.43] Hz** (exact IF range 0.60–1.40) |

Fourier explains the wave as a fundamental plus harmonics. The Hilbert spectrum
explains it as *one frequency that wobbles* between 0.6 and 1.4 Hz within each
cycle. Huang and co-workers call this *intrawave frequency modulation* and treat
it as the natural description of nonlinear oscillations. Be aware that the
interpretation is a matter of taste and debate: the wobble is real as a statement
about the analytic signal, but whether the physics contains a literally
frequency-modulated oscillator is a separate question. Use the word "harmonic"
for the Fourier picture and "intrawave modulation" for the Hilbert picture, and
do not mix them in one sentence.

---

## 8. Honest diagnostics

### 8.1 The `dropped` fraction

`dropped` is the fraction of the (trimmed) weight that could not be put on the
grid because the instantaneous frequency was NaN, negative or outside
$`[f_\min,f_\max)`$. It is the first thing to check (S5):

| input | `dropped` |
|---|---|
| the raw 3-component signal $`x`$, **not decomposed** | **0.085** |
| IMF1 | 0 |
| IMF2 | 0 |
| IMF3 (spurious, 0.06% of the energy) | 0.030 |

A clean IMF reports 0; a raw multi-component signal does not, because its
"instantaneous frequency" goes negative at the points where a fast and a slow
wave interfere ([imf.md](imf.md), [bedrosian.md](bedrosian.md)). A large
`dropped` on an IMF means the IMF is not a single oscillation or the grid does
not cover it, and the spectrum should not be trusted without looking at why.

### 8.2 The `trim` argument

The first and last cycles of any IMF suffer from the end effect of EMD (spline
extrapolation) and of the FFT-based Hilbert transform (periodic wrap). The
IMF1 envelope in the example has true maximum 1.3. Without trimming the largest
estimated amplitude is **1.939**; with `trim=50` or `trim=300` it is **1.316**
(S5). End-effect spikes are loud in a *colour map*, so trim by default
and report how much you trimmed.

### 8.3 What the bin width does and does not do

For a pure 5.03 Hz tone, the number of frequency bins containing more than 1% of
the peak is (S4):

| `n_freq` (fmax = 10 Hz) | 10 | 50 | 100 | 400 | 2000 |
|---|---|---|---|---|---|
| bin width (Hz) | 1.000 | 0.200 | 0.100 | 0.025 | 0.005 |
| bins above 1% of peak | 1 | 1 | 1 | 2 | 8 |

A finer grid does not "increase resolution": past a point it simply resolves the
small ripples of the instantaneous-frequency estimate around 5.03 Hz as extra
bins (eight bins of 0.005 Hz, i.e. about ±0.02 Hz, at the finest grid). Choose a bin width comparable to the
frequency accuracy you can justify, not the smallest one that fits in memory.

---

## 9. Pitfalls

1. **It is only as good as the decomposition.** Mode mixing, a spurious IMF, or
   a band-split tone will show up as extra ridges or smeared ridges. White noise
   makes this worse. A 5 Hz tone (unit amplitude) plus white noise of standard
   deviation $`\sigma`$ gives (S6; `max_imfs=8`):

   | $`\sigma`$ | IMFs | dropped | weight within 5 ± 0.5 Hz | within 5 ± 2 Hz |
   |---|---|---|---|---|
   | 0 | 1 | 0.000 | 1.000 | 1.000 |
   | 0.2 | 8 | 0.032 | 0.402 | 0.885 |
   | 0.5 | 8 | 0.156 | 0.319 | 0.705 |
   | 1.0 | 8 | 0.347 | 0.241 | 0.538 |

   Even at a signal-to-noise power ratio of about 12 ($`\sigma=0.2`$), the noise IMFs
   and the wandering frequency of the tone's IMF leave only 40% of the weight within
   ±0.5 Hz of the tone, and 35% of the weight is unplaceable at $`\sigma=1`$.
   Ensemble methods (EEMD, CEEMDAN: see the references) are designed to improve this;
   the package provides them as `hht.eemd` (CEEMD with `complementary=True`) and
   `hht.ceemdan`, see [ensemble_emd.md](ensemble_emd.md).
2. **No error bars.** A Hilbert spectrum is a deterministic map of one realisation.
   There is no p-value for a ridge. Compare with a Monte-Carlo null
   (decompose surrogate noise realisations with the same settings) before claiming a feature.
3. **Instantaneous frequency is only defined where the amplitude is not
   about to vanish.** The phase-gradient estimator is noisy where $`a`$ is small;
   weighting by $`a^2`$ already suppresses these samples, which is one practical
   benefit of $`p=2`$.
4. **Weights are not comparable across different `power`, `n_freq`, or `n_time`
   without normalisation.** The density normalisation of section 5 makes
   different grids comparable in *integral*; the peak height of a ridge still
   depends on the bin width, because the ridge is thinner than the bin.
5. **The marginal spectrum is not a power spectral density.** It has no
   frequency-resolution/variance trade-off and no leakage model. Do not fit
   Lorentzians to it and quote the Fourier-style parameters (quality factor, rms)
   without checking the procedure on simulated data.

---

## 10. Using it on QPO data (what to check first)

For a drifting mHz QPO in an X-ray light curve:

1. Bin the light curve evenly and fill gaps *before* EMD; this package assumes
   uniform sampling (it does not handle Poisson noise or good-time-interval gaps).
2. Remove or accept the trend; EMD returns it as the residue.
3. Decompose, then **look at the IMFs themselves**: which IMF has the QPO? What
   are its amplitude and frequency histories? (Plot $`f_k(t)`$ and $`a_k(t)`$ before the colour map.)
4. Build the spectrum from *only the IMFs you have identified as signal*, not from all of them.
5. Report `dropped`, `trim`, `power` and the grid.
6. Check against noise-only surrogates before claiming a drift.

---

## 11. Exercises

1. Verify the energy identity yourself: for a chirp, compute
   `marginal_spectrum(hs).sum() * hs.df` and `np.sum(a**2)/fs` over the trimmed
   samples for three different `n_time` values.
2. Build two IMFs by hand, 10 Hz with amplitude 1 and 1 Hz with amplitude 3. Show
   that the marginal-spectrum weight ratio equals $`1:9`$ for `power=2` and $`1:3`$ for `power=1`.
3. Reproduce the table in section 8.3 for a tone at a frequency that is exactly
   a bin centre. Which numbers change, and why?
4. Add white noise of $`\sigma=0.2`$ to the 3-component example. Which IMFs carry
   the 8 Hz carrier and the chirp now? How much does the ridge error grow?
5. Compare the marginal spectrum of the $`\varepsilon=0.4`$ wave of section 7 with
   its Fourier harmonics when $`\varepsilon`$ is 0.1 and 0.8. Where does the Hilbert
   picture stop being a useful description?

---

## 12. Solutions

All numbers in this section were produced by running the snippets shown (100 Hz sampling,
`from hht import emd, hilbert_spectrum, marginal_spectrum, instantaneous_frequency`).

### Exercise 1

Take the 3→7 Hz chirp of section 7 (100 s at 100 Hz), its single IMF, and `trim=300`.

```python
fs = 100.0
t = np.arange(0, 100, 1 / fs)
imf = emd(np.cos(2 * np.pi * (3.0 * t + 0.02 * t**2)), t=t).imfs[0]
a = instantaneous_frequency(imf, fs).amplitude[300:-300]
ref = np.sum(a**2) / fs
for n_time in (10, 100, 333):
    hs = hilbert_spectrum(imf, fs, n_freq=200, fmax=20.0, n_time=n_time, trim=300)
    print(n_time, marginal_spectrum(hs).sum() * hs.df, ref, hs.dropped)
```

| `n_time` requested | bins actually used | `marginal.sum()*df` | `sum(a**2)/fs` | `dropped` |
|---|---|---|---|---|
| 10 | 10 | 94.0014 | 94.0014 | 0 |
| 100 | 100 | 94.0014 | 94.0014 | 0 |
| 333 | 323 | 94.0014 | 94.0014 | 0 |

The values agree to all printed digits. The identity holds for every `n_time` because the code only
moves each sample's weight $`a_n^2/f_s`$ into some bin and then divides by $`\Delta f\,\Delta t_j`$,
while `marginal_spectrum` multiplies by $`\Delta t_j`$ again and the sum over $`i`$ multiplies by
$`\Delta f`$ (section 5); the bin sizes cancel exactly. Note that `n_time=333` does not divide the
10000 samples: the code uses 31 samples per bin, which gives 323 bins with a last bin of 0.18 s, and the
identity still holds because $`\Delta t_j`$ is the true width of each bin. The `dropped` value of 0 is what makes
"placed samples" equal to "all trimmed samples" here; if some weight were dropped, the left side would be smaller by
exactly that part.

### Exercise 2

Give the two IMFs directly (no EMD needed), `trim=200`, and compare the weight of each line.

```python
t = np.arange(0, 20, 1 / fs)
c = np.stack([np.cos(2 * np.pi * 10 * t), 3 * np.cos(2 * np.pi * 1 * t)])
for p in (1, 2):
    hs = hilbert_spectrum(c, fs, n_freq=100, fmax=20.0, trim=200, power=p)
    h = marginal_spectrum(hs) * hs.df
    print(p, h[hs.freq > 5].sum(), h[hs.freq <= 5].sum())
```

| `power` | weight at 10 Hz | weight at 1 Hz | ratio 10 Hz : 1 Hz |
|---|---|---|---|
| 1 | 16.000 | 48.000 | 1 : 3.000 |
| 2 | 16.000 | 144.000 | 1 : 9.000 |

Derivation. A constant-amplitude tone $`a\cos(2\pi f_0t)`$ has analytic signal $`a\,e^{i2\pi f_0t}`$, so
its instantaneous amplitude is exactly $`a`$ and its instantaneous frequency exactly $`f_0`$ (apart from
end effects removed by `trim`). All $`M`$ kept samples therefore fall into one frequency bin and
contribute $`a^p`$ each, so the weight of that line is $`M a^p/f_s`$ (here $`M=1600`$, so 16 = 1600/100
for $`a=1`$). The two IMFs have the same number of samples, so the ratio is
$`a_1^p:a_2^p=1:3^p`$, which is $`1:3`$ for $`p=1`$ and $`1:9`$ for $`p=2`$. The 10 Hz share is
$`1/(1+3^p)`$, i.e. 0.25 and 0.10, as in section 4.

### Exercise 3

Interpretation: for each grid, repeat the section 8.3 measurement with the tone moved to the centre of the
bin that contains 5.03 Hz (bin centres are $`(k+\tfrac12)\Delta f`$; the bin-centre tones are 5.5, 5.1, 5.05,
5.0375 and 5.0325 Hz for the five grids).

```python
t = np.arange(0, 20, 1 / fs)
for nf in (10, 50, 100, 400, 2000):
    df = 10 / nf
    fc = (np.floor(5.03 / df) + 0.5) * df           # centre of the bin that holds 5.03 Hz
    counts = []
    for f0 in (5.03, fc):
        hs = hilbert_spectrum(np.cos(2 * np.pi * f0 * t), fs, n_freq=nf, fmax=10.0, trim=100)
        h = marginal_spectrum(hs)
        counts.append(int(np.sum(h > 0.01 * h.max())))
    print(nf, counts)
```

| `n_freq` | 10 | 50 | 100 | 400 | 2000 |
|---|---|---|---|---|---|
| bins above 1%, tone at 5.03 Hz | 1 | 1 | 1 | 2 | 8 |
| bins above 1%, tone at bin centre | 1 | 1 | 1 | 3 | 9 |

Almost nothing changes. A line at a bin centre does not become a one-bin line on the fine grids: for the
5.03 Hz tone the instantaneous-frequency estimate itself oscillates between 5.003 and 5.060 Hz (largest
deviation 0.030 Hz), and that ripple spreads the line over 2 to 3 bins at $`\Delta f=0.025`$ Hz and 8 to 9 bins at
0.005 Hz, wherever the tone sits relative to the bin edges. On the coarse grids ($`\Delta f\ge0.1`$ Hz) the ripple is smaller
than a bin and the tone stays in one bin whether it is centred or not. Only the fine grids differ, and only by
one bin, because the position of the ripple relative to the bin edges decides how many edges it crosses. The lesson of
section 8.3 is therefore not a quantisation effect that centring can remove; it is that bins narrower than the
ripple resolve estimator noise.

### Exercise 4

Interpretation: add $`0.2\,\mathcal N(0,1)`$ to the 3-component signal of section 6 (10 noise
realisations, seeds 0 to 9), decompose with `emd(x, t=t)`, identify the IMFs by their median instantaneous
frequency, and measure the chirp ridge on the IMF that carries the chirp **alone**, with the same grid and `trim=300` as
section 6 (200 time bins, ridge = frequency bin of maximum density in each time bin, first and last 16 bins excluded).

```python
x = x0 + 0.2 * np.random.default_rng(seed).standard_normal(t.size)   # x0 = c1 + c2 + trend
res = emd(x, t=t)
med = [np.median(instantaneous_frequency(im, fs).frequency[300:-300]) for im in res.imfs]
hs = hilbert_spectrum(res.imfs[k_chirp], fs, n_freq=200, fmax=20.0, n_time=200, trim=300)
ridge = hs.freq[np.argmax(hs.spectrum, axis=0)]
err = (ridge - (1 + 0.04 * hs.time))[16:-16]
```

What changes:

* The number of IMFs rises from 3 to 6 or 7. IMF1 is noise (median frequency about 25 Hz, 4 to 8% of the energy).
* In every realisation IMF2 carries the 8 Hz carrier (correlation 0.86 to 0.94 with the true carrier; marginal
  peak between 7.75 and 8.25 Hz, against 8.05 Hz without noise) and IMF3 carries the chirp (correlation 0.92 to 0.98, 60 to 64% of the energy).
  The remaining IMFs lie below 1 Hz and are leftovers of the trend and of noise.
* The chirp ridge RMS error grows from 0.032 Hz to between 0.18 and 0.60 Hz (mean 0.37 Hz over the 10
  realisations), about ten times larger and several bins of 0.1 Hz. The worst single time bin is off by
  0.7 to 5.8 Hz (mean 3.3 Hz): at a few instants the noisy IMF's energy is concentrated at a wrong frequency,
  so an argmax ridge jumps. A median or energy-weighted ridge would be less sensitive, but the cause is the
  noise in the IMF, not the way the ridge is read.

Even though the right IMFs can be picked, the spectrum is visibly degraded, as section 9, item 1 warns.

### Exercise 5

The single IMF is analysed as in section 7 (100 s, `trim=300`, 100 bins up to 5 Hz). The exact phase derivative of
$`\cos(2\pi t+\varepsilon\sin2\pi t)`$ is $`1+\varepsilon\cos2\pi t`$, range $`[1-\varepsilon,1+\varepsilon]`$. Fourier columns
are the power share within $`\pm0.2`$ Hz of 0, 1, 2 and 3 Hz.

| $`\varepsilon`$ | IMFs | Fourier 0 / 1 / 2 / 3 Hz | Hilbert: 98% of weight in | exact IF range | share above 1.8 Hz | amplitude range of analytic signal |
|---|---|---|---|---|---|---|
| 0.1 | 1 | 0.5% / 99.3% / 0.25% / 0.00% | [0.93, 1.12] | [0.90, 1.10] | 0 | 1.000 to 1.002 |
| 0.4 | 1 | 7.1% / 89.3% / 3.5% / 0.04% | [0.62, 1.43] | [0.60, 1.40] | 0 | 1.000 to 1.037 |
| 0.8 | 1 | 21.7% / 67.7% / 10.2% / 0.47% | [0.43, 1.93] | [0.20, 1.80] | 10.0% | 1.000 to 1.120 |

* $`\varepsilon=0.1`$: Fourier is already almost a single line (99% at 1 Hz) and the Hilbert marginal is a
  narrow band of width 0.2 Hz around 1 Hz. Both descriptions are equally good; the "wobble" is tiny.
* $`\varepsilon=0.4`$: the case of section 7. Fourier needs the 0, 1 and 2 Hz lines; Hilbert needs one
  frequency moving over $`[0.6,1.4]`$ Hz.
* $`\varepsilon=0.8`$: the Hilbert picture stops being a faithful description. It reports weight above 1.8 Hz (10%) and
  down to 0.43 Hz, although the true phase derivative never exceeds 1.8 Hz and reaches 0.2 Hz only briefly, and the
  analytic-signal amplitude, which should be exactly 1 for this wave, varies by 12%. The reason is
  that $`\cos\theta`$ is the real part of $`e^{i\theta}`$, and the Hilbert transform recovers $`e^{i\theta}`$,
  only when the spectrum of $`\cos\theta`$ lies at positive frequency (Bedrosian condition,
  [bedrosian.md](bedrosian.md)). Phase modulation of depth $`\varepsilon`$ produces sidebands at $`1+n`$ Hz;
  for $`\varepsilon=0.8`$ the lower sidebands reach 0 Hz and below (the table shows 21.7% of the power within
  0.2 Hz of 0 Hz, against 0.5% for $`\varepsilon=0.1`$), and the Hilbert transform treats what lies below 0 Hz as its mirror image, so the analytic signal is no longer $`e^{i\theta}`$.
  A further check at $`\varepsilon=1.5`$, where the exact phase derivative becomes negative, gives 22 IMFs and an
  amplitude between 0.43 and 0.68: the wave has no single-oscillation description at all.

A usable rule from these runs: the intrawave-frequency description is trustworthy while the wave stays well
away from the Bedrosian violation, here $`\varepsilon\lesssim0.4`$, and should be checked
(constant amplitude of the analytic signal, no weight outside the exact IF range) before it is believed for larger $`\varepsilon`$.

---

## 13. References

* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, "A review on Hilbert–Huang transform: method and its applications to geophysical studies," *Rev. Geophys.* **46**, RG2006 (2008). doi:10.1029/2007RG000228
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
* Z. Wu, N. E. Huang, "Ensemble empirical mode decomposition: a noise-assisted data analysis method," *Adv. Adapt. Data Anal.* **1**(1), 1–41 (2009). doi:10.1142/S1793536909000047
* M. E. Torres, M. A. Colominas, G. Schlotthauer, P. Flandrin, "A complete ensemble empirical mode decomposition with adaptive noise," *Proc. IEEE ICASSP 2011*, Prague, 4144–4147. doi:10.1109/ICASSP.2011.5947265
