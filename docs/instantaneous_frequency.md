# Instantaneous Frequency

*A from-scratch tutorial for the `hht` package.*
*繁體中文版：[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md)*
*Prerequisite: [hilbert_transform.md](hilbert_transform.md). Context: [why_emd_gives_frequency.md](why_emd_gives_frequency.md).*

*See also: [analytic_signal.md](analytic_signal.md), [bedrosian.md](bedrosian.md), [nuttall.md](nuttall.md) and [huang_instantaneous_frequency.md](huang_instantaneous_frequency.md) (the alternative IF methods of Huang et al. 2009).*

All numbers come from [`demo_hilbert_if.py`](demo_hilbert_if.py), using
`instantaneous_frequency()` from `src/hht/analytic.py`:

```powershell
python docs/demo_hilbert_if.py
```

**After reading you should be able to:** define instantaneous frequency (IF)
precisely, compute it three different ways and know which one to trust, predict
how noise and sampling rate limit it, recognise the situations where it is
meaningless (negative values, spikes), and choose the estimator settings for a
slow, noisy oscillation like a mHz QPO.

---

## 1. The conceptual problem

"Frequency" normally means *cycles per unit time*, which needs a stretch of
time to count over. "Frequency **at an instant**" sounds self-contradictory. For
over a century the community went back and forth on whether it can mean
anything. The modern working answer is a **definition**, not a measurement:

```math
f(t)=\frac1{2\pi}\frac{d\theta}{dt},\qquad \theta(t)=\arg z(t),\qquad z=x+i\,\mathcal H[x],
```

i.e. *the rate of rotation of the analytic signal.* Whether that number is
physically meaningful depends on the signal. Much of this document is about
telling the two cases apart.

IF is **not** a replacement for the Fourier frequency. Fourier answers
"how much energy at frequency $`f`$, over the whole record?" IF answers "how fast
is the phase advancing right now?" For a pure stationary tone they agree. For
everything else they answer different questions.

---

## 2. A formula that needs no unwrapping

Write $`z=ae^{i\theta}`$. Differentiating,
$`\dot z=(\dot a+ia\dot\theta)e^{i\theta}`$, so
$`\bar z\dot z=a\dot a+i\,a^2\dot\theta`$ and

```math
\boxed{\ \dot\theta=\frac{\mathrm{Im}(\bar z\,\dot z)}{|z|^2}
=\frac{x\,\dot y-y\,\dot x}{x^2+y^2}\ },\qquad y=\mathcal H[x].
```

Reading it:

* It involves **derivatives of $`x`$ and $`y`$**, not of an angle, so there is no
  branch cut and no phase unwrapping.
* The denominator is $`a^2`$. **Where the amplitude is small the estimate is
  ill-conditioned** (Sections 5 and 6 show the consequences).
* For a pure tone, $`x=a\cos\omega t`$, $`y=a\sin\omega t`$:
  $`x\dot y-y\dot x=a^2\omega`$, so $`\dot\theta=\omega`$. ✓

### Three examples with known answers

| signal | analytic signal | $`f(t)`$ |
|---|---|---|
| $`a\cos 2\pi f_0t`$ | $`a\,e^{i2\pi f_0t}`$ | $`f_0`$ |
| linear chirp $`\cos 2\pi(f_0t+\tfrac12ct^2)`$ | phase $`2\pi(f_0t+\tfrac12ct^2)`$ | $`f_0+ct`$ |
| $`\cos(2\pi f_0t+\varepsilon\sin2\pi f_0t)`$ | phase as written | $`f_0\bigl(1+\varepsilon\cos2\pi f_0t\bigr)`$ |

The third is **intra-wave frequency modulation**: the frequency swings *inside*
each cycle (the waveform is not a pure sinusoid). IF represents this as one
smooth curve; Fourier needs a series of harmonics (see the EMD tutorial, Exp 5).

---

## 3. The exact IF of two components

Take $`z=a_1e^{i\theta_1}+a_2e^{i\theta_2}`$ with constant amplitudes and
$`\Delta=\theta_1-\theta_2`$. Insert into the boxed formula:

```math
\dot\theta=\frac{a_1^2\omega_1+a_2^2\omega_2+a_1a_2(\omega_1+\omega_2)\cos\Delta}
{a_1^2+a_2^2+2a_1a_2\cos\Delta}.
```

This is **exact** (no small-ratio approximation). It says the instantaneous
frequency of a sum is *a weighted average of the component frequencies with
weights $`a_i^2`$, plus a cross term that depends on the relative phase.*

Exp I1: $`a_1=1,f_1=10`$ Hz, $`a_2=2,f_2=1`$ Hz.

| quantity | value |
|---|---|
| closed-form IF range | $`-8.00\ldots+4.00`$ Hz |
| spectral-derivative estimate vs closed form (max difference) | $`1.3\times10^{-12}`$ Hz |
| `instantaneous_frequency()` range (phase gradient) | $`-5.91\ldots+3.96`$ Hz |
| `instantaneous_frequency()` vs closed form (max difference) | **2.09 Hz** |

Three lessons:

1. The IF of a two-tone signal **swings outside the interval $`[f_2,f_1]`$**
   (it reaches $`-8`$ Hz). The cross term makes it do this, and it is
   *mathematically correct* for the analytic signal. It is a sign that the
   analytic-signal IF is not a "frequency content" here.
2. The module's **central-difference phase gradient underestimates sharp dips**
   (−5.91 vs −8.00). Where $`|z|`$ is small the phase moves fast between two
   samples and a central difference smooths it. The EMD tutorial's quoted
   "−5.9 Hz" is this estimate, not the true minimum.
3. The **spectral-derivative estimate** (differentiate $`z`$ in the Fourier
   domain, then apply the boxed formula) matches the closed form to machine
   precision for this band-limited, integer-cycle signal.

---

## 4. When the IF is a spike, not a frequency

Equal amplitudes make the denominator vanish: if $`a_1=a_2`$ then
$`|z|^2=2a^2(1+\cos\Delta)\to0`$ at $`\Delta=\pi`$. There the trajectory of $`z`$
passes through the origin and the phase jumps by $`\pi`$. In continuous time the IF
has a (signed) delta-like spike; sampled, it becomes a short burst of large values.

![Equal amplitudes](figures/if_equal_amplitude.png)

Exp I2: 12 Hz + 8 Hz, both amplitude 1, so the "right" answer is the mean, 10 Hz.

| statistic | value |
|---|---|
| median IF | **10.000** Hz |
| plain mean IF | 8.000 Hz (wrong: dragged down by spikes down to −15 Hz) |
| amplitude²-weighted mean IF | **9.984** Hz |
| samples with $`\lvert f-10\rvert>1`$ Hz | 64 of 800 |
| mean amplitude at those samples | 0.126 (overall mean 1.274) |

The spikes sit exactly where the amplitude is ~10 % of its typical value.
This is why the **Hilbert spectrum weights each IF value by $`a^2`$**: a wild IF at
a time when the signal has almost no energy contributes almost nothing. Whenever
you summarise an IF series (mean, histogram, peak), do it with amplitude weights
or use a median; a plain mean is not safe.

---

## 5. When is IF a meaningful frequency?

Informally: when the signal is locally **one oscillation** whose amplitude and
phase change slowly compared with the oscillation itself. Formally this is the
Bedrosian condition ([Hilbert tutorial, Section 8](hilbert_transform.md)).
Practical consequences:

* **Monocomponent.** Sums of well-separated tones are the Section 3 case. Use
  EMD (or a band-pass) first. That is why HHT applies IF to IMFs, not to raw data.
* **No amplitude dips to zero**, otherwise Section 4 spikes appear.
* **No spectral content at negative frequency.** A strongly modulated tone has
  some. Exp I3 shows an error floor that no sampling rate removes:

  $`x=\cos(2\pi t+\varepsilon\sin2\pi t)`$ has sidebands at $`\pm n`$ cycles; the
  $`n=-2`$ one sits at $`-1`$ Hz and is folded by the transform. The floor in the
  tables of Section 7 is **0.0452 Hz for $`\varepsilon=0.4`$ and 0.0026 Hz for
  $`\varepsilon=0.1`$**. The ratio, 17, is close to $`(0.4/0.1)^2=16`$: the floor
  grows like $`\varepsilon^2`$, as expected for a sideband amplitude
  $`J_2(\varepsilon)\approx\varepsilon^2/8`$.

---

## 6. Noise and what it does to the estimate

Add white noise of standard deviation $`\sigma`$ to a tone of amplitude $`a`$. The
noise component perpendicular to $`z`$ tilts the phase by about
$`\sigma_\theta\approx\sigma/a`$ radians per sample, **independently** at each sample.
Differentiating independent errors amplifies them. For a phase difference over
$`\pm L`$ samples,

```math
\hat f_L[n]=\frac{f_s}{2\pi}\,\frac{\theta[n+L]-\theta[n-L]}{2L}
\ \Longrightarrow\
\mathrm{std}(\hat f_L)\approx\frac{f_s\,\sigma\sqrt2}{4\pi\,a\,L}.
```

($`L=1`$ is essentially what `instantaneous_frequency()` does.) Two things to see in
this formula: the error is **proportional to $`\sigma/a`$** (low amplitude is
bad) and **inversely proportional to $`L`$** (averaging over a longer baseline
helps, at the cost of time resolution $`\sim2L`$ samples).

Exp I4: an 8 mHz tone sampled at 1 sample/s (125 samples per cycle, like an mHz
QPO), amplitude 1. Standard deviation of $`\hat f_L`$ in mHz, averaged over 20 noise
realisations:

| noise $`\sigma`$ \ lag $`L`$ | 1 | 5 | 10 | 20 | 40 |
|---|---|---|---|---|---|
| 0.05 | 5.63 | 1.13 | 0.56 | 0.28 | 0.14 |
| 0.10 | 11.30 | 2.26 | 1.13 | 0.56 | 0.28 |
| 0.20 | 22.98 | 4.59 | 2.30 | 1.15 | 0.58 |
| 0.30 | 36.19 | 7.74 | 4.15 | 2.32 | 1.35 |

The formula predicts 11.25 mHz for $`(\sigma,L)=(0.1,1)`$ and 0.84 mHz for
$`(0.3,40)`$; the table has 11.30 and 1.35. Up to $`\sigma/a=0.2`$ the $`1/L`$ law holds
to within a few percent and the mean IF stays at 8.00 mHz (no bias). At $`\sigma=0.3`$
it breaks down: the noise occasionally makes the phase slip by an extra turn, the
standard deviation exceeds the formula by more at longer lags (1.35 instead of 0.84
at $`L=40`$), and the mean IF is 8.11 mHz (see also Exercise 3).

![Noise vs lag](figures/if_noise_lag.png)

**Choosing $`L`$ for a slow oscillation.** At 125 samples per cycle there is a lot
of room: $`L=40`$ averages over 81 samples, about 0.65 cycle, and cuts the
noise 40-fold versus $`L=1`$. The limit is that a frequency that changes
appreciably within those $`2L+1`$ samples is blurred. The rule: **take the largest
$`L`$ for which the frequency changes by less than your required error within
$`2L`$ samples.** For intra-wave modulation inside one cycle, $`L`$ must be a small
fraction of a cycle.

---

## 7. Numerical estimators compared

Exp I3 uses the intra-wave FM tone $`\cos(2\pi t+\varepsilon\sin2\pi t)`$ (true
$`f=1+\varepsilon\cos2\pi t`$) and measures the maximum error in the interior,
in Hz, versus samples per cycle. Three estimators:

* **Phase gradient**: `np.gradient(unwrap(angle(z)))` (what the module does).
* **Spectral derivative**: differentiate $`z`$ via the FFT, then the boxed formula
  of Section 2.
* **DESA-2** (Teager–Kaiser energy operator): works on the real signal with
  three-point operators, no Hilbert transform.

$`\varepsilon=0.4`$ (frequency swings ±40 % within each cycle):

| samples/cycle | 4 | 6 | 8 | 12 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| phase gradient | 0.164 | 0.094 | 0.074 | 0.058 | 0.052 | 0.047 | 0.046 |
| spectral derivative | 0.789 | 0.087 | 0.056 | 0.045 | 0.045 | 0.045 | 0.045 |
| DESA-2 | 0.400 | 0.497 | 0.274 | 0.169 | 0.177 | 0.204 | 0.209 |

$`\varepsilon=0.1`$:

| samples/cycle | 4 | 6 | 8 | 12 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| phase gradient | 0.0367 | 0.0185 | 0.0117 | 0.0067 | 0.0049 | 0.0032 | 0.0027 |
| spectral derivative | 0.1998 | 0.0051 | 0.0027 | 0.0026 | 0.0026 | 0.0026 | 0.0026 |
| DESA-2 | 0.100 | 0.104 | 0.064 | 0.047 | 0.047 | 0.057 | 0.058 |

![Estimators](figures/if_estimators.png)

How to read the tables:

* **Phase gradient** error shrinks with sampling until it hits the floor of
  Section 5 (0.046 / 0.0027). Central differences cost accuracy at few
  samples per cycle: a central difference is exact on a pure tone, and its error is
  about $`\theta'''\Delta t^2/6`$ rad/s, which for this signal is at most
  $`\varepsilon(\omega\Delta t)^2/6`$ Hz ($`\omega=2\pi`$ rad/s, the 1 Hz carrier).
* **Spectral derivative** is the most accurate once sampling is adequate
  (≥ 8 samples/cycle) and reaches the floor sooner. At **4 samples/cycle it is
  the worst** (0.79): a modulated tone has harmonics beyond Nyquist, they alias,
  and the FFT derivative amplifies them. Nothing helps when the signal is
  under-sampled.
* **DESA-2** is exact on a pure tone and accurate on slowly varying frequency
  (a pure 5 Hz tone is recovered to $`10^{-11}`$ Hz, a slow chirp to
  0.008 Hz). It performs **poorly here** because it assumes the frequency barely
  changes within three samples' reach; intra-wave modulation violates that.
  Choose it for slowly varying signals when you cannot afford an FFT (cheap,
  local, causal-friendly) and do not need intra-wave detail.
* The floor of the first two methods **does not come from differentiation**. It is
  the Hilbert transform's spectral-overlap error (Section 5). Sampling faster
  does not remove it.

---

## 8. Zero-crossing frequency, the simple alternative

Between consecutive zero crossings of an oscillation lies half a cycle, so
$`f\approx 1/(2\,\Delta t_{\text{crossings}})`$, one value per half cycle. This
needs no Hilbert transform.

Exp I5: linear chirp 2→6 Hz at 200 samples/s.

| | values produced | max error (clean) |
|---|---|---|
| Hilbert IF (phase gradient) | 3600 | 0.0099 Hz |
| zero-crossing | 144 | **0.0003** Hz |

On clean data, zero-crossing is **30× more accurate** but gives 25× fewer
values. With additive noise $`\sigma=0.1`$:

| | RMS error |
|---|---|
| zero-crossing | **413 Hz** (194 crossings found instead of 160) |
| Hilbert IF, raw | 2.28 Hz |
| Hilbert IF, 11-point median filter | **0.59 Hz** |

Noise creates **spurious extra crossings**, each producing a gigantic frequency.
Zero-crossing is great on a clean IMF and dangerous on noisy data, and the
Hilbert IF degrades more gracefully. Note that an IMF is, by its definition,
supposed to have one crossing per half cycle, so when EMD works well the two
methods should agree. Disagreement is a diagnostic that the IMF is contaminated.

---

## 9. The end effect on IF

The FFT-based analytic signal inherits the periodic-wrap error of the Hilbert
transform ([Hilbert tutorial, Section 6](hilbert_transform.md)), and differentiating makes it
worse. Exp I6: 5.25 Hz tone, 52.5 cycles, maximum $`|f-5.25|`$ in windows from
either end:

| distance from an end (samples) | 0–5 | 5–10 | 10–25 | 25–50 | 50–100 | 100–250 | 250–500 |
|---|---|---|---|---|---|---|---|
| max IF error (Hz) | **14.1** | 0.82 | 0.41 | 0.12 | 0.073 | 0.031 | 0.011 |

The first few samples can be off by up to a factor of three. The error drops
below 0.1 Hz (2 %) after about 50 samples (2.6 cycles) and below 0.03 Hz
(0.6 %) only after about 100 to 250 samples (5 to 13 cycles). **Never quote an
IF value from the first or last few cycles.**

---

## 10. A practical recipe

1. **Isolate one component** (EMD IMF, or a band-pass). Check that the IMF has
   no gap in its oscillation and a reasonably constant amplitude.
2. **Check for uniform sampling**; resample or segment otherwise.
3. **Trim the ends** by at least several cycles of the lowest frequency (Section 9).
4. **Compute** amplitude and phase from the analytic signal.
5. **Choose the estimator** from sampling and noise: lag-$`L`$ phase difference with
   $`L`$ set by Section 6 for noisy slow signals; spectral derivative for clean,
   well-sampled signals; zero-crossing as a cross-check on clean IMFs.
6. **Sanity checks**: fraction of negative IF values (should be 0), IF within
   $`[0,f_s/2]`$, spikes at low amplitude, agreement with the zero-crossing
   frequency.
7. **Summarise with amplitude weights** (or a median), never a plain mean.
8. **Report the settings**: SD threshold, $`L`$, trimming, estimator.

### Application to an mHz QPO

For a ~8 mHz QPO sampled at 1 s, 125 samples per cycle is plenty to oversample.
Expect: single-sample IF extremely noisy (Section 6, 11 mHz std at $`\sigma/a=0.1`$);
$`L\approx`$ 20–40 gives sub-mHz noise for $`\sigma/a\lesssim0.1`$ (at $`\sigma/a=0.2`$ the table has 1.15 mHz
for $`L=20`$ and 0.58 mHz for $`L=40`$) while still resolving drifts on timescales of
a fraction of a cycle (tens of seconds); noise in the original light curve is
Poisson, so $`\sigma/a`$ varies with the count rate. All of that has to be
**validated by simulation** with the same pipeline, and cross-checked against an
independent method (sliding-window periodogram, Lomb–Scargle, wavelet).

**In the package:** `instantaneous_frequency()` (phase-gradient estimator) and
`hilbert_spectrum()` / `marginal_spectrum()` with $`a^2`$ weighting (see
[hilbert_spectrum.md](hilbert_spectrum.md)). **Only in the demo script:** the
lag-$`L`$ estimator and the spectral-derivative estimator.

---

## 11. Exercises

1. Reproduce the closed-form IF of Section 3 for $`a_2=0.5`$ (smaller second tone).
   Does the IF still leave the interval $`[f_2,f_1]`$? Derive the condition on $`a_1/a_2`$.
2. Show analytically that the Section 4 spike has area $`\pm\pi`$ (the phase jump), and
   explain why this holds only modulo $`2\pi`$ once the signal is sampled.
3. Re-run Exp I4 with $`\sigma=0.1`$ but amplitude $`a=0.3`$. Does std scale as $`1/a`$?
4. Add an AM tone to Exp I3: $`a(t)=1+0.5\cos(2\pi t/8)`$ with a constant-frequency
   carrier. Which estimator gets worse, and why?
5. For Exp I5, sweep the noise level $`\sigma`$ and compare zero-crossing and the
   median-filtered Hilbert IF. Does pre-smoothing the data before counting
   crossings change the picture?
6. Implement the amplitude²-weighted marginal spectrum from an IMF's IF and
   amplitude, and compare it to the Fourier periodogram of the same IMF.

## 12. Solutions

All numbers below come from scripts run with the `hht` package. Code snippets
assume `import numpy as np` and `from hht import *`; `lag_if` and `desa2` are the
helper functions defined in [`demo_hilbert_if.py`](demo_hilbert_if.py).

### Exercise 1

Notation of Section 3: $`\omega_1>\omega_2`$, $`\Delta\omega=\omega_1-\omega_2`$, $`u=\cos\Delta`$,
$`D=a_1^2+a_2^2+2a_1a_2u`$ and $`N`$ the numerator, so $`\dot\theta=N/D`$.
Direct subtraction gives two identities:

```math
\dot\theta-\omega_2=\frac{a_1\,\Delta\omega\,(a_1+a_2u)}{D},\qquad
\omega_1-\dot\theta=\frac{a_2\,\Delta\omega\,(a_2+a_1u)}{D}.
```

(Check the first: $`N-\omega_2D=a_1^2(\omega_1-\omega_2)+a_1a_2(\omega_1-\omega_2)u`$.)
For $`a_1\neq a_2`$ we have $`D=|a_1+a_2e^{-i\Delta}|^2>0`$, so the signs are those of
the brackets:

* $`\dot\theta<\omega_2`$ is possible iff $`a_1+a_2u<0`$ for some $`u\in[-1,1]`$, i.e. iff $`a_2>a_1`$.
* $`\dot\theta>\omega_1`$ is possible iff $`a_2+a_1u<0`$ for some $`u`$, i.e. iff $`a_1>a_2`$.

So **the answer to "does the IF still leave $`[f_2,f_1]`$?" is yes, and the condition
on $`a_1/a_2`$ is only $`a_1\neq a_2`$**: the IF escapes the interval on the side of the
*stronger* tone for every amplitude ratio (below $`f_2`$ if $`a_2>a_1`$, above $`f_1`$ if $`a_1>a_2`$). (For $`a_1=a_2`$ it does not escape by a finite
amount but has the spikes of Section 4.) The ratio only controls how far it escapes.
$`\dot\theta`$ is a ratio of two functions linear in $`u`$, hence monotone in $`u`$, so
the extremes are at $`u=\pm1`$:

```math
\dot\theta\big|_{u=-1}=\frac{a_1\omega_1-a_2\omega_2}{a_1-a_2},\qquad
\dot\theta\big|_{u=+1}=\frac{a_1\omega_1+a_2\omega_2}{a_1+a_2}.
```

The second lies inside $`[\omega_2,\omega_1]`$ (a weighted mean). With
$`r=a_1/a_2`$ the first equals $`f_1+(f_1-f_2)/(r-1)`$ for $`r>1`$ (above $`f_1`$) and
$`f_2-(f_1-f_2)\,r/(1-r)`$ for $`r<1`$ (below $`f_2`$).

For $`a_1=1,\ a_2=0.5`$ ($`r=2`$, $`f_1=10`$, $`f_2=1`$): the IF runs from
$`(10+0.5)/1.5=7`$ Hz to $`10+9/1=19`$ Hz. It does leave $`[1,10]`$, but now on the
**upper** side, whereas for $`a_2=2`$ (Section 3) it left on the lower side.

```python
fs = 100.0; t = np.arange(0, 10, 1 / fs); a1, a2, f1, f2 = 1.0, 0.5, 10.0, 1.0
d = 2 * np.pi * (f1 - f2) * t
f_th = (a1**2 * f1 + a2**2 * f2 + a1 * a2 * (f1 + f2) * np.cos(d)) / (
    a1**2 + a2**2 + 2 * a1 * a2 * np.cos(d))
x = a1 * np.cos(2 * np.pi * f1 * t) + a2 * np.cos(2 * np.pi * f2 * t)
f_num = instantaneous_frequency(x, fs).frequency[100:-100]
print(f_th.min(), f_th.max(), f_num.min(), f_num.max())
```

Output: closed form $`7.00\ldots19.00`$ Hz; `instantaneous_frequency()` gives
$`7.04\ldots16.91`$ Hz, again underestimating the sharp excursion (maximum difference
2.09 Hz), as in Section 3. Other ratios agree with the formula: $`a_2=0.1`$ gives
$`9.18\ldots11.00`$ Hz.

### Exercise 2

Write $`z=e^{i\theta_2}w`$ with $`w=a_2+a_1e^{i\Delta}`$, so
$`\dot\theta=\omega_2+\tfrac{d}{dt}\arg w`$. The first term is smooth; the spike
belongs to $`\arg w`$. Let $`d=a_1-a_2`$ (small) and put $`\Delta=\pi+\delta`$ with
$`\delta=\Delta\omega\,(t-t_0)`$ small. To leading order
$`w=a_2-a_1e^{i\delta}\approx-(d+i\,a_1\delta)`$, hence, up to a constant,

```math
\arg w=\arctan\frac{a_1\delta}{d}
\ \Longrightarrow\
\frac{d}{d\delta}\arg w=\frac{a_1d}{d^2+a_1^2\delta^2}.
```

This is a Lorentzian in $`\delta`$ of width $`|d|/a_1`$ and area

```math
\int_{-\infty}^{\infty}\frac{a_1d}{d^2+a_1^2\delta^2}\,d\delta=\pi\,\mathrm{sgn}(d),
```

**independent of $`d`$**. In time, $`\dot\theta`$ has area $`\pm\pi`$ (rad; $`\pm\tfrac12`$
cycle for $`f=\dot\theta/2\pi`$): it is the continuous version of the phase jump.
As $`d\to0`$ the width shrinks, the height $`\Delta\omega\,a_1/|d|`$ grows, and the area stays
$`\pi\,\mathrm{sgn}(a_1-a_2)`$, which becomes the delta-like spike of Section 4.
The sign says that the trajectory of $`z`$ winds once around the origin per beat
(counter-clockwise relative to the $`\theta_2`$ frame) if $`a_1>a_2`$, and passes beside
it without winding if $`a_1<a_2`$.

**Sampling.** The sum $`\sum\hat\theta'[n]\,\Delta t`$ of the central-difference estimate
telescopes to the unwrapped phase difference, and unwrapping chooses each increment
modulo $`2\pi`$. So the sampled area is $`\pm\pi`$ only **modulo $`2\pi`$**: it is
$`\pi\,\mathrm{sgn}(a_1-a_2)`$ if the samples resolve the dip, but can come out as the
opposite sign if they do not. The text of the exercise was adjusted accordingly.
Experiment: 12 Hz (amplitude 1) plus 8 Hz (amplitude $`a_2`$); extra unwrapped phase per
beat period beyond the smooth part $`2\pi\cdot10\,\mathrm{Hz}\cdot t`$, in units of $`\pi`$:

```python
f1, f2 = 12.0, 8.0; T = 1 / (f1 - f2)
for fs in (100.0, 400.0, 2000.0):
    for a2 in (0.9, 0.999, 1.0, 1.001, 1.1):
        t = np.arange(0, 10, 1 / fs)
        x = np.cos(2*np.pi*f1*t) + a2*np.cos(2*np.pi*f2*t)
        ph = np.unwrap(np.angle(analytic_signal(x)))
        i0, i1 = int(3 * fs), int(7 * fs)
        extra = ph[i1] - ph[i0] - 2*np.pi*10*(t[i1] - t[i0])
        print(fs, a2, extra / ((t[i1] - t[i0]) / T) / np.pi)
```

| $`f_s`$ (Hz) | $`a_2=0.9`$ | 0.999 | 1.0 | 1.001 | 1.1 |
|---|---|---|---|---|---|
| 100 | +1.000 | **−1.000** | −1.000 | −1.000 | −1.000 |
| 400 | +1.000 | +1.000 | −0.500 | −1.000 | −1.000 |
| 2000 | +1.000 | +1.000 | −0.875 | −1.000 | −1.000 |

The value is $`+\pi`$ for $`a_2<a_1`$ and $`-\pi`$ for $`a_2>a_1`$, as derived. For
$`a_2=0.999`$ the dip (width $`\sim d/(a_1\Delta\omega)`$, far below one sample) is not
resolved, and the sampled jump can fall on either side of $`\pi`$: it comes out as $`-\pi`$
at $`f_s=100`$ Hz but $`+\pi`$ at 400 and 2000 Hz (the same value modulo $`2\pi`$). For exactly $`a_1=a_2`$ the continuous area is
undefined and the sampled value depends on where the samples fall (here
$`-1`$, $`-0.5`$, $`-0.875`$). This is the origin of the plain mean of 8 Hz instead of
10 Hz in Exp I2: each beat adds a phase jump of $`-\pi`$, which lowers the mean frequency by
$`\pi/(2\pi T)=2`$ Hz.

### Exercise 3

Interpretation: Exp I4 with $`a=0.3`$ and $`\sigma=0.1`$ (so $`\sigma/a=0.33`$), standard
deviation of the lag-$`L`$ estimate in mHz, averaged over 20 noise realisations.

```python
fs, n, f0 = 1.0, 6000, 1 / 125.0; t = np.arange(n) / fs
def row(a, sigma, seed):
    x = a * np.cos(2*np.pi*f0*t) + sigma * np.random.default_rng(seed).standard_normal(n)
    return [1e3 * np.nanstd(lag_if(x, fs, L)[200:-200]) for L in (1, 5, 10, 20, 40)]
mean_row = lambda a, s: np.mean([row(a, s, k) for k in range(20)], axis=0)
```

| $`L`$ | 1 | 5 | 10 | 20 | 40 |
|---|---|---|---|---|---|
| $`a=1,\ \sigma=0.1`$ | 11.30 | 2.26 | 1.13 | 0.56 | 0.28 |
| $`a=0.3,\ \sigma=0.1`$ | 41.39 | 9.41 | 5.32 | 3.18 | 1.98 |
| ratio | 3.66 | 4.16 | 4.72 | 5.63 | 7.01 |
| $`1/a`$ law predicts | 3.33 | 3.33 | 3.33 | 3.33 | 3.33 |

**Not exactly.** The result depends only on $`\sigma/a`$ (the rows for $`a=0.3,\sigma=0.1`$
and $`a=1,\sigma=0.333`$ are identical), and the $`1/a`$ law, which is a first-order
small-noise result (Section 6), holds when $`\sigma/a`$ is small: at
$`\sigma=0.03`$ the $`a=0.3`$ run ($`\sigma/a=0.1`$) is 3.35 times the $`a=1`$ run at every
$`L`$, and the ratio is 3.33 at $`\sigma=0.01`$ ($`\sigma/a=0.033`$). At $`\sigma/a=0.33`$ the standard deviation
is larger than the formula predicts, and the excess grows with $`L`$ (7.0 instead of
3.3 at $`L=40`$), so the benefit of long lags is smaller than the $`1/L`$ law
suggests. The estimate is also biased: the mean IF is about 8.3 mHz instead of 8.00
mHz. Rule of thumb: keep $`\sigma/a\lesssim0.1`$ when using the Section 6
formula.

### Exercise 4

Interpretation: the carrier has constant frequency ($`\varepsilon=0`$, true IF
$`=1`$ Hz) and amplitude $`a(t)=1+0.5\cos(2\pi t/8)`$, same grid as Exp I3 (64 cycles).
Maximum interior error in Hz versus samples per cycle:

```python
ppc = 32; fs = float(ppc); n = ppc * 64; t = np.arange(n) / fs
x = (1 + 0.5*np.cos(2*np.pi*t/8)) * np.cos(2*np.pi*t)
# estimators of Section 7: instantaneous_frequency, spectral derivative, desa2
```

| samples/cycle | 4 | 6 | 8 | 12 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|
| phase gradient | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ |
| spectral derivative | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ | $`<10^{-12}`$ |
| DESA-2 | 0.1015 | 0.0241 | 0.0166 | 0.0194 | 0.0204 | 0.0213 | 0.0217 |

**Only DESA-2 gets worse.** The AM spectrum ($`1\pm0.125`$ Hz) stays at positive
frequencies, so the Bedrosian condition holds and the analytic signal is exactly
$`a(t)e^{i2\pi t}`$: its phase is linear and both Hilbert-based estimators are exact (errors below
$`10^{-12}`$ Hz at every sampling rate in the table, including 4 samples/cycle). DESA-2 estimates the
frequency from a three-point Teager energy ratio that assumes the amplitude is
constant over its neighbourhood; the amplitude change leaves a residual. The error
grows roughly as the square of the modulation rate: with the AM period 16, 8, 4, 2 s (at 32
samples/cycle) it is 0.0057, 0.0213, 0.0716, 0.2076 Hz (successive ratios 3.8, 3.4, 2.9).

Adding the same AM to the FM tone of Exp I3 ($`\varepsilon=0.4`$) is different: the floors
of the Hilbert-based estimators rise from 0.045 Hz to about 0.147 Hz at 16 or more
samples/cycle (phase gradient 0.1469, spectral derivative 0.1471 at 64), and DESA-2 from 0.209 to 0.265 Hz.
The largest errors occur where $`a(t)`$ is small (0.147 Hz for $`a<0.75`$, 0.081 Hz for
$`a>1.25`$), a reminder that IF errors are worst at low amplitude.

### Exercise 5

Interpretation: the chirp of Exp I5 (2 to 6 Hz, 200 samples/s), RMS error in Hz for
each $`\sigma`$ averaged over 10 noise seeds, with the interior trimmed as in Section 8, "zc
smoothed" meaning a 9-point moving average applied to the data before counting crossings,
and the Hilbert IF filtered by the 11-point median of Section 8.

```python
def zc_error(x):   # half-cycle frequency minus truth, for 1 s < t < 19 s
    idx = np.nonzero(np.sign(x[:-1]) * np.sign(x[1:]) < 0)[0]
    tz = t[idx] - x[idx] * (t[idx + 1] - t[idx]) / (x[idx + 1] - x[idx])
    tm = 0.5 * (tz[1:] + tz[:-1]); f = 1 / (2 * np.diff(tz)); ok = (tm > 1) & (tm < 19)
    return f[ok] - (2.0 + 0.2 * tm[ok])
smooth = lambda x, k=9: np.convolve(np.pad(x, k // 2, mode="edge"), np.ones(k) / k, mode="valid")
```

| $`\sigma`$ | zero-crossing | zc smoothed (9) | Hilbert raw | Hilbert, median 11 |
|---|---|---|---|---|
| 0.02 | 0.032 | 0.014 | 0.452 | 0.118 |
| 0.05 | 35.3 | 0.035 | 1.13 | 0.296 |
| 0.1 | 356 | 0.070 | 2.27 | 0.596 |
| 0.2 | 12 479 | 0.142 | 4.61 | 1.22 |
| 0.3 | 2 224 | 2.80 | 7.20 | 1.91 |
| 0.5 | 9 465 | 352 | 15.0 | 4.50 |

Results:

* **Raw zero-crossing** is good only for very small noise ($`\sigma=0.02`$: 0.032 Hz,
  no spurious crossings, 160 found). From $`\sigma=0.05`$ on spurious crossings
  appear (163, 197, 319 crossings at $`\sigma=0.05,0.1,0.2`$ instead of 160) and a few
  gigantic values dominate the RMS (which is why it is not monotone in $`\sigma`$); its
  median absolute error is a moderate 0.02 to 0.125 Hz for $`\sigma\le0.1`$ but 8 to 57 Hz for
  $`\sigma\ge0.2`$.
* The **median-filtered Hilbert IF** degrades smoothly, roughly in proportion to
  $`\sigma`$ (0.12 to 4.5 Hz).
* **Yes, pre-smoothing changes the picture completely.** With a 9-point moving
  average the zero-crossing method has 160 crossings up to $`\sigma=0.2`$ and RMS 0.07
  Hz at $`\sigma=0.1`$, 8 times better than the median-filtered Hilbert IF, and is better
  than it up to $`\sigma\approx0.2`$. It fails at $`\sigma\ge0.3`$ (2.8 Hz, then 352 Hz),
  where occasional extra crossings return (170 on average at $`\sigma=0.5`$). The comparison
  is fair only if the Hilbert IF gets the same smoothing: Hilbert IF of the smoothed data
  gives 0.320, 0.970, 1.653 Hz for $`\sigma=0.1,0.3,0.5`$ (0.138, 0.414, 0.696 with the
  median filter as well), which still does not beat the smoothed zero-crossing at
  $`\sigma\le0.2`$ but is much more robust at $`\sigma\ge0.3`$.

```python
for sigma in (0.02, 0.05, 0.1, 0.2, 0.3, 0.5):
    ...  # 10 seeds; rms(zc_error(x)), rms(zc_error(smooth(x))), Hilbert IF raw / median(11)
```

### Exercise 6

Normalisation. For the IMF $`c`$ with analytic signal $`z`$,
`marginal_spectrum` satisfies $`\int h\,df=\sum_n a_n^2/f_s`$ with $`a^2=c^2+y^2`$ ($`y`$ the Hilbert transform of $`c`$), and
for an oscillation $`y^2`$ has on average the same value as $`c^2`$, so
$`\int h\,df\approx2\sum c^2/f_s`$. The one-sided Fourier energy density
$`P(f)=2|C_k|^2/f_s^2`$ ($`C_k`$ the DFT) integrates to $`\sum c^2/f_s`$. Hence
**$`h(f)`$ should be compared with $`2P(f)`$** (factor 2).

```python
fs, n = 100.0, 4000; t = np.arange(n) / fs
def marginal_vs_fourier(x, df=0.5, trim=200):
    imf = emd(x).imfs[0]
    hs = hilbert_spectrum(imf, fs, n_freq=int(fs / 2 / df), trim=trim)   # a^2 weights
    h = marginal_spectrum(hs)
    xs = imf[trim:-trim]; f = np.fft.rfftfreq(xs.size, 1 / fs)
    P = 2 * np.abs(np.fft.rfft(xs))**2 / fs**2           # one-sided energy density
    Pb = np.array([P[(f >= lo) & (f < lo + df)].sum() * (f[1] - f[0]) / df
                   for lo in hs.freq - df / 2])           # same 0.5 Hz bins
    return hs.freq, h, Pb
```

| IMF | $`\int h\,df\,/\!\int P\,df`$ | correlation of $`h/2`$ with $`P`$ | where is the weight? |
|---|---|---|---|
| tone 5.25 Hz | 2.000 | 1.000 | both in the single bin containing 5.25 Hz |
| chirp 2 to 6 Hz (0.1 Hz/s, 40 s) | 2.001 | 0.999 | both spread over 2 to 6 Hz |
| FM tone $`\cos(2\pi5t+0.5\sin2\pi5t)`$ | 1.714 | 0.292 | $`h`$: 2.5 to 8.0 Hz; $`P`$: 0.25, 5.25, 10.25 Hz bins only |

Interpretation. For a stationary tone and for a slow chirp the two agree (apart from
the factor 2), because a slowly varying frequency can be read either as "time spent at
$`f`$" or as spectral content at $`f`$. For the intra-wave modulated tone they disagree
fundamentally: Fourier puts the energy at the fundamental and its harmonics (peaks at
about 0, 5, 10 Hz), while the Hilbert marginal spectrum reports the frequency actually
swinging between $`5(1\pm0.5)`$ Hz, i.e. a continuous band from 2.5 to 8 Hz with no
harmonics (this is the Section 2 picture of intra-wave FM). The energy ratio also falls to
1.71 instead of 2: for such a non-sinusoidal waveform $`a^2`$ is no longer twice the
local mean of $`c^2`$.

## 13. References

* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* J. Ville, "Théorie et applications de la notion de signal analytique," *Câbles et Transmission* **2**, 61–74 (1948). Some sources list "61" as an issue number. English translation: RAND Corp. T-92 (1958).
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376; "Part 2: Algorithms and applications," *ibid.* 540–568.
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995); chapter 2, "Instantaneous frequency and the complex signal".
* P. Maragos, J. F. Kaiser, T. F. Quatieri, "Energy separation in signal modulations with application to speech analysis," *IEEE Trans. Signal Process.* **41**(10), 3024–3051 (1993). doi:10.1109/78.277799
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
