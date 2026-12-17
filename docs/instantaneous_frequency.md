# Instantaneous Frequency

*A from-scratch tutorial for the `hht` package.*
*繁體中文版：[instantaneous_frequency.zh-TW.md](instantaneous_frequency.zh-TW.md)*
*Prerequisite: [hilbert_transform.md](hilbert_transform.md). Context: [why_emd_gives_frequency.md](why_emd_gives_frequency.md).*

All numbers come from [`demo_hilbert_if.py`](demo_hilbert_if.py), using
`instantaneous_frequency()` from `src/hht/hilbert.py`:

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
QPO), amplitude 1. Standard deviation of $`\hat f_L`$ in mHz:

| noise $`\sigma`$ \ lag $`L`$ | 1 | 5 | 10 | 20 | 40 |
|---|---|---|---|---|---|
| 0.05 | 5.64 | 1.13 | 0.56 | 0.28 | 0.14 |
| 0.10 | 11.45 | 2.23 | 1.12 | 0.56 | 0.28 |
| 0.30 | 34.69 | 7.07 | 3.46 | 1.78 | 0.87 |

The formula predicts 11.25 mHz for $`(\sigma,L)=(0.1,1)`$ and 0.84 mHz for
$`(0.3,40)`$; the table has 11.45 and 0.87. The $`1/L`$ law holds to within a few
percent. The mean stays at 8.00 mHz (no bias).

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
  samples per cycle (about $`(\omega\Delta t)^2/6`$).
* **Spectral derivative** is the most accurate once sampling is adequate
  (≥ 8 samples/cycle) and reaches the floor sooner. At **4 samples/cycle it is
  the worst** (0.79): a modulated tone has harmonics beyond Nyquist, they alias,
  and the FFT derivative amplifies them. Nothing helps when the signal is
  under-sampled.
* **DESA-2** is exact on a pure tone and accurate on slowly varying frequency
  (verified: a pure 5 Hz tone is recovered to $`10^{-11}`$ Hz, a slow chirp to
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
$`L\approx`$ 20–40 gives sub-mHz noise while still resolving drifts on timescales of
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
2. Show analytically that the Section 4 spike has area $`\pm\pi`$ (the phase jump)
   regardless of how it is sampled.
3. Re-run Exp I4 with $`\sigma=0.1`$ but amplitude $`a=0.3`$. Does std scale as $`1/a`$?
4. Add an AM tone to Exp I3: $`a(t)=1+0.5\cos(2\pi t/8)`$ with a constant-frequency
   carrier. Which estimator gets worse, and why?
5. For Exp I5, sweep the noise level $`\sigma`$ and compare zero-crossing and the
   median-filtered Hilbert IF. Does pre-smoothing the data before counting
   crossings change the picture?
6. Implement the amplitude²-weighted marginal spectrum from an IMF's IF and
   amplitude, and compare it to the Fourier periodogram of the same IMF.

## 12. References (checked against published records)

Every entry below was checked against a publisher, index or library record; the notes say where a detail could not be confirmed.

* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* J. Ville, "Théorie et applications de la notion de signal analytique," *Câbles et Transmission* **2**, 61–74 (1948). Sources disagree on whether "61" is a volume or an issue number; check the original before citing precisely. English translation: RAND Corp. T-92 (1958).
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376; "Part 2: Algorithms and applications," *ibid.* 540–568.
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995); chapter 2, "Instantaneous frequency and the complex signal".
* P. Maragos, J. F. Kaiser, T. F. Quatieri, "Energy separation in signal modulations with application to speech analysis," *IEEE Trans. Signal Process.* **41**(10), 3024–3051 (1993). doi:10.1109/78.277799
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
