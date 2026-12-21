# Why Does EMD Let Us Read Off Frequency?

*A from-scratch tutorial for the `hht` package.*
*繁體中文版：[why_emd_gives_frequency.zh-TW.md](why_emd_gives_frequency.zh-TW.md)*

*See also: [emd_algorithms.md](emd_algorithms.md) (sifting details, stopping criteria and boundary handling) and [hht_history.md](hht_history.md).*

Every number quoted below is produced by [`demo_why_emd.py`](demo_why_emd.py)
using the NumPy-only `emd()` in this repository. Run it yourself:

```powershell
python docs/demo_why_emd.py      # writes docs/figures/*.png, prints the numbers
```

---

## 0. The short answer

**EMD does not measure frequency. It prepares a signal so that frequency becomes
a meaningful, well-defined quantity, and the Hilbert transform then reads it off.**

1. *Instantaneous frequency* is the time-derivative of a phase, $`\omega(t)=\dot\theta(t)`$.
2. A phase is only well defined for a signal that is locally **one oscillation
   about zero**. A sum of oscillations has no single phase.
3. EMD splits a signal into pieces (IMFs) that each satisfy that requirement,
   by peeling off the fastest local oscillation first, then the next, and so on.
4. The Hilbert transform turns each IMF into a rotating complex number
   $`a(t)e^{i\theta(t)}`$, whose angular speed is the frequency.

The rest of this document justifies each step and shows where it fails.

---

## 1. Two meanings of "frequency"

| | Fourier frequency | Instantaneous frequency |
|---|---|---|
| Basis | fixed sinusoids $`e^{i\omega t}`$ over the whole record | local phase rate $`\dot\theta(t)`$ |
| Question answered | "how much energy at $`\omega`$, overall?" | "how fast is it oscillating *right now*?" |
| Non-stationary signal | smeared over many $`\omega`$ | a curve $`\omega(t)`$ |
| Waveform distortion | needs many harmonics | one smooth curve (Section 7) |

Fourier analysis assumes the building blocks are *predefined*. HHT lets the data
define its own building blocks (the IMFs). That is the entire philosophy, and
also the source of its weaknesses (Section 9).

---

## 2. Instantaneous frequency via the analytic signal

For a real signal $`x(t)`$ define its Hilbert transform

```math
\mathcal H[x](t)=\frac1\pi\,\mathrm{P.V.}\!\int_{-\infty}^{\infty}\frac{x(\tau)}{t-\tau}\,d\tau ,
```

and the **analytic signal**

```math
z(t)=x(t)+i\,\mathcal H[x](t)=a(t)\,e^{i\theta(t)} .
```

In the Fourier domain this is simple: keep the positive frequencies, double
them, delete the negative ones. For $`x=\cos\omega t`$ you get
$`z=e^{i\omega t}`$, a point rotating on the unit circle at angular speed $`\omega`$.
Then

```math
a(t)=|z(t)|,\qquad \theta(t)=\arg z(t),\qquad
\omega(t)=\frac{d\theta}{dt},\quad f(t)=\frac{\omega(t)}{2\pi}.
```

The helper `analytic()` in the demo script implements exactly this with an FFT.

So frequency is the **angular speed of $`z`$ in the complex plane**. Hold on to
this picture; everything below is about when that rotation is meaningful.

---

## 3. Why Hilbert alone is not enough

Take two tones, a 10 Hz tone of amplitude 1 and a 1 Hz tone of amplitude 2
(Exp 1):

```math
x=a_1\cos\theta_1+a_2\cos\theta_2,\quad a_1=1,\ \theta_1=2\pi\!\cdot\!10\,t,\ a_2=2,\ \theta_2=2\pi\!\cdot\!1\,t .
```

The analytic signal is the sum of two rotating vectors:

```math
z=a_1e^{i\theta_1}+a_2e^{i\theta_2}
 =a_2e^{i\theta_2}\bigl(1+r\,e^{i\Delta}\bigr),\qquad r=\tfrac{a_1}{a_2},\ \Delta=\theta_1-\theta_2 .
```

The big vector rotates at the slow rate and the small one circles around its tip.
For $`r<1`$ the factor $`1+re^{i\Delta}`$ never encircles the origin, so

```math
\theta=\theta_2+\arg\bigl(1+re^{i\Delta}\bigr)\approx\theta_2+r\sin\Delta
\ \Rightarrow\
\omega\approx\omega_2+r(\omega_1-\omega_2)\cos\Delta .
```

The "frequency" is the slow tone's frequency **plus a ripple of size
$`r|\omega_1-\omega_2|`$ that has nothing to do with any real oscillation**. If the
ripple is larger than $`\omega_2`$, the frequency goes **negative**.

![Hilbert on raw x vs on IMFs](figures/fig1_hilbert_raw_vs_imf.png)

Measured (interior samples only):

| Input to Hilbert | Result |
|---|---|
| raw $`x`$ | estimated IF swings between −5.9 and +4.0 Hz, **248 samples negative** (exact range −8 to +4) |
| IMF1 | median 10.00 Hz, IQR [10.00, 10.00] |
| IMF2 | median 1.00 Hz, IQR [1.00, 1.00] |

The first-order formula predicts a swing of about $`\pm4.5`$ Hz around 1 Hz, but
$`r=0.5`$ is not small, so it is only a rough guide. The *exact* IF of this signal
(derived in [instantaneous_frequency.md](instantaneous_frequency.md), Section 3)
sweeps from **−8 to +4 Hz**. The −5.9 Hz in the table is what the module's
central-difference estimator reports; it underestimates the sharp dips. The
qualitative conclusion is what matters: a two-component signal has no single
instantaneous frequency.

This is the content of classical results (Bedrosian's theorem, and the
"narrow-band" requirement): $`\dot\theta`$ is physically meaningful only for a
signal with **one** local oscillation. HHT's whole point is to manufacture such
signals.

---

## 4. What an IMF is, and why it fixes the problem

> A longer, example-driven treatment of this section, with a worked decomposition,
> is in [imf.md](imf.md).

An **intrinsic mode function** satisfies two conditions:

1. Over the record, the number of extrema and the number of zero crossings
   differ by **at most one**.
2. At every point, the mean of the upper and lower envelopes is **zero**.

What each one buys you, in terms of the rotating-vector picture:

* **Condition 1 (no riding waves).** Between two consecutive zero crossings
  there is exactly one extremum. So no small wiggle sits on the shoulder of a
  bigger wave. Such a wiggle is what makes $`z`$ make a little loop, giving the
  ripple of Section 3.
* **Condition 2 (local symmetry).** The signal swings equally above and below
  zero, so $`z=x+i\mathcal H[x]`$ circles the origin once per oscillation and
  $`\theta(t)`$ increases monotonically. A signal with a slowly varying offset
  would make $`z`$ circle a point that is *not* the origin, and the phase would
  stall or run backwards.

Both are *local* statements. That is deliberate: they allow amplitude and
frequency to change in time (a drifting QPO is fine) while forbidding two
oscillations at the same moment.

> **Caveat.** These conditions make a good phase *plausible*, not guaranteed.
> "Amplitude and phase vary slowly relative to the carrier" is the usual
> heuristic. The exact condition is that $`u=a\,e^{i\varphi}`$ has no
> negative-frequency content; then the Hilbert transform returns
> $`a\sin\varphi`$ exactly ([Bedrosian, Section 3.2](bedrosian.md); see also
> [Nuttall](nuttall.md)). EMD is an empirical procedure with no theorem that
> every IMF meets it. This is why we test on data.

---

## 5. How sifting manufactures an IMF

### 5.1 The idea: separate by local time scale

Look at a signal near some instant. If it contains a fast oscillation riding on
a slow one, the **shortest** distance between neighbouring extrema belongs to the
fast one. EMD defines "the fastest oscillation here" as whatever lives at the
shortest extrema spacing, and defines "the rest" as a smooth background that the
fast wiggles ride on. The background is the **local mean**.

### 5.2 Estimating the local mean from envelopes

Suppose $`x=s(t)+A\cos\theta_f(t)`$ with $`s`$ slow and the fast tone oscillating
several times per cycle of $`s`$. The maxima of $`x`$ sit where the fast cosine is
$`+1`$, i.e. at $`s+A`$. The minima sit at $`s-A`$. Splines through them give

```math
e_{\text{up}}\approx s+A,\qquad e_{\text{low}}\approx s-A,\qquad
m=\tfrac12(e_{\text{up}}+e_{\text{low}})\approx s .
```

So **the mean of the two envelopes recovers the slow background**, and

```math
h=x-m\approx A\cos\theta_f
```

is the fast component. No filter, no cutoff frequency, no window. The extrema
spacing alone decided what counted as fast. The demo shows it (Exp 2):

![Sifting steps](figures/fig2_sifting_steps.png)

### 5.3 Why we repeat it

The approximation above is imperfect. The envelopes follow the extrema, which
are shifted by the slow tone's slope, and splines overshoot. After one pass some
slow content remains and the result still has riding waves.

Measured on the Exp 2 signal, the ratio $`\sum m^2/\sum h^2`$ per sift is:

| sift | 1 | 2 | 3 | 4–7 |
|---|---|---|---|---|
| $`\sum m^2/\sum h^2`$ | 0.683 | 0.0004 | ~0 | ~0 |

After sift 1 the extrema have moved to where they should be, the new envelopes
are nearly symmetric, and sift 2 removes almost nothing. Sifting is a
fixed-point iteration $`h\leftarrow h-m(h)`$ aimed at a signal whose local mean is
zero, which is exactly IMF condition 2. No convergence theorem exists for it; it
is observed to converge in practice, as in this table.

### 5.4 Why we must stop

Sifting forever drives *every* envelope to be symmetric, including those of a
real amplitude modulation. A signal with genuine slow AM would be flattened to
constant amplitude, destroying information. The SD stopping criterion
$`\sum m^2/\sum h^2<\varepsilon`$ (default 0.05 here; MATLAB's default is looser
at 0.2) trades the two off. This knob changes results, so record it whenever you
publish an analysis.

### 5.5 Peeling

After extracting IMF1, subtract it and repeat on the remainder. Each successive
IMF has a longer typical extrema spacing, so IMFs come out **fast to slow**. The
final remainder is the **residue**: a trend with at most two extrema, too few to build an upper and a lower envelope.

---

## 6. Why this behaves like a frequency separator

### 6.1 A dyadic filter bank

EMD has no cutoff frequencies, yet on broadband noise it acts like a bank of
band-pass filters, each roughly one octave below the last (Flandrin et al.,
Wu & Huang). Exp 3 decomposes white noise (6 runs, 4096 samples):

![Dyadic filter bank](figures/fig3_dyadic_filterbank.png)

| IMF | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| spectral centroid (cycles/sample) | 0.317 | 0.114 | 0.049 | 0.020 | 0.0091 | 0.0038 | 0.0016 |

Successive ratios are 0.36–0.45, i.e. each IMF sits at roughly **2.2–2.8× lower
frequency**. The literature quotes about one octave; the centroid is a biased
summary of a broad band, so treat the exact ratio as approximate. The point is
that bands are *wide* and *overlapping*, not sharp.

### 6.2 The resolution limit: when are two tones separated?

Not always. Exp 4 mixes a fast tone (frequency 1, amplitude 1) with a slow tone
(frequency $`f`$, amplitude $`a`$), runs EMD, and checks whether IMF1 equals the fast
tone, over the middle 60 % of the record at 20 samples per fast cycle. Because
the IMFs and residue sum to the signal, IMF1 minus the fast tone equals the slow
tone minus the rest of the decomposition, so one RMS error measures both. The
test requires that error to be below 0.2 times the RMS of the *smaller* tone,
$`0.2\min(1,a)/\sqrt2`$. An absolute threshold would not do: an IMF1 that is the
whole, unseparated signal has error $`a/\sqrt2`$, which is below 0.2 for every
$`a\le0.25`$.

![Resolution map](figures/fig4_resolution_map.png)

```
 f      : 0.30 0.35 0.40 0.45 0.50 0.55 0.60 0.65 0.70 0.75 0.80 0.85 0.90 0.95
 a= 0.10:  ok   ok   ok   --   --   --   --   --   --   --   --   --   --   --
 a= 0.25:  ok   ok   ok   --   --   --   --   --   --   --   --   --   --   --
 a= 0.40:  ok   ok   ok   ok   --   --   --   --   --   --   --   --   --   --
 a= 1.00:  ok   ok   ok   ok   --   --   --   --   --   --   --   --   --   --
 a= 2.51:  ok   ok   ok   ok   --   --   --   --   --   --   --   --   --   --
 a= 6.31:  ok   --   --   --   --   --   --   --   --   --   --   --   --   --
 a=10.00:  --   --   --   --   --   --   --   --   --   --   --   --   --   --
```

(Subset of rows; full table is printed by the script.) Reading it:

* **Frequencies must be well apart.** For comparable amplitudes ($`a\approx1`$)
  separation works for $`f\le0.45`$ and fails from 0.50 up. Two tones closer
  than about an octave **cannot be separated by EMD**; they come out as one
  amplitude-modulated IMF. Rilling & Flandrin (2008, Fig. 3) report a critical
  frequency ratio $`f_c\approx0.67`$ (with $`n=10`$ sifting iterations) above
  which the tones cannot be separated whatever the amplitude ratio. The stricter
  stopping threshold here and error criterion give a more conservative boundary,
  which again shows the limit depends on algorithm settings.
* **A dominant slow tone defeats it.** If the slow tone is large enough
  ($`a`$ = slow/fast amplitude ratio; Rilling & Flandrin's transition lies between
  the curves $`af=1`$ and $`af^2=1`$, the red dashed line being one of them), the sum no longer has extra extrema
  from the fast tone at every slow phase, so the fast tone is not "visible" to
  the extrema-based envelopes and the sum is itself one IMF. This is exactly why
  the infinite-loop bug fixed alongside this tutorial appeared at $`f=0.5,a\ge2.5`$.
* **A small slow tone does not move the limit up.** For $`a\le0.25`$ the tones
  separate up to $`f=0.40`$ and fail from 0.45, about where they fail for
  $`a\approx1`$; below $`a\approx2.5`$ the boundary is set by the frequency ratio,
  in line with Rilling & Flandrin. (With the absolute criterion these rows would
  look "ok" at every $`f`$, only because the unseparated slow tone is small.)

**Practical consequence for your data:** EMD resolves components whose
characteristic frequencies differ by roughly a factor of two or more. Two
nearby QPO peaks will merge into one IMF.

---

## 7. What IF gives you that Fourier cannot: intra-wave modulation

Take a signal whose frequency swings *within* each cycle (Exp 5):

```math
x=\cos\!\bigl(2\pi t+0.4\sin 2\pi t\bigr),\qquad
f(t)=1+0.4\cos 2\pi t .
```

![Intra-wave modulation](figures/fig5_intrawave.png)

* Fourier: a spread of harmonics (9 bins above 2 % of the peak) that you must
  interpret jointly.
* Hilbert: one smooth curve; max error against the theoretical
  $`1+0.4\cos 2\pi t`$ is **0.045 Hz**.

For an asymmetric pulse profile, a non-sinusoidal limit cycle, or a QPO whose
waveform is not a pure sinusoid, the IF curve exposes the *shape* of the
oscillation as frequency variation inside the cycle.

**What it does not do: beat the uncertainty principle.** The principle bounds
the time-frequency spread of an energy distribution and how well a frequency can be
estimated from a finite or noisy record. It does not bound the IF of a clean
monocomponent signal, which is why the within-cycle modulation above is recovered.
With noise, a short record, or several components, the limits come back: the IF
estimate has to average over samples, and close components cannot be separated. HHT does not escape the principle; it
changes what you pay: no fixed window length and no fixed basis.

---

## 8. The complete chain

```
x(t) --EMD (sifting)--> IMF_1 ... IMF_K + residue
                         |
        Hilbert (analytic signal) on each IMF
                         |
          a_k(t), theta_k(t) -> f_k(t) = (1/2pi) d theta_k / dt
                         |
     Hilbert spectrum H(f,t) = sum_k a_k(t)^2 at f = f_k(t)
     Marginal spectrum h(f) = integral H(f,t) dt
```

Status in this repository: `emd()`, `analytic_signal()`, `hilbert()` and
`instantaneous_frequency()`, `hilbert_spectrum()` and `marginal_spectrum()` are
implemented and tested. Instantaneous frequency and the Hilbert spectrum have
their own tutorials: [instantaneous_frequency.md](instantaneous_frequency.md),
[hilbert_spectrum.md](hilbert_spectrum.md).

---

## 9. Where it breaks (read this before trusting a result)

1. **Mode mixing.** One IMF holds oscillations of very different scale, or one
   scale is split across IMFs. Intermittency, noise and closely spaced
   components all trigger it. EEMD and CEEMDAN average over noise-perturbed
   copies to mitigate it, at a large compute cost (bad for real time).
2. **End effect.** Extrema near the boundaries are unknown, so envelopes there
   are guesses (we mirror-extend). The first and last few cycles of every IMF are
   unreliable; the demo scripts always discard them before measuring.
3. **Noise.** Exp 6 is a **negative result**, kept on purpose: an 8 mHz tone
   drifting between 6.5 and 9.5 mHz, plus white noise at half its amplitude,
   sampled at 1 sample/s.

   ![Drifting tone in noise](figures/fig6_drifting_tone.png)

   Plain EMD gave IMF medians of 302, 131, 53, 12.2, 6.7, 3.1, 1.3 mHz. The tone
   lies *between* IMF4 and IMF5 because the bands are wide and the tone is
   split across them. The best IMF's IF correlated only **0.15** with the true
   $`f(t)`$. EMD finds *a* decomposition, not *the* physical one; it has no
   noise model.
4. **Count (Poisson) data and gaps.** X-ray light curves are Poisson noise on a
   rate, not additive Gaussian noise, and have good-time-interval gaps.
   `emd(x, t=...)` accepts uneven times, but gaps break the local-scale
   assumption. Binning choice and gap handling must be justified.
5. **No uncertainty estimate.** An IF curve has no error bar. Significance has
   to come from simulations: decompose many noise realisations with the same
   settings and compare (Wu & Huang's white-noise energy-spread test is the
   standard way).
6. **Settings change answers.** The SD threshold, the extrema rule, the end
   treatment and the spline type all alter the IMFs. Report them.

Implication for QPO work: use EMD/IF to *discover* structure and track drift,
then back it with an independent check (a sliding-window periodogram, Lomb–Scargle
or wavelet spectrum) and with noise simulations.

---

## 10. Exercises (each is a few lines with the code here)

1. Change `sd_threshold` to 0.2 and to 0.005 in Exp 2. How many sifts are used?
   Exp 2's tones have constant amplitude, so also take a 20 s record of
   $`(1+0.8\cos 2\pi f_m t)\cos 2\pi 8t`$ with $`f_m=0.2`$ and 2 Hz, and compare
   thresholds 0.2, 0.005 and 0 (with `max_sifts` 1000). Which amplitude modulation survives?
2. In Exp 1, set the slow amplitude to 0.2 and re-measure how many raw-IF
   samples are negative. Compare to the formula
   $`\omega\approx\omega_2+r(\omega_1-\omega_2)\cos\Delta`$. Why does it change
   sign behaviour when $`r`$ crosses 1?
3. Reproduce Exp 4 at 8 and at 50 samples per fast cycle. Does the boundary
   move? (Hint: compare the three maps cell by cell.)
4. In Exp 6, low-pass smooth the data first and rerun. Does the correlation
   improve? What have you assumed about the signal by doing so?
5. Compute the Hilbert spectrum for Exp 6's best IMF and describe what a
   reader would wrongly conclude if they ignored Section 9.

---

## 11. Solutions

All numbers below were produced by running the snippets shown, with the same
signals, seeds and interior windows as the demo script. `emd`, `instantaneous_frequency`,
`hilbert_spectrum` and `marginal_spectrum` come from `hht`.

### Exercise 1

*Interpretation.* Exp 2 is $`x=\cos 2\pi 8t+1.5\cos 2\pi t`$ (100 samples/s, 4 s).
Both tones have constant amplitude, so Exp 2 has no amplitude modulation to
"survive". The exercise text above was amended to add a modulated tone.

*Sift counts (IMF1).* Both `sd_threshold=0.2` and `sd_threshold=0.005` stop IMF1
after **2 sifts** (the full `n_sifts` list is `[2, 1, 2]`, one entry per IMF).
The reason is the SD sequence of Section 5.3: 0.683 after sift 1, then
0.0004 after sift 2. The first value is above both thresholds, the second below
both, so every threshold between 0.0004 and 0.683 gives the same answer. Only a
threshold below 0.0004 changes anything (`1e-4` gives 3 sifts, `1e-6` gives 5),
and the resulting IMF1 barely moves (RMS distance to the true 8 Hz tone 0.009,
then 0.010, then 0.011).

*Amplitude modulation.* Take a 20 s record of a modulated fast tone only,
$`x=(1+0.8\cos 2\pi f_m t)\cos 2\pi 8t`$, true envelope between 0.2 and 1.8:

```python
fs = 100.0; t = np.arange(0, 20, 1 / fs)
x = (1 + 0.8 * np.cos(2 * np.pi * fm * t)) * np.cos(2 * np.pi * 8 * t)
for sd, ms in [(0.2, 100), (0.005, 100), (0.0, 100), (0.0, 1000)]:
    r = emd(x, t=t, sd_threshold=sd, max_sifts=ms)
    a = instantaneous_frequency(r.imfs[0], fs=fs).amplitude[200:-200]
    print(sd, ms, r.n_sifts[0], a.min().round(3), a.max().round(3), a.std().round(3))
```

| $`f_m`$ | threshold, max sifts | sifts (IMF1) | envelope min..max | std |
|---|---|---|---|---|
| 0.2 Hz | 0.2 or 0.005, 100 | 1 | 0.199..1.812 | 0.577 |
| 0.2 Hz | 0, 1000 | 1000 | 0.198..1.826 | 0.577 |
| 2 Hz | 0.2 or 0.005, 100 | 1 | 0.199..1.788 | 0.557 |
| 2 Hz | 0, 100 | 100 | 0.856..1.253 | 0.128 |
| 2 Hz | 0, 1000 | 1000 | 1.049..1.125 | 0.014 |

At the usual thresholds (0.2 down to 0.005) the modulation survives intact for
both modulation rates. Over-sifting (threshold 0, hundreds of sifts) flattens
the **faster** modulation (2 Hz, a quarter of the carrier frequency) to an almost
constant amplitude, while the 0.2 Hz modulation survives even 1000 sifts. So the
Section 5.4 warning is real, but it concerns modulation that is not slow
compared with the carrier, and it needs a very small threshold to show up.

### Exercise 2

*Interpretation.* "Samples" means interior samples (1 s trimmed at each end),
as in the table of Section 3.

*Measurement.* With the slow amplitude $`a_2=0.2`$ (so $`r=a_1/a_2=5`$) the raw
IF has **0 negative samples** (against 248 for $`a_2=2`$). It ranges from 8.54 to
12.04 Hz, median 9.72 Hz, mean 10.00 Hz: the signal now looks like a 10 Hz tone
with a mild ripple, and the 1 Hz component is invisible to the IF.

*Derivation of the exact IF.* Write $`z=a_1e^{i\theta_1}+a_2e^{i\theta_2}`$ and
$`\Delta=\theta_1-\theta_2`$. Use $`\omega=\mathrm{Im}(\dot z\,\bar z)/|z|^2`$. With
$`\dot z=i(\omega_1a_1e^{i\theta_1}+\omega_2a_2e^{i\theta_2})`$,

```math
\dot z\,\bar z=i\bigl[\omega_1a_1^2+\omega_2a_2^2+a_1a_2e^{i\Delta}\omega_1+a_1a_2e^{-i\Delta}\omega_2\bigr],
```

and taking the imaginary part of $`i[\cdots]`$, i.e. the real part of the bracket,

```math
\omega(t)=\frac{a_1^2\omega_1+a_2^2\omega_2+a_1a_2(\omega_1+\omega_2)\cos\Delta}
{a_1^2+a_2^2+2a_1a_2\cos\Delta}.
```

The extremes are at $`\cos\Delta=\pm1`$:

```math
\frac{a_1\omega_1+a_2\omega_2}{a_1+a_2}\ \ (\cos\Delta=+1),\qquad
\frac{a_1\omega_1-a_2\omega_2}{a_1-a_2}\ \ (\cos\Delta=-1).
```

For $`a_2=2`$ these are 4 Hz and $`(10-2)/(1-2)=-8`$ Hz (the exact range quoted in
Section 3). For $`a_2=0.2`$ they are 8.5 Hz and $`(10-0.2)/0.8=12.25`$ Hz,
matching the measured 8.54..12.04 Hz (the central-difference estimator again
underestimates the sharp excursion).

*The first-order formula.* It was derived for $`r<1`$. For $`r=5`$ it does not
apply as written; swap the roles of the two tones. Then
$`z=a_1e^{i\theta_1}(1+r^{-1}e^{-i\Delta})`$ with $`r^{-1}=0.2<1`$, so
$`\theta\approx\theta_1-r^{-1}\sin\Delta`$ and

```math
\omega\approx\omega_1-r^{-1}(\omega_1-\omega_2)\cos\Delta .
```

In Hz this is $`10-1.8\cos\Delta`$, range 8.2 to 11.8 Hz, no negative sample: the
same sign as the measurement, and a rough size match (the exact range is 8.5 to
12.25 Hz). For comparison, at $`r=0.5`$ the original formula gives a range of
$`-3.5`$ to $`5.5`$ Hz and 344 negative samples, against 232 for the exact IF and
248 measured.

*Why $`r=1`$ is the transition.* The curve $`1+re^{i\Delta}`$ is a circle of
radius $`r`$ centred at 1. For $`r<1`$ it stays to the right of the origin, so
the net phase gain over one cycle of $`\Delta`$ is zero and the mean IF is the slow
$`\omega_2`$; the ripple $`r(\omega_1-\omega_2)`$ can exceed $`\omega_2`$ and push
the IF negative. For $`r>1`$ the circle encloses the origin, $`z`$ gains an extra
$`2\pi`$ per cycle of $`\Delta`$, the mean IF switches to the fast $`\omega_1`$, and the
swing $`\omega_1\mp r^{-1}(\omega_1-\omega_2)`$ is smaller than $`\omega_1`$, so the IF
stays positive. At $`r=1`$ the circle passes through the origin: $`z=0`$ at
$`\Delta=\pi`$, the phase jumps by $`\pi`$ and the IF is unbounded (measured range
$`-19.6`$ to $`30.5`$ Hz, 142 negative samples). Note also that the sign condition for
$`a_2>a_1`$ is $`a_2\omega_2<a_1\omega_1`$, i.e. $`a_2<10`$ here: $`a_2=5`$ and
$`a_2=9`$ give 216 and 72 negative samples, $`a_2=11`$ and $`a_2=20`$ give none.

### Exercise 3

*Interpretation.* Keep 40 fast cycles (so the record has 320, 800 and 2000
samples) and the same slow phase, error criterion and middle 60 % window as the
demo.

```python
def exp4(spc, cycles=40):
    n = cycles * spc; t = np.arange(n) / spc
    core = slice(int(0.2 * n), int(0.8 * n))
    ok = np.zeros((11, 14), bool)
    for j, f in enumerate(np.round(np.linspace(0.30, 0.95, 14), 3)):
        for i, a in enumerate(np.logspace(-1, 1, 11)):
            fast = np.cos(2 * np.pi * t)
            r = emd(fast + a * np.cos(2 * np.pi * f * t + 0.7), t=t)
            err = np.sqrt(np.mean((r.imfs[0][core] - fast[core]) ** 2))
            ok[i, j] = err < 0.2 * min(1.0, a) / np.sqrt(2)
    return ok
```

Result: **the boundary moves by at most one grid step.** The number of
successful cells out of 154 is 30 at 8 samples per cycle, 31 at 20 and 30 at 50.
The 50 map differs from the 20 map in one cell ($`a=2.51`$, $`f=0.45`$, which fails
at 50); the 8 map differs in three ($`a=1`$, $`f=0.50`$ succeeds at 8;
$`a=2.51`$, $`f=0.45`$ and $`a=6.31`$, $`f=0.30`$ fail at 8). All of them are cells
next to the boundary. For $`a=0.4`$ the tones separate up to $`f=0.45`$ and fail
from 0.50 at all three sampling rates; for $`a=1`$ the limit is 0.45 / 0.50 at 20
and 50 samples per cycle; for $`a=2.51`$ it is 0.45 / 0.50 at 20 and 0.40 / 0.45
at 8 and 50.

So the hint in the original exercise was misleading: the separation limit is a
property of the continuous waveform (where the extrema of the sum lie), not of
the sampling, as long as there are enough samples to locate the extrema (8 per
fast cycle already is). The text above was amended accordingly.

### Exercise 4

*Interpretation.* Same signal and seed as Exp 6, same IMF choice rule (IMF with
median IF closest to 8 mHz), same interior window (200 samples trimmed). The
baseline reproduces the tutorial: 7 IMFs, IMF5 chosen, correlation 0.15.

```python
def lowpass(sig, fc):                      # ideal FFT low-pass, fs = 1 Hz
    X = np.fft.rfft(sig); fr = np.fft.rfftfreq(sig.size)
    X[fr > fc] = 0
    return np.fft.irfft(X, sig.size)
x_s = lowpass(x, 0.015)                    # then repeat Exp 6 on x_s
```

| pre-filter | IMFs | chosen IMF | corr(IF, true $`f`$) | RMS error (mHz) |
|---|---|---|---|---|
| none | 7 | IMF5 | 0.15 | 3.40 |
| FFT low-pass 50 mHz | 4 | IMF2 | 0.76 | 1.02 |
| FFT low-pass 30 mHz | 4 | IMF1 | $`-0.26`$ | 9.51 |
| FFT low-pass 20 mHz | 3 | IMF1 | 0.85 | 0.74 |
| FFT low-pass 15 mHz | 2 | IMF1 | 0.98 | 0.24 |
| FFT low-pass 12 mHz | 3 | IMF1 | 0.99 | 0.18 |
| moving average, 5 samples | 7 | IMF4 | 0.23 | 4.89 |
| moving average, 11 samples | 6 | IMF4 | 0.21 | 2.15 |
| moving average, 21 samples | 6 | IMF3 | $`-0.04`$ | 10.63 |

Yes, it can improve dramatically (0.15 to 0.98 at a 15 mHz cut-off; the
noise-free tone gives 1.00), but only under conditions that are easy to miss:

* The improvement is **not monotonic** in the cut-off. At 30 mHz the correlation
  is $`-0.26`$, worse than no filtering. The result depends on a free parameter
  chosen by the analyst.
* Weak smoothing (moving averages) does not help; the correlations stay between
  $`-0.04`$ and 0.23.
* The good results require a cut-off just above the tone (about 12 to 15 mHz,
  against a tone that moves between 6.5 and 9.5 mHz). That is the assumption you
  made: **you already know the signal band, that nothing of interest lies above
  it, and that the noise power above the cut-off is not part of the signal.** A
  band-pass for 5 to 12 mHz gives 0.99 as well, which suggests the filter, not EMD,
  is doing most of the work. A genuine second oscillation above the cut-off would be
  deleted silently, and the quoted correlation is then a statement about the
  chosen filter as much as about EMD.

### Exercise 5

*Interpretation.* The "best IMF" is the one chosen in Exp 6: IMF5.

```python
imf = res.imfs[4]
hs = hilbert_spectrum(imf, fs=1.0, n_freq=100, fmin=0.0, fmax=0.05, trim=200)
m = marginal_spectrum(hs)
print(1e3 * hs.freq[np.argmax(m)])         # marginal peak, mHz
```

What the spectrum shows (interior samples):

* The marginal spectrum has a single sharp peak at **6.75 mHz**, and the
  weighted mean IF is 6.5 mHz. The true tone averages 8 mHz.
* The IF of IMF5 has 5 %, 50 % and 95 % percentiles of 3.7, 6.7 and 9.5 mHz; only
  54 % of the samples (and 53 % of the marginal weight) fall inside the true
  6.5 to 9.5 mHz range. The IF correlation with the true $`f(t)`$ is 0.15.
* The amplitude falls as low as 0.02 (the tone has amplitude 1; median
  0.89), so the ridge fades in and out.
* The ridge jumps between about 4 and 7 mHz from one stretch of the record to
  the next, instead of following the smooth 6.5 to 9.5 mHz sinusoid.

A reader who ignores Section 9 would conclude that there is a **QPO near
6.7 mHz** that **wanders irregularly between about 4 and 9 mHz and comes and
goes in strength**, supported by a clean-looking peak in the marginal spectrum.
All of it is wrong in detail. The real signal is an 8 mHz tone drifting smoothly
by $`\pm1.5`$ mHz; the "peak" sits 1.3 mHz too low because the tone is split across
IMF4 and IMF5; the irregular wandering and the amplitude dropouts are noise and
mode mixing; and no error bar, no significance test and no end-effect warning
accompanies the picture (points 1, 2, 3, 5 of Section 9).

---

## 12. References

* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* P. Flandrin, G. Rilling, P. Gonçalves, "Empirical mode decomposition as a filter bank," *IEEE Signal Process. Lett.* **11**(2), 112–114 (2004). doi:10.1109/LSP.2003.821662
* Z. Wu, N. E. Huang, "A study of the characteristics of white noise using the empirical mode decomposition method," *Proc. R. Soc. Lond. A* **460**, 1597–1611 (2004). doi:10.1098/rspa.2003.1221
* G. Rilling, P. Flandrin, "One or two frequencies? The empirical mode decomposition answers," *IEEE Trans. Signal Process.* **56**(1), 85–95 (2008). doi:10.1109/TSP.2007.906771
* Z. Wu, N. E. Huang, "Ensemble empirical mode decomposition: a noise-assisted data analysis method," *Adv. Adapt. Data Anal.* **1**(1), 1–41 (2009). doi:10.1142/S1793536909000047
* M. E. Torres, M. A. Colominas, G. Schlotthauer, P. Flandrin, "A complete ensemble empirical mode decomposition with adaptive noise," *Proc. IEEE ICASSP 2011*, Prague, 4144–4147. doi:10.1109/ICASSP.2011.5947265
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308 (an earlier RAND memorandum RM-3439, 1962, covers the same result)
