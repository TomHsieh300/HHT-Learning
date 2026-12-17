# The History of the Hilbert Spectrum: From Time-Frequency Distributions to Energy-Frequency-Time Maps

*A reading guide to where the Hilbert spectrum came from, what it was meant to
replace, and how it has been extended. Companion to
[hht_history.md](hht_history.md) (the history of the whole method) and
[hilbert_spectrum.md](hilbert_spectrum.md) (how the spectrum is computed and
tested in this repository). 中文版：
[hilbert_spectrum_history.zh-TW.md](hilbert_spectrum_history.zh-TW.md).*

---

## 1. Scope: one picture, not the whole method

[hht_history.md](hht_history.md) follows the whole Hilbert–Huang transform:
analytic signals, EMD, its algorithms, noise-assisted variants and rivals. This
guide follows a single output of that pipeline, the **Hilbert spectrum**, the
map of energy (or amplitude) against frequency and time. The questions are:

* what problem the map was supposed to solve, and against which earlier tools it
  was compared;
* how the original authors defined it and what they said it means;
* how the first applications (water waves) used it;
* what later work added, and what it left open;
* where this repository's `hilbert_spectrum` and `marginal_spectrum` sit.

Everything below is paraphrased from the papers listed in section 9. Where the
papers are silent, the guide says so rather than filling the gap.

---

## 2. The problem: energy that does not stay where the physics is

### 2.1 The Fourier picture of a deformed wave

Huang, Shen and Long (1999) open their review by contrasting two traditional
views of nonlinear mechanics. In the first, perturbation analysis reduces a
nonlinear equation to a sum of linear ones, so a wave becomes a fundamental
oscillation plus bounded harmonics. They give two objections: the approach works
only for weak nonlinearity, and the solution it produces has little physical
meaning, because the solution of a nonlinear equation should not be a collection of
solutions of linear ones. The second view, Poincaré's, describes the dynamics by
mappings in phase space and says little about the motion between the cuts.

For water waves the objection becomes concrete. Waves of different frequency
travel at different speeds, so each Fourier component would have to be classed as
a free wave (obeying the dispersion relation) or a bound harmonic (not obeying
it) before one could say how it propagates. Their conclusion is that the
harmonics are a mathematical device for representing a deformed waveform, not a
description of a physical wave train.

Huang et al. (2009) make the same argument from the standpoint of
instantaneous frequency. A nonlinear oscillator such as the Duffing equation has
a spring constant that depends on position, so its frequency changes within a
single cycle. They call this *intrawave frequency modulation* and propose it as
the physical description of waveform distortion, with Fourier harmonics as the
mathematical artefact that compensates for not allowing the frequency to move.
([hilbert_spectrum.md](hilbert_spectrum.md), section 7, tests this contrast on a
single IMF; [huang_instantaneous_frequency.md](huang_instantaneous_frequency.md)
summarises the 2009 paper.)

### 2.2 What the earlier time-frequency tools were said to lack

The two Huang papers give a consistent account of the tools that came before the
Hilbert spectrum. This is their account, not a neutral survey.

* **Fourier analysis.** Frequency and amplitude are constants over the whole
  record, so the spectrum is physically meaningful only for linear, stationary
  data (Huang et al. 2009).
* **Short-time (windowed) Fourier analysis.** Cutting the record into short
  pieces lets the frequency vary globally, but the uncertainty principle limits
  how fast the frequency may change within a window (Huang et al. 2009). The
  paper cites an opinion by Gröchenig that the uncertainty principle makes the
  notion of an instantaneous frequency impossible, and answers that the principle
  binds integral transforms, so a frequency obtained by differentiating a phase
  is not bound by it.
* **Wavelet analysis.** Both papers treat the wavelet spectrum as the strongest
  competitor. The 1999 review states that wavelets improve time resolution over
  the Fourier method but give a uniformly poor frequency resolution, and shows two
  simple test signals (a sine wave that changes frequency, and a damped
  oscillation) on which the Hilbert representation is sharper in both time and
  frequency. The 2009 paper adds that a wavelet needs many waves to have fine
  frequency resolution, so it stays tied to harmonics for nonlinear data.
* **The Wigner–Ville distribution.** Huang et al. (2009) write it as a
  Fourier-type transform of a product of the signal with a shifted copy of itself,
  cite Cohen's book for it, and note that its time marginal is the Fourier power
  spectrum, so it inherits Fourier's shortcomings. Taking its first moment gives
  one mean frequency per instant, which they find unreasonable for a signal with
  several simultaneous components (their example is an orchestra).
* **Instantaneous frequency from the analytic signal.** The Hilbert transform
  route (Gabor, Ville; see [hht_history.md](hht_history.md), section 2) gives a
  frequency that changes from point to point, but the 1999 review says it had been
  limited to narrow-band or "monocomponent" data and, in vibration and
  damage-detection work, to signals symmetric about zero. For general data it
  needs a decomposition first.

This guide does not cover the original Wigner (1932) paper, Cohen's general
class of distributions, or the Gabor window itself in detail, because the sources
read for it cite them only in passing. Flandrin's own pages (the code page for
EMD, in particular) carry no material on these distributions. A reader who wants
the standard treatment of those tools should go to Cohen's book (listed in
section 9).

### 2.3 What was claimed to be missing

From that critique, the target of the new representation can be stated in one
sentence: a map in which frequency is a function of time, amplitude is a function
of time, neither is spread by a window, and a waveform deformation is shown as a
moving frequency instead of as fixed harmonics. The ingredient the earlier
instantaneous-frequency work lacked was a way to hand the analytic signal
something it could use, one oscillation at a time. That is what EMD was for
([imf.md](imf.md)); the Hilbert spectrum is what one draws once it has been done.

---

## 3. The definition (1998-1999)

### 3.1 From IMFs to a map

The 1998 paper introduced EMD together with the Hilbert spectrum. The 1999 review
restates the construction in two steps. First, decompose the data into IMFs, so
that each component has a meaningful instantaneous frequency. Second, apply the
Hilbert transform to each IMF and display the result as a time-frequency-energy
distribution. In the review's words, time localisation is preserved, and the
frequency and energy defined through the Hilbert transform carry meaning at every
point.

After the decomposition, the data are written as the real part of a sum over
IMFs, each with its own amplitude $`a_j(t)`$ and frequency $`\omega_j(t)`$, and the
review contrasts this with the Fourier expansion, in which both are constants:

```math
x(t)=\mathrm{Re}\sum_{j=1}^{n}a_j(t)\,e^{\,i\int\omega_j(t)\,dt}
\quad\text{versus}\quad
x(t)=\mathrm{Re}\sum_{j=1}^{\infty}a_j\,e^{\,i\omega_j t}.
```

They leave the final residue out of the sum on purpose: a monotone trend can carry
overwhelming energy and hide weaker oscillations, though they allow it to be
included when physical considerations justify it.

Because each frequency is now a curve in the time-frequency plane, and each
amplitude is a function of time, the energy representation is a curve in
frequency-energy-time space. The authors call this distribution of amplitude over
frequency and time the **Hilbert amplitude spectrum**, written $`H(\omega,t)`$,
or simply the Hilbert spectrum, and say that squared amplitude may be used in
its place to give the **Hilbert energy spectrum**. This is the origin of the
amplitude-versus-energy convention that `hilbert_spectrum` exposes as `power`
([hilbert_spectrum.md](hilbert_spectrum.md), section 4).

### 3.2 Skeleton or smoothed

The review describes several presentations: colour or contour maps, with or
without smoothing. It prefers the *skeleton* form, in which the spectrum is drawn
only along the frequency curves of the IMFs, because it is more quantitative than
a wavelet contour map with its smoothed energy and rich set of higher harmonics.
It mentions an earlier attempt to extract a wavelet skeleton from local maxima of
the coefficients, which it says is hampered by the harmonics. The practical
reading is that the map is a set of ridges, and any smoothing is a display choice.
The binning in this repository's `hilbert_spectrum` is that smoothing.

### 3.3 The marginal spectrum

Integrating the Hilbert spectrum over time gives the marginal spectrum:

```math
h(\omega)=\int_0^{T}H(\omega,t)\,dt .
```

The review describes it as the cumulated amplitude (or energy) at each frequency
over the whole record, in a probabilistic sense. It insists that the meaning
differs from the Fourier one: a Fourier component at frequency $`\omega`$ means
that a sinusoid persisted through the whole record, while energy in the marginal
spectrum means only that such a wave is more likely to have appeared locally,
with the exact time given by the full spectrum. The Hilbert spectrum is called a
weighted, non-normalised joint amplitude-frequency-time distribution, with the
local amplitude as weight. The authors also say that the marginal spectrum should
not be used alone for nonstationary data, because it is a projection and not the
substance of the frequency-energy-time distribution.

### 3.4 Degree of stationarity and instantaneous energy

Two derived quantities follow. The **degree of stationarity** measures how far the
energy at a frequency departs from being evenly spread over time:

```math
DS(\omega)=\frac1T\int_0^{T}\Bigl(1-\frac{H(\omega,t)}{h(\omega)/T}\Bigr)^{2}dt .
```

The review notes that this is close to the intermittency measure used in wavelet
analysis (Farge), and that a degree of statistical stationarity was also defined in
the 1998 paper. The **instantaneous energy** is the integral of the squared
spectrum over frequency at each time. Neither quantity is implemented in this
repository.

---

## 4. The first applications: water waves (1996 and 1999)

### 4.1 Frequency downshift (1996)

[hht_history.md](hht_history.md) lists the 1996 paper by Huang, Long and Shen as
an application. The 1999 review gives a good deal of detail about what it
did, and why the spectrum was needed for it. In laboratory wave trains the
dominant frequency shifts downward with distance, which conflicts with the
conservation equation for a stationary wave train. Earlier studies, the review
says, defined the downshift through the movement of the Fourier spectral peak.
The review shows with spectra of the same records at different lengths that the
apparent peak shift depends on the frequency resolution, and argues that the peak
is a poor measure for a change that is local and discrete.

The Hilbert alternative was to follow the phase. Total phase counted between
stations decreased by an integer multiple of $`2\pi`$, and the joint distribution
of phase and amplitude showed the change occurring in jumps. The review
summarises the picture as the fusion of $`n`$ waves into $`n-1`$, a missing crest
that occurs at a definite place in the record, not a smooth drift, and notes that
the slowly-varying-phase assumptions of the existing models do not fit it. The
point of the argument is that a local, discrete event needs a local frequency
representation.

### 4.2 The 1999 review

The 1999 Annual Review of Fluid Mechanics article, "A new view of nonlinear water
waves: the Hilbert spectrum", presents the spectrum at length to a fluid-dynamics
audience, together with the marginal spectrum and
the degree of stationarity. It runs through several cases:

* **Calibration on a model.** A wave with a frequency modulation inside each cycle
  is analysed three ways. The Hilbert spectrum shows a single frequency
  oscillating around the carrier, as classical wave theory would describe it,
  while the Fourier description is a fundamental and harmonics, and the wavelet
  description is again of poor frequency resolution. The authors conclude that most
  waveform deformations are better seen as intrawave frequency modulations.
* **Classic nonlinear systems.** For the Duffing equation the Hilbert spectrum
  shows an oscillating intrinsic frequency (between about 0.06 and 0.16 Hz in their
  run) in place of harmonics; for the Rössler equation in its period-doubling case
  it shows two time scales and no frequency above 3 Hz, while the Fourier
  spectrum's main peak is only a weighted mean.
* **Stokes waves.** On a laboratory record the Hilbert spectrum shows frequency
  modulation that is not symmetric about the crest, with a slight phase shift
  towards the wave front, in agreement with front-back asymmetry modelled earlier
  by Longuet-Higgins. Its marginal spectrum has no harmonics but shows
  sub-harmonics, which the authors read as an indicator of nonlinearity.
* **Random wind waves and turbulence.** On field wave data the Hilbert spectrum
  has almost no energy beyond 0.25 Hz where the Fourier spectrum has a power-law
  tail, which the authors read as harmonic contamination, and they argue that the
  spectrum gives a practical cut-off for statistical moments that diverge for
  Fourier tails. They apply it to wind-tunnel turbulence data as well, as a
  preliminary demonstration.

All of these are the authors' interpretations. The review makes no claim of
proof; its argument is that the physical reading of each case is more natural
with the Hilbert spectrum. [hilbert_spectrum.md](hilbert_spectrum.md), sections 7
and 12, tests how far this reading can be trusted for one waveform and finds that
it degrades once the phase modulation becomes strong enough to violate
Bedrosian's condition ([bedrosian.md](bedrosian.md)).

---

## 5. Instantaneous frequency in 2009: the foundations under the map

Huang et al. (2009), "On instantaneous frequency", is the paper that returns to
the foundation. Its place in the history of the spectrum is not a new spectrum but
a defence and a repair. It argues for the necessity of an instantaneous frequency
(section 2 above), reviews the analytic-signal route and its limits (Bedrosian,
Nuttall), and proposes a normalisation by spline envelopes followed by direct
quadrature or a normalised Hilbert transform. It also describes an AM-FM
separation in which the amplitude part could be given its own analysis, a point
that matters for section 6. The paper's content, and numerical checks of its
claims, are in [huang_instantaneous_frequency.md](huang_instantaneous_frequency.md).

For the spectrum this changes the input, not the definition. In the 1998-1999
form, the amplitude and frequency of each IMF come from the analytic signal. The
2009 paper offers the normalised and quadrature routes as alternatives for cases
where the analytic signal misbehaves (nonlinear waveforms, deep amplitude minima),
while this repository's `instantaneous_frequency` uses the analytic signal, a
choice the companion document discusses.

---

## 6. Holo-Hilbert spectral analysis (2016)

Huang et al. (2016), "On Holo-Hilbert spectral analysis" (*Phil. Trans. R.
Soc. A* **374**, 20150206, open access), is the main published extension of the Hilbert spectrum.

**The stated limitation.** The authors argue that Fourier, wavelet and Hilbert
spectra are all built on additive expansions. Fourier analysis, they say, has
physical meaning only for linear stationary processes. The wavelet and Hilbert
spectra allow time-varying frequency, but amplitude variation is left as a
function of time, and amplitude and frequency modulation *between* modes is
ignored. Multiplicative interactions, they argue, cannot be represented by
additive expansions, and that a Hilbert representation should be viewed as an incomplete spectral transform.

**What changes.** The Hilbert spectrum is the first layer. In the new method the
amplitude function of each IMF is itself decomposed by EMD, giving a second set of
components whose frequencies are *amplitude-modulation frequencies*. Each layer
adds one axis, so the representation has the carrier frequency, one or more
amplitude-modulation frequencies and time, with the marginal form, integrated
over time, depending on frequencies only. The authors describe a one-layer
version as a four-dimensional representation and say that for stationary
processes it reduces to three. The procedure repeats until the amplitude functions
show no cyclic features. They also describe a frequency-modulation counterpart,
a combined AM-FM spectrum, an inter-mode linearity index and a degree of
inter-mode nonlinearity. They note that the carrier frequency is always larger than
the amplitude-modulation frequency, so only half of the plane is occupied.

**Examples in the paper.** A sine wave combined with white noise, additively and
multiplicatively; length-of-day data, 1962 to 2012, from which they report
interpretations of multi-year and tidal cycles; and neuron population activity from
the mouse SCN, where a circadian modulation is seen in the
Hilbert spectrum.

**What to hold loosely.** The algorithm is described only schematically, and the
paper cites a pending patent for the implementation. The physical readings of the
examples are the authors' own, without error analysis or validation. This
repository does not implement the method. The practical consequence of the history
is the following distinction. The Hilbert spectrum of the 1998-1999 form shows an
amplitude that changes with time; it does not say which frequency of modulation
that amplitude contains.

---

## 7. Other threads (as far as the sources go)

* **Hilbert spectrum on top of a wavelet projection.** The 2009 paper notes that
  the Hilbert spectral representation built from a wavelet projection (Olhede and
  Walden) mitigates the wavelet's frequency-resolution problem, though it remains
  burdened by harmonics. This puts the spectrum's construction in a family
  wider than EMD: any decomposition into monocomponent pieces will do, and EMD is
  one.
* **Sharper maps from other routes.** Synchrosqueezing and sparse time-frequency
  representation ([hht_history.md](hht_history.md), section 6) pursue the same goal
  of a sharp time-frequency map with an adaptive decomposition and an explicit
  theory.
* **Comparisons with Wigner–Ville.** Beyond the criticism in the 2009 paper (a
  single mean frequency per instant, inherited Fourier limitations), none of the
  sources read for this guide presents a quantitative Hilbert-spectrum versus
  Wigner–Ville comparison, so none is reported here.

---

## 8. How this repository sits on the history

| History | Repository |
|---|---|
| IMFs plus the Hilbert transform give amplitude and frequency curves (1998) | `emd`, then `instantaneous_frequency` give $`a_k(t)`$ and $`f_k(t)`$ |
| Spectrum as amplitude or energy distribution over frequency and time (1999) | `hilbert_spectrum(..., power=2)` for energy, `power=1` for amplitude |
| Smoothed display of the ridges | the frequency and time bins of the returned grid, with density normalisation |
| Marginal spectrum $`h(\omega)`$ (1999) | `marginal_spectrum` |
| Leaving out the final residue | the IMFs are the input; the trend is not placed |
| End effects, unplaceable points | `trim` and the `dropped` fraction ([hilbert_spectrum.md](hilbert_spectrum.md), section 8) |
| Degree of stationarity, instantaneous energy | not implemented |
| Quadrature and normalised-Hilbert frequency (2009) | not implemented in the package; compared in [huang_instantaneous_frequency.md](huang_instantaneous_frequency.md) |
| Holo-Hilbert spectral analysis (2016) | not implemented |

The package takes a clear side on one question the history leaves open. The 1999
review draws a hard line against reading marginal spectra for nonstationary data,
and `marginal_spectrum` is documented in that spirit: it reports weight spent at a
frequency, not a power spectral density, and
[hilbert_spectrum.md](hilbert_spectrum.md), section 9, warns against fitting
Fourier-style parameters to it.

---

## 9. Timeline

| Year | Event |
|---|---|
| 1946 | Gabor: analytic signal, a route to amplitude and phase |
| 1948 | Ville: analytic signal for signal analysis |
| 1963 | Bedrosian's product theorem |
| 1992-93 | Boashash's review of instantaneous frequency; energy operators |
| 1996 | Huang, Long, Shen: frequency downshift, studied with the Hilbert view |
| 1998 | Huang et al.: EMD and the Hilbert spectrum |
| 1999 | Huang, Shen, Long: Hilbert spectrum, marginal spectrum, degree of stationarity, water waves |
| 2009 | Huang et al.: "On instantaneous frequency" (empirical AM-FM split, direct quadrature, normalised Hilbert transform) |
| 2016 | Huang et al.: Holo-Hilbert spectral analysis (amplitude-modulation frequency as extra dimensions) |

---

## 10. What the history tells a user

1. **The spectrum is a statement about the decomposition.** The map is only as
   good as the IMFs that feed it; every claim in the 1999 review about
   harmonics versus frequency modulation is conditional on that
   ([imf.md](imf.md)).
2. **Treat the water-wave readings as interpretations.** The authors argue that
   intrawave frequency modulation is the physical description of waveform
   distortion. It is a defensible reading, not a theorem, and it has a measurable
   range of validity ([hilbert_spectrum.md](hilbert_spectrum.md), exercise 5).
3. **Do not read the marginal spectrum as a Fourier spectrum.** Its own authors
   describe it as a likelihood of local occurrence, and caution against using it
   alone on nonstationary data.
4. **State the convention.** Amplitude or energy, bin sizes, trimming, whether a
   residue is included: the original papers leave these as presentation choices.
5. **Know what the map cannot show.** Amplitude varies with time on the map, but
   which frequencies that amplitude modulation contains is not shown; that was the
   motivation for the 2016 extension, which is not available here.
6. **Look for independent evidence.** The sources read for this guide report no
   error bars for the map, and its own authors rely on physical plausibility and
   comparison with other methods; compare against noise-only surrogates before
   claiming a feature.

---

## 11. References

* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* J. Ville, "Théorie et applications de la notion de signal analytique," *Câbles et Transmission* **2**, 61–74 (1948). English translation: RAND Corp. T-92 (1958).
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995).
* N. E. Huang, S. R. Long, Z. Shen, "The mechanism for frequency downshift in nonlinear wave evolution," *Adv. Appl. Mech.* **32** (1996).
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Shen, S. R. Long, "A new view of nonlinear water waves: the Hilbert spectrum," *Annu. Rev. Fluid Mech.* **31**, 417–457 (1999). doi:10.1146/annurev.fluid.31.1.417
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
* N. E. Huang et al., "On Holo-Hilbert spectral analysis," *Phil. Trans. R. Soc. A* **374**, 20150206 (2016). doi:10.1098/rsta.2015.0206
