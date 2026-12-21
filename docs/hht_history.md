# The History of the Hilbert–Huang Transform

*A reading guide to where each piece of HHT came from and why it exists.
中文版：[hht_history.zh-TW.md](hht_history.zh-TW.md).
The technical tutorials it points to are listed in the [README](../README.md).*

---

## 1. Why a history belongs in a technical tutorial

HHT is unusual: **it is defined by an algorithm, not by a theorem.** EMD is
"whatever the sifting procedure outputs", and most of what we know about it was
learned afterwards, by experiment, by people who ran it on noise and on two-tone
signals and asked what had come out. Each component of the method (the IMF
condition, the Hilbert spectrum, the stopping criterion, ensemble averaging) was
added to answer a specific earlier failure. Knowing the order makes the design
choices look less arbitrary, and tells you which claims in the literature are
proofs and which are observations.

---

## 2. Before HHT: analytic signals and instantaneous frequency

The mathematics HHT leans on is older than HHT by decades.

* **The Hilbert transform.** It arose from Hilbert's work on a problem posed by
  Riemann (sources date this to 1905 or 1912); the basic theory of the transform
  as a tool for functions on the line was developed mostly by Hardy (1920s,
  1930s) and Titchmarsh (1925–1930), not by Hilbert himself.
* **The analytic signal.** Gabor's "Theory of communication" (1946) introduced a
  complex signal whose imaginary part is the Hilbert transform of the data, and
  with it a way to define an amplitude and a phase for a real signal. Ville
  (1948) developed the same idea for signal analysis; a 1958 English translation
  by RAND made it widely available. See [hilbert_transform_basics.md](hilbert_transform_basics.md) and [analytic_signal.md](analytic_signal.md).
* **A product theorem.** Bedrosian (a 1962 RAND memorandum, published in
  *Proc. IEEE* in 1963) gave the precise condition under which the Hilbert
  transform of an amplitude-modulated carrier is the carrier with its phase
  shifted, which is what lets $`a(t)\,e^{i\varphi(t)}`$ be read as an amplitude
  and a phase. See [bedrosian.md](bedrosian.md).
* **A controversy.** Is the derivative of the analytic-signal phase a physically
  meaningful "instantaneous frequency"? Boashash's two-part review (1992)
  collected the definitions and the paradoxes (negative frequencies, frequency
  values outside the spectrum's range, the need for a narrow-band signal). Maragos,
  Kaiser and Quatieri (1993) proposed an energy-operator alternative.
  See [instantaneous_frequency.md](instantaneous_frequency.md).

By the early 1990s the situation was therefore: **instantaneous frequency is
well-defined mathematically, but it only makes physical sense for a signal that
is essentially one oscillation at a time**, and real data rarely are.
No general procedure existed to *turn* data into such signals.

---

## 3. The 1990s: Huang at NASA Goddard

Norden E. Huang worked on ocean waves and was at NASA's Goddard Space Flight
Center. Nonlinear, non-stationary wave data were the motivating problem:
a Fourier analysis represents a wave that deforms and changes frequency as a sum
of many stationary harmonics, and that picture was hard to interpret.

* **1996.** Huang, Long and Shen applied the new spectral view to frequency
  down-shift in nonlinear wave evolution (*Advances in Applied Mechanics*, vol.
  32); sources describe that paper as an application of the method rather than its
  first description.
* **1998.** The foundational paper, *"The empirical mode decomposition and the
  Hilbert spectrum for nonlinear and non-stationary time series analysis"*
  (*Proc. R. Soc. Lond. A* **454**, 903–995). It proposed to decompose any signal
  by **sifting** into **intrinsic mode functions** (IMFs), chosen so that the
  Hilbert transform of each is well behaved, and to display the instantaneous
  amplitude and frequency of all IMFs as a **Hilbert spectrum**. The IMF
  definition ([imf.md](imf.md)) is exactly the answer to the section 2 problem:
  it is the condition under which instantaneous frequency means something.
* **1999.** A review for fluid dynamicists, *"A new view of nonlinear water
  waves: the Hilbert spectrum"* (*Annu. Rev. Fluid Mech.* **31**, 417–457),
  presented the method and its results on Stokes waves, wave evolution, random
  wave fields and turbulence. In the same year NASA recorded a patent for the
  computer-implemented decomposition (US 5,983,162, listed as published on
  9 November 1999), and Goddard announced a Space Act Award for Huang for
  inventing the method (release of 22 March 1999). NASA later recognised it as
  Government Invention of the Year (2003). The combined method came to be called
  the **Hilbert–Huang transform**.

What was new was not the Hilbert transform; it was the claim that **a data-driven
decomposition can supply the narrow-band signals that instantaneous frequency
needs**, without choosing a basis in advance (Fourier) or a wavelet shape.

---

## 4. The 2000s: from recipe to something studied

A method that is only an algorithm invites the question "what exactly does it do?".
The first half of the 2000s answered with computational experiments.

* **Algorithms and code (2003).** Rilling, Flandrin and Gonçalves, *"On empirical
  mode decomposition and its algorithms"* (NSIP 2003), described the practical
  details of sifting (envelopes, stopping criteria, boundary handling) and an
  open-source MATLAB/C implementation that many later users built on.
* **What EMD does to noise (2004).** Wu and Huang studied white noise and found
  that EMD behaves as a dyadic filter bank and that IMF energies follow a
  predictable distribution, which leads to a significance test for IMFs. Flandrin,
  Rilling and Gonçalves (2004) showed the filter-bank behaviour for fractional
  Gaussian noise. [ensemble_emd.md](ensemble_emd.md) reproduces the dyadic
  structure.
* **A book (2005).** *Hilbert–Huang Transform and Its Applications*, edited by
  Huang and Shen, grew out of a 2003 mini-symposium at SIAM; a second edition
  (2014) added chapters on ensemble EMD among other developments.
* **Boundaries of resolution (2008).** Rilling and Flandrin, *"One or two
  frequencies? The empirical mode decomposition answers"*, analysed two-tone
  signals: EMD separates them only when the frequency ratio is below a critical
  value (about 0.67 for their settings) and with an amplitude-dependent
  transition. [why_emd_gives_frequency.md](why_emd_gives_frequency.md) reproduces
  this.
* **Consolidation (2008–2009).** Huang and Wu's review for geophysicists (*Rev.
  Geophys.* **46**, RG2006, 2008) and Huang et al.'s *"On instantaneous
  frequency"* (*Adv. Adapt. Data Anal.* **1**, 2009) set out the method's
  motivation and its treatment of instantaneous frequency.

The tone of the period: the method works remarkably often, nobody can prove why,
and the failures (mode mixing, end effects, noise sensitivity, no resolution
guarantee) are real.

---

## 5. The fix for mode mixing: ensembles of noise

The best-known failure is **mode mixing**: an intermittent oscillation makes one
IMF contain pieces of two components ([ensemble_emd.md](ensemble_emd.md), section
1). The remedy was to exploit the noise behaviour discovered in 2004:

| Year | Method | Idea |
|---|---|---|
| 2009 | EEMD (Wu & Huang) | decompose many noise-perturbed copies and average the IMFs |
| 2010 | CEEMD (Yeh, Shieh & Huang) | use each noise draw as $`+w`$ and $`-w`$, so the noise cancels in the reconstruction |
| 2011 | CEEMDAN (Torres et al.) | average at every stage, adding EMD modes of the noise from the second stage on, so the modes sum to the signal exactly |
| 2014 | improved CEEMDAN (Colominas et al.) | average local means instead of first IMFs and inject a noise mode at the first stage too, to remove residual noise and spurious modes |

Each row answers a defect of the row above it; none removes the need to check the
result against noise-only surrogates.

---

## 6. Alternatives that keep the idea and add mathematics

In parallel, other groups kept the goal (adaptive, data-driven, mode-wise
decomposition with a meaningful instantaneous frequency) while trading EMD's
heuristic sifting for something analysable.

| Year | Method | Idea (one line) |
|---|---|---|
| 2005 | Local mean decomposition (Smith) | iterative demodulation of amplitude- and frequency-modulated signals |
| 2009 | Iterative filtering (Lin, Wang & Zhou) | replace spline envelopes by iterated filters |
| 2011 | Sparse time-frequency representation (Hou & Shi) | seek a sparse time-frequency representation of the signal as a sum of AM–FM modes |
| 2011 | Synchrosqueezing (Daubechies, Lu & Wu) | reassign wavelet-transform coefficients to sharpen the time-frequency picture, presented as an EMD-like tool |
| 2013 | Empirical wavelet transform (Gilles) | build a wavelet filter bank adapted to the signal's spectrum |
| 2014 | Variational mode decomposition (Dragomiretskiy & Zosso) | extract all modes simultaneously, each with a compact spectral band |

These are not drop-in replacements: they differ in what they assume, in how many
parameters you must choose, and in what they guarantee. They are the main reason
the field now regards HHT as one member of a family.

---

## 7. Where HHT is used

* **Fluid dynamics** (the origin): nonlinear wave evolution, turbulence.
* **Gravitational waves.** Camp, Cannizzo and Numata (*Phys. Rev. D* **75**,
  061101, 2007) examined the method for LIGO and LISA data, motivated by the
  nonlinearity and transient nature of the signals.
* **Medicine.** In 2004 Goddard entered a Space Act Agreement with Beth Israel
  Deaconess Medical Center to refine HHT for medical research.
* **High-energy astrophysics.** Yu et al. (*ApJ* **951**, 130, 2023) used EMD on
  the light curve of the black-hole binary MAXI J1820+070 to measure the intrinsic
  phase lag of a quasi-periodic oscillation between energy bands, and reported
  that frequency modulation is the main cause of the broadening of the QPO peak.
  This is the use case [hilbert_spectrum.md](hilbert_spectrum.md) keeps in mind.

---

## 8. Timeline

| Year | Event |
|---|---|
| 1920s–30s | Hardy and Titchmarsh develop the theory of the Hilbert transform |
| 1946 | Gabor: complex (analytic) signal |
| 1948 | Ville: analytic signal for signal analysis |
| 1962–63 | Bedrosian's product theorem |
| 1992 | Boashash: instantaneous frequency reviewed |
| 1993 | Maragos, Kaiser, Quatieri: energy-operator demodulation |
| 1996 | Huang, Long, Shen: frequency down-shift with the Hilbert spectral view |
| 1998 | Huang et al.: EMD and the Hilbert spectrum |
| 1999 | Annual Review paper; NASA patent and Space Act Award |
| 2003 | Rilling, Flandrin, Gonçalves: algorithms and code |
| 2004 | Wu & Huang; Flandrin et al.: EMD as a filter bank |
| 2005 | HHT book; local mean decomposition |
| 2008 | Rilling & Flandrin: two-tone resolution; Huang & Wu review |
| 2009 | EEMD; "On instantaneous frequency"; iterative filtering |
| 2010 | CEEMD |
| 2011 | CEEMDAN; synchrosqueezing; sparse time-frequency representation |
| 2013 | Empirical wavelet transform |
| 2014 | Improved CEEMDAN; variational mode decomposition; HHT book, 2nd ed. |
| 2023 | HHT applied to QPOs in MAXI J1820+070 |

---

## 9. What the history tells a user

1. **Treat IMFs as a modelling choice.** The IMF condition is what makes
   instantaneous frequency meaningful; a "decomposition" that violates it gives
   numbers that are not frequencies ([imf.md](imf.md), [bedrosian.md](bedrosian.md)).
2. **Know which results are proofs.** Bedrosian's theorem and the exact error
   formulas are mathematics; the dyadic-filter-bank behaviour and the two-tone
   limit are measurements under particular settings.
3. **Expect settings to matter.** Stopping criteria, boundary handling and noise
   level change the output; always report them.
4. **Noise assistance fixes one thing.** It reduces mode mixing; it does not fix
   close tones or noise in the data ([ensemble_emd.md](ensemble_emd.md), sections 7 and 9).
5. **Know the alternatives.** If EMD's lack of guarantees matters for your
   conclusion, a method from section 6 with a theory behind it may be better.

---

## 10. Where this repository sits on the timeline

| Package part | Historical step |
|---|---|
| `emd`, `natural_cubic_spline` | EMD with spline envelopes (1998); SD stopping (default) or the Rilling–Flandrin criterion (`stopping="rilling"`) |
| `analytic_signal`, `hilbert`, `instantaneous_frequency` | Gabor/Ville, Boashash |
| `hilbert_spectrum`, `marginal_spectrum` | the 1998 Hilbert spectrum |
| `eemd` (and `complementary=True`) | EEMD (2009), CEEMD (2010) |
| `ceemdan` | CEEMDAN (2011) in its improved form (2014) |

Not implemented: the alternatives of section 6, significance tests for IMFs,
and faster compiled kernels.

---

## 11. References

* E. C. Titchmarsh, *Introduction to the Theory of Fourier Integrals* (Oxford: Clarendon Press, 1937; 2nd ed., 1948).
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* J. Ville, "Théorie et applications de la notion de signal analytique," *Câbles et Transmission* **2**, 61–74 (1948). English translation: RAND Corp. T-92 (1958).
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376; "Part 2: Algorithms and applications," *ibid.* 540–568.
* P. Maragos, J. F. Kaiser, T. F. Quatieri, "Energy separation in signal modulations with application to speech analysis," *IEEE Trans. Signal Process.* **41**(10), 3024–3051 (1993). doi:10.1109/78.277799
* N. E. Huang, S. R. Long, Z. Shen, "The mechanism for frequency downshift in nonlinear wave evolution," *Adv. Appl. Mech.* **32** (1996).
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Shen, S. R. Long, "A new view of nonlinear water waves: the Hilbert spectrum," *Annu. Rev. Fluid Mech.* **31**, 417–457 (1999). doi:10.1146/annurev.fluid.31.1.417
* N. E. Huang, "Computer implemented empirical mode decomposition method, apparatus and article of manufacture," US Patent 5,983,162 (1999).
* NASA Goddard Space Flight Center, news release No. 99-32 (22 March 1999), announcing Huang's Space Act Award.
* G. Rilling, P. Flandrin, P. Gonçalvès, "On empirical mode decomposition and its algorithms," *IEEE-EURASIP Workshop on Nonlinear Signal and Image Processing (NSIP-03)*, Grado, Italy, June 2003.
* Z. Wu, N. E. Huang, "A study of the characteristics of white noise using the empirical mode decomposition method," *Proc. R. Soc. Lond. A* **460**, 1597–1611 (2004). doi:10.1098/rspa.2003.1221
* P. Flandrin, G. Rilling, P. Gonçalves, "Empirical mode decomposition as a filter bank," *IEEE Signal Process. Lett.* **11**(2), 112–114 (2004). doi:10.1109/LSP.2003.821662
* N. E. Huang, S. S. P. Shen (eds.), *Hilbert–Huang Transform and Its Applications* (World Scientific, 2005; 2nd ed. 2014).
* J. S. Smith, "The local mean decomposition and its application to EEG perception data," *J. R. Soc. Interface* **2**(5), 443–454 (2005). doi:10.1098/rsif.2005.0058
* J. B. Camp, J. K. Cannizzo, K. Numata, "Application of the Hilbert–Huang transform to the search for gravitational waves," *Phys. Rev. D* **75**, 061101 (2007). doi:10.1103/PhysRevD.75.061101
* G. Rilling, P. Flandrin, "One or two frequencies? The empirical mode decomposition answers," *IEEE Trans. Signal Process.* **56**(1), 85–95 (2008). doi:10.1109/TSP.2007.906771
* N. E. Huang, Z. Wu, "A review on Hilbert–Huang transform: method and its applications to geophysical studies," *Rev. Geophys.* **46**, RG2006 (2008). doi:10.1029/2007RG000228
* Z. Wu, N. E. Huang, "Ensemble empirical mode decomposition: a noise-assisted data analysis method," *Adv. Adapt. Data Anal.* **1**(1), 1–41 (2009). doi:10.1142/S1793536909000047
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
* L. Lin, Y. Wang, H. Zhou, "Iterative filtering as an alternative algorithm for empirical mode decomposition," *Adv. Adapt. Data Anal.* **1**(4), 543–560 (2009).
* J.-R. Yeh, J.-S. Shieh, N. E. Huang, "Complementary ensemble empirical mode decomposition: a novel noise enhanced data analysis method," *Adv. Adapt. Data Anal.* **2**(2), 135–156 (2010). doi:10.1142/S1793536910000422
* M. E. Torres, M. A. Colominas, G. Schlotthauer, P. Flandrin, "A complete ensemble empirical mode decomposition with adaptive noise," *Proc. IEEE ICASSP 2011*, Prague, 4144–4147. doi:10.1109/ICASSP.2011.5947265
* I. Daubechies, J. Lu, H.-T. Wu, "Synchrosqueezed wavelet transforms: an empirical mode decomposition-like tool," *Appl. Comput. Harmon. Anal.* **30**(2), 243–261 (2011). doi:10.1016/j.acha.2010.08.002
* T. Y. Hou, Z. Shi, "Adaptive data analysis via sparse time-frequency representation," *Adv. Adapt. Data Anal.* **3**(1–2), 1–28 (2011). doi:10.1142/S1793536911000647
* J. Gilles, "Empirical wavelet transform," *IEEE Trans. Signal Process.* **61**(16), 3999–4010 (2013). doi:10.1109/TSP.2013.2265222
* K. Dragomiretskiy, D. Zosso, "Variational mode decomposition," *IEEE Trans. Signal Process.* **62**(3), 531–544 (2014). doi:10.1109/TSP.2013.2288675
* M. A. Colominas, G. Schlotthauer, M. E. Torres, "Improved complete ensemble EMD: a suitable tool for biomedical signal processing," *Biomed. Signal Process. Control* **14**, 19–29 (2014). doi:10.1016/j.bspc.2014.06.009
* W. Yu, Q.-C. Bu, et al., "Hilbert–Huang transform analysis of quasi-periodic oscillations in MAXI J1820+070," *Astrophys. J.* **951**, 130 (2023). doi:10.3847/1538-4357/acd756
