# Fourier, Wavelet and HHT Compared

[繁體中文](fourier_wavelet_hht.zh-TW.md)

This tutorial puts the three methods next to each other on the same signals: the
[Fourier transform](fourier_analysis.md) (here its short-time version), the
[wavelet transform](wavelet_analysis.md), and the Hilbert–Huang transform. The aim is to see
what the HHT does better, and also where it does worse, with numbers for both. It assumes the
signals A–D of the [non-linear and non-stationary tutorial](nonlinear_nonstationary.md).

The figures come from [demo_fourier_wavelet_hht.py](demo_fourier_wavelet_hht.py), and the numbers
from [solutions/fourier_wavelet_hht.py](solutions/fourier_wavelet_hht.py). The STFT and the wavelet transform are the
teaching implementations of [_tfr.py](_tfr.py), and the HHT is this package.

## 1. What each method is

| | Fourier (STFT) | wavelet (Morlet) | HHT |
|---|---|---|---|
| basis | sinusoids times a fixed window | stretched copies of one wavelet | the IMFs of the data |
| fixed in advance? | yes (window length) | yes (wavelet, $`\omega_0`$) | no, found from the data |
| linear in the signal? | yes | yes | no |
| time-frequency resolution | one box for every frequency | constant-Q boxes, area at least 1/2 | no box; frequency is a derivative of a phase |
| what "frequency" means | the frequency of the sinusoid that fits the window | the frequency of the wavelet that fits best | $`d\varphi/dt`$ of one component |
| theory | complete | complete | the method is empirical (Huang 2005, section 1.2.2) |

The last two rows matter for everything below. The HHT does not measure the same quantity as the
other two. Fourier and wavelet report the frequency of the best-fitting sinusoid in a window
whose size is set by the uncertainty principle; the HHT reports the derivative of the phase of
a component, which is defined at every instant but has meaning only for a component with one
oscillation at a time ([Bedrosian](bedrosian.md), [IMF](imf.md)).

## 2. Four kinds of signal, three pictures

Signals B, C and D of the earlier tutorial: a chirp (linear, non-stationary), a distorted wave of
constant frequency (non-linear, stationary), and the distorted wave on a drifting carrier (both).

![B, C and D as seen by the STFT, the wavelet transform and the Hilbert spectrum](figures/compare_three_methods.png)

* **B, the chirp.** All three show a clean line; the Hilbert spectrum is the thinnest.
* **C, the distorted wave.** The STFT and the wavelet transform show a main band at 1 Hz and weaker
  bands above it, the harmonics. The Hilbert spectrum shows one curve oscillating between 0.5 and
  1.5 Hz in every cycle: there are no harmonics, because the shape of the wave is carried
  by the instantaneous frequency.
* **D.** The same, on a drifting carrier. The windowed methods show a band and its harmonics; the
  Hilbert spectrum shows the oscillation with growing frequency.

## 3. How accurately is the frequency followed?

For each method, take the frequency ridge (the STFT with a Hann window of 0.5, 2 and 4 s, the Morlet
wavelet with $`\omega_0=6`$ and the HHT: the IF of the most energetic IMF) and compare it with the
exact frequency. The root-mean-square error in hertz, from 5 s to 15 s:

| signal | STFT 0.5 s | STFT 2 s | STFT 4 s | wavelet | HHT |
|---|---|---|---|---|---|
| B (chirp) | 0.085 | 0.000 | 0.002 | 0.003 | 0.003 |
| C (distorted, stationary) | 0.850 | 0.315 | 0.351 | 0.353 | 0.046 |
| D (distorted, drifting) | 0.519 | 0.715 | 0.715 | 0.715 | 0.092 |

![the exact frequency of D and the ridges of the three methods](figures/compare_ridges.png)

**For the chirp B there is nothing to choose** once the ridge is refined as in the
[wavelet tutorial](wavelet_analysis.md): three methods agree to 0.003 Hz or better. (The 0.5 s window is too short to resolve it well.)

**For C and D the HHT is the only one that follows the frequency inside the cycle.** Read the
table with care. The errors of the wavelet and of the long windows are 0.353 for C and 0.715 for D,
which are exactly the errors of answering with a constant: the root-mean-square difference between
the exact frequency of C and the constant 1 Hz is 0.353 Hz, and for D between the exact
frequency and the drifting carrier $`1+0.1t`$ it is 0.715 Hz. These methods report the average
frequency of the cycle, which is what a window longer than a cycle can resolve; they are
not wrong on the question they answer. The "exact" frequency is the derivative of the phase, which is
the HHT's definition, so the table says how well each method recovers it, not which of the two
questions is the more useful one. For a distorted wave, the within-cycle variation is the interesting
physics ([the non-linear tutorial](nonlinear_nonstationary.md)); for a stationary tone it is nothing.

## 4. An abrupt change

A tone at 1 Hz that becomes 3 Hz at $`t=10`$ s, with continuous phase. Error in the frequency
between 8 s and 12 s, around the jump, and between 5 s and 8 s, away from it:

| | STFT 0.5 s | STFT 1 s | STFT 2 s | STFT 4 s | wavelet | HHT |
|---|---|---|---|---|---|---|
| 8 s to 12 s | 0.656 | 0.228 | 0.142 | 0.139 | 0.131 | 0.131 |
| 5 s to 8 s | 0.910 | 0.161 | 0.005 | 0.000 | 0.001 | 0.001 |

At a jump the wavelet and the HHT are the same, and the STFT with a long window is nearly as good. There
is no advantage for the HHT here. Away from the jump the short window is bad (it cannot resolve
1 Hz); the others are exact.

## 5. Noise

The chirp B plus white noise of standard deviation $`\sigma`$ (the chirp's amplitude grows from 1 to 2).
Rms error and median absolute error in hertz (median over 10 noise realisations; 5 for the
EEMD and the CEEMDAN, with 50 members and noise of 0.2). The HHT row uses the most energetic IMF, the same kind of
rule as the maximum for the other two; "best IMF" uses the IMF closest to the noise-free chirp, which
can be done only in a test.

| $`\sigma`$ | STFT 4 s | wavelet | HHT, EMD | HHT, EMD, best IMF | HHT, EEMD | HHT, CEEMDAN |
|---|---|---|---|---|---|---|
| 0 | 0.002 / 0.002 | 0.003 / 0.002 | 0.003 / 0.001 | 0.003 / 0.001 | 4.884 / 0.216 | 0.049 / 0.034 |
| 0.3 | 0.004 / 0.003 | 0.010 / 0.007 | 9.539 / 5.695 | 9.539 / 5.695 | 0.293 / 0.167 | 0.253 / 0.139 |
| 1.0 | 0.013 / 0.008 | 0.034 / 0.022 | 3.123 / 0.699 | 3.123 / 0.699 | 2.042 / 0.575 | 2.176 / 0.574 |
| 2.0 | 0.026 / 0.016 | 1.082 / 0.046 | 28.27 / 27.73 | 3.767 / 1.531 | 28.80 / 28.54 | 28.80 / 28.69 |

(rms / median absolute error.) **This is where the HHT is weakest.** The STFT and the wavelet
transform degrade gently with the noise. The EMD fails already at $`\sigma=0.3`$, a noise
whose power is under a tenth of the chirp's: the energy of the chirp is spread over several IMFs (for one
realisation at $`\sigma=0.3`$, the IMFs have energies 119, 1431, 1296, 395 and median frequencies
28, 7.6, 2.2 and 1.2 Hz: none follows the chirp from 1 to 5 Hz), and the instantaneous frequency of
an IMF that contains noise has large spikes, which is why at $`\sigma=1`$ the rms error (3.123) is much larger
than the median (0.699). The EEMD and the CEEMDAN help at $`\sigma=0.3`$ (0.293 and 0.253 Hz) and are unreliable at the others. For the
noise-free signal the CEEMDAN is accurate (rms 0.049) but the most energetic IMF of the EEMD does not always
carry the chirp (rms 4.884, median 0.216). The noise problems of the EMD are the reason for the ensemble methods
([EEMD](ensemble_emd.md), [CEEMDAN](ensemble_emd.md)), and even these do not match a plain spectrogram here.

## 6. Close tones, and linearity

Two equal tones, 1 Hz and $`r`$ Hz, for 60 s:

| $`r`$ | Fourier spectrum (Hann) | EMD: IMF 1 | EEMD: best IMF | CEEMDAN: best IMF |
|---|---|---|---|---|
| 0.35 | 2 peaks | 0.007 (the tone is recovered) | 0.038 | 0.261 |
| 0.6 | 2 peaks | 0.607 (not separated) | 0.550 | 0.390 |
| 0.8 | 2 peaks | 0.704 (not separated) | 0.619 | 0.614 |

The entries are the rms difference from the 1 Hz tone (the tone's rms is 0.707). The ensemble methods
(50 members, noise 0.2) take part of their IMF 1 from the added noise, and their IMF 1 differs from the tone by 0.707
at every $`r`$, so the columns give the best of all IMFs, the one closest to the tone, which can be chosen only
in a test. Even so, at $`r=0.6`$ and $`0.8`$ no IMF reproduces the tone, and at $`r=0.35`$ the CEEMDAN is worse than the plain EMD.

With enough data the Fourier transform resolves tones that the EMD cannot separate, at an
amplitude ratio of one (Rilling and Flandrin, 2008). The mixture is passed on as one IMF
with a beat.

The reason is a difference of kind: the Fourier transform is **linear**. The transform of the sum of
the two tones equals the sum of the two transforms to $`3\times10^{-13}`$ (rounding). The EMD is not:
the IMF of the sum is not the sum of the IMFs of the parts (for $`r=0.8`$, IMF 1 of the sum differs from the
1 Hz tone by 0.704, almost its own size). The advantage of adapting to the data has this price:
analysing two records separately and adding the results is not the same as analysing the sum.

## 7. Components that cross

Two unit chirps whose frequencies cross at 12.5 s, at 3 Hz: one rising, $`0.5+0.2t`$ Hz, the other falling,
$`5.5-0.2t`$ Hz.

![crossing chirps seen by the STFT, the wavelet transform and the EMD](figures/compare_crossing.png)

The spectrogram and the wavelet transform show the two lines, an X, wherever the chirps are further
apart than the resolution (the two lines merge into one band near the crossing). The EMD orders its
components by frequency, not by identity: IMF 1 is the upper of the two frequencies. Its frequency
is nearer the rising chirp for 5 % of the time between 3 s and 10 s and for 87 % of the time between 15 s and
18 s, and IMF 2 does the reverse (100 % and 0 %); so each IMF changes from one chirp to the
other. The energies are also unequal, 922 for IMF 1 and 130 for IMF 2, whereas each chirp has
500. The HHT tracks "the higher frequency" and "the lower frequency", not the two objects.

## 8. A summary

| the question | the better choice |
|---|---|
| Which frequencies are in a long, stationary record? | Fourier |
| Two tones close in frequency, or a noisy record | Fourier or wavelet (the EMD fails first) |
| A transient, or events at several time scales | wavelet |
| A frequency that changes slowly and smoothly | any of them; the wavelet and the STFT are the simplest and the most robust |
| The frequency changes inside the cycle (a distorted wave) | HHT, if the signal is clean and has one oscillation at a time |
| Several components whose frequencies cross | wavelet or STFT |
| You need a transform that is linear and invertible by theorem | Fourier or wavelet |

The advantage of the HHT is real but narrow: a clean signal, with a few well-separated components,
whose frequency or amplitude changes quickly or within a cycle. Outside that, a spectrogram or a
scalogram is at least as good, simpler, and has a theory behind it. The HHT needs the conditions of its
Hilbert step (one oscillation at a time, centred on zero: [Huang et al., 2009](huang_instantaneous_frequency.md)),
and, to be useful, an EMD that separates the components.

## 9. Exercises

1. Compute the ridge error of the STFT (2 s), the wavelet transform and the HHT for B, C and D.
   Show that the error of the wavelet transform for C and D equals the error of the constant answer.
2. For the tone that jumps from 1 Hz to 3 Hz at 10 s, find the error in 8 s to 12 s for each method.
3. Add noise of 0.3, 1.0 and 2.0 to B and find the error of the STFT, the wavelet transform and the
   HHT. What does the noise do to the IMFs?
4. For two equal tones at 1 Hz and $`r`$ Hz ($`r=0.35,0.6,0.8`$), count the peaks of the Fourier
   spectrum and measure the difference between IMF 1 and the 1 Hz tone. Check the additivity of the
   Fourier transform.
5. For two crossing chirps, find the energy of each of the first two IMFs and which chirp each follows
   before and after the crossing.

## 10. Solutions

The numbers are from [solutions/fourier_wavelet_hht.py](solutions/fourier_wavelet_hht.py).

**Exercise 1.** The table of section 3. The errors of the constant answers are 0.353 Hz for C (the exact frequency
against 1 Hz) and 0.715 Hz for D (against $`1+0.1t`$), equal to the wavelet column.

**Exercise 2.** The table of section 4.

**Exercise 3.** The table of section 5. For one realisation at $`\sigma=0.3`$ the IMFs have energies
119, 1431, 1296, 395, 39, 17, 8 and median frequencies 28.3, 7.6, 2.2, 1.2, 0.5, 0.2, 0.1 Hz.

**Exercise 4.** The table of section 6. The Fourier spectrum has two peaks for all three values. The
largest difference between the transform of the sum and the sum of the transforms is $`3.4\times10^{-13}`$.

**Exercise 5.** IMF 1: energy 922, nearer the rising chirp 5 % of the time in 3 s to 10 s and 87 % in
15 s to 18 s. IMF 2: energy 130, 100 % and 0 %. Each chirp has energy 500 (interior).

## 11. References

* N. E. Huang, "Introduction to the Hilbert–Huang transform and its related mathematical problems," chapter 1 of N. E. Huang and S. S. P. Shen (eds.), *Hilbert–Huang Transform and Its Applications*, World Scientific (2005).
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009).
* G. Rilling, P. Flandrin, "One or two frequencies? The empirical mode decomposition answers," *IEEE Trans. Signal Process.* **56**(1), 85–95 (2008).
