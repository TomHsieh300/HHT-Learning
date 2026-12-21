# Non-linear and Non-stationary Signals: What the Words Mean and Why HHT Cares

[繁體中文](nonlinear_nonstationary.zh-TW.md)

Almost every paper on the Hilbert–Huang transform has "non-linear and non-stationary" in its first
sentence, and the title of Huang et al. (1998) contains both words. This tutorial says what they
mean, gives one worked example of each, and explains the part that is easy to get wrong:

> **EMD does not require a non-linear or non-stationary signal.** It runs on any signal. The two
> words describe the signals on which the usual tool, the Fourier transform, gives a misleading
> picture, and on which the HHT gives a better one.

Everything here is produced by [demo_nonlinear_nonstationary.py](demo_nonlinear_nonstationary.py),
and the numbers in the exercises by [solutions/nonlinear_nonstationary.py](solutions/nonlinear_nonstationary.py).

## 1. Four signals, one in each box

All four are 20 s long, sampled at 100 Hz.

| | stationary | non-stationary |
|---|---|---|
| **linear** | **A**: $`\cos 2\pi t + 0.6\cos 2\pi(3.5)t`$ | **B**: $`(1+0.05t)\cos 2\pi(t+0.1t^2)`$, frequency $`1+0.2t`$ Hz |
| **non-linear** | **C**: $`\cos(\theta+0.5\sin\theta)`$, $`\theta=2\pi t`$ | **D**: the same with $`\theta=2\pi(t+0.05t^2)`$, carrier $`1+0.1t`$ Hz |

![the four signals and their Fourier amplitude](figures/nlns_quadrants.png)

Cut each record into four 5 s windows. The root-mean-square value and the dominant frequency in each
window are:

| signal | window 1 | window 2 | window 3 | window 4 |
|---|---|---|---|---|
| A | 0.83, 1.00 Hz | 0.82, 1.00 Hz | 0.83, 1.00 Hz | 0.82, 1.00 Hz |
| B | 0.80, 1.50 Hz | 0.97, 2.50 Hz | 1.15, 3.50 Hz | 1.33, 4.50 Hz |
| C | 0.75, 1.00 Hz | 0.75, 1.00 Hz | 0.75, 1.00 Hz | 0.75, 1.00 Hz |
| D | 0.74, 1.25 Hz | 0.75, 1.75 Hz | 0.74, 2.25 Hz | 0.75, 2.75 Hz |

In A and C every window looks the same; in B and D the frequency (and, for B, the amplitude) moves from window to window. (A's dominant
frequency is its stronger 1 Hz component in every window.)

The next two sections say which of these are called stationary and which non-linear, and why.

## 2. Stationary and non-stationary

A signal is **stationary** when its statistical or spectral content does not change with time. For
the deterministic signals used in this repository the practical meaning is: if you cut the record
into consecutive windows, every window has the same amplitude and the same frequency content. In the table above, A is stationary (a sum of sinusoids with constant amplitudes and frequencies) and so is C (the same cycle, repeated). A signal is
**non-stationary** when the amplitude, the frequency, or both, change with time: a chirp, a
decaying oscillation, a burst, a drifting heartbeat.

(For random signals the formal definition is that the joint distribution does not depend on the
time origin; weak stationarity asks only that the mean and the autocovariance do not.)

## 3. Linear and non-linear

The word "linear" is used for two different things, and the confusion is the main source of
mistakes.

* A **system** is linear when the response to a sum of inputs is the sum of the responses
  (superposition). A **non-linear system**, such as a pendulum with a large swing or a wave in
  shallow water, breaks this.
* A **signal** is called "non-linear" in the HHT literature when it is the output of a non-linear
  process and carries its mark: the **wave shape is distorted**, so one cycle is not a sinusoid.
  Signal C of section 1 is of this kind; other examples are the sharp crests and flat troughs of a water wave, a saw-tooth, a relaxation
  oscillation.

The mark is visible in the Fourier transform: a distorted but periodic wave has energy at the
fundamental frequency $`f_0`$ and also at $`2f_0, 3f_0, \dots`$. These **harmonics** are
not separate waves; they are the price of describing a non-sinusoidal shape with sinusoids.

For the non-linear pair, measure the harmonics. In C the Fourier amplitude at $`2f_0, 3f_0, 4f_0`$,
relative to that at $`f_0=1`$ Hz, is 0.247, 0.032 and 0.003. They are not extra waves: the exact
expansion

```math
\cos(\theta+\varepsilon\sin\theta)=\sum_{n=-\infty}^{\infty}J_n(\varepsilon)\cos\big((n+1)\theta\big)
```

(with the Bessel functions $`J_n`$) gives the amplitude at $`k f_0`$ as $`J_{k-1}(\varepsilon)+(-1)^{k+1}J_{k+1}(\varepsilon)`$,
and for $`\varepsilon=0.5`$ the first four ratios computed from it are the same 0.247, 0.032, 0.003 to the digits shown (Exercise 3).

## 4. Why the Fourier transform misleads here

The Fourier transform describes a signal as a sum of sinusoids whose amplitude and frequency are
**constants**. Two things then go wrong.

**Non-stationary: the time information is lost.** The Fourier amplitude of B is the same as that of
B played backwards, although one chirp rises from 1 Hz to 5 Hz and the other falls from 5 Hz to
1 Hz. The difference between them is hidden in the phase, which nobody reads
(Exercise 2, and the third panel below).

![B, B reversed, and their Fourier amplitudes](figures/nlns_time_reversal.png)

**Non-linear: the harmonics are not separate oscillations.** C is one oscillation whose frequency varies *inside*
each cycle (fast near the crests, slow near the troughs). Fourier can express this only as a
fundamental plus harmonics. The harmonics are the exact Fourier content of the waveform, not
errors, but they look like other oscillations that are not there. The frequency of the
generating phase $`\varphi=\theta+\varepsilon\sin\theta`$ is

```math
f(t)=\frac{1}{2\pi}\frac{d\varphi}{dt}=\frac{\dot\theta}{2\pi}\,(1+\varepsilon\cos\theta),
```

and with $`\dot\theta=2\pi`$ rad/s it moves between $`(1-\varepsilon)`$ and $`(1+\varepsilon)`$ Hz, here 0.5 and 1.5 Hz,
**within every cycle**. Huang called this **intrawave frequency modulation**. The Hilbert
instantaneous frequency does not return this formula exactly: $`e^{i\varphi}`$ has spectral lines
$`J_n(\varepsilon)`$ at negative frequencies ($`n\le-2`$), so the quadrature has an error of about
$`2J_2(\varepsilon)\approx\varepsilon^2/4`$, roughly 6 % of the amplitude at $`\varepsilon=0.5`$
([Bedrosian, Example 4](bedrosian.md); the resulting frequency error is measured in section 5). A frequency that
changes from one instant to the next cannot be a constant-frequency basis function; it needs the
instantaneous frequency.

## 5. Does the Hilbert transform fail on non-linear, non-stationary signals?

Not by itself, and this is worth measuring. Apply the Hilbert transform directly to the raw records
of B, C and D (no EMD). The instantaneous frequencies have root-mean-square errors of 0.000, 0.046
and 0.092 Hz against the exact ones, and none is negative. These are the same numbers EMD gives
(section 6), because each of B, C and D is already a single oscillation, that is an IMF. A chirp and
a distorted wave are exactly what the Hilbert transform handles and the Fourier transform does not.

What breaks the Hilbert transform is a record that has **more than one oscillation at a time, or
that does not oscillate around zero**. Real non-linear, non-stationary data are almost always like
that: the oscillation of interest sits on a trend, beside slower or faster oscillations, or both.
Three records built from the examples above:

| record | what is added | raw Hilbert: frequency range | raw Hilbert: rms error | after EMD (IMF 1): rms error |
|---|---|---|---|---|
| E | D plus a slow 0.3 Hz oscillation of amplitude 0.8 | 0.6 to 14.4 Hz | 1.589 Hz | 0.092 Hz |
| F | D on an offset of 1.5 | −2.8 to 1.5 Hz (41.5 % negative) | 2.081 Hz | 0.092 Hz |
| G | C on a trend rising by 1 over the record | 0.7 to 2.2 Hz | 0.445 Hz | 0.046 Hz |

![raw Hilbert transform against EMD then Hilbert, for E, F and G](figures/nlns_hilbert_breaks.png)

(The exact frequency range of C is 0.5 to 1.5 Hz and that of D is 0.76 to 3.73 Hz in the interior.)
The reasons are the conditions behind the IMF definition ([IMF](imf.md), [Bedrosian](bedrosian.md)):

* **Two oscillations (E).** The phase of the analytic signal belongs to the sum, not to either part.
  The frequency of the sum jumps and swings between the two (up to 14.4 Hz here, far from both).
* **An offset (F).** The analytic signal $`z`$ traces a curve in the complex plane. When the offset is
  larger than the amplitude the curve does not go round the origin, so its phase swings back and
  forth instead of advancing; the frequency is negative 41.5 % of the time.
* **A trend (G).** A slow drift distorts the phase continuously and the error is smaller but real,
  0.445 Hz against 0.046 Hz after the trend is removed.

So the honest statement is: the Hilbert transform needs a record with **one oscillation at a
time, centred on zero**. Non-linear and non-stationary signals are not excluded; real ones just rarely
arrive in that form. That is the job of EMD.

## 6. The connection with the Hilbert transform

This is the real reason the two words appear (and, with section 5, why the Hilbert transform is not applied to the raw record). In the HHT, frequency is *defined* from the analytic
signal $`z=x+i\mathcal H[x]`$ ([analytic signal](analytic_signal.md)) as the derivative of its phase ([instantaneous frequency](instantaneous_frequency.md)):

```math
\omega(t)=\frac{d}{dt}\arg z(t),\qquad f(t)=\frac{\omega(t)}{2\pi}.
```

($`\omega`$ is in radians per unit time, $`f`$ in cycles per unit time, i.e. Hz for seconds.)

That definition has no requirement that $`\omega`$ be constant. It can change from one instant to the
next (non-stationary) and within one cycle (non-linear). The cost is that it only makes sense for
a signal with **one** oscillation at a time; Bedrosian's and Nuttall's theorems ([Bedrosian](bedrosian.md), [Nuttall](nuttall.md)) and
the IMF conditions ([IMF](imf.md)) are the precise statements. A signal that is a sum of two
oscillations, such as A, does not satisfy them. Applying the Hilbert transform to the raw record of A
gives an instantaneous frequency that runs from −2.6 to 1.94 Hz, and 17.5 % of its interior samples
are negative (Exercise 4). That is what **EMD is for**: it splits the record into components that
each have one oscillation, so that the Hilbert transform can be applied to each.

So the chain is

```mermaid
flowchart LR
    A["signal with several oscillations,<br/>changing amplitude/frequency,<br/>distorted waveform"] --> B["EMD: split into IMFs"]
    B --> C["Hilbert transform of each IMF<br/>(analytic signal)"]
    C --> D["instantaneous frequency and amplitude<br/>as functions of time"]
    D --> E["Hilbert spectrum"]
```

and "non-linear and non-stationary" names the signals for which the last step shows something the
Fourier transform cannot: a frequency that moves.

![instantaneous frequency of the IMFs of A–D](figures/nlns_emd_frequency.png)

What each box shows (interior = the record without 5 s at each end):

* **A**: IMF 1 stays at 3.50 Hz and IMF 2 at 1.00 Hz, so EMD recovers the two sinusoids. This is
  correct but nothing is gained over Fourier, which already shows two lines. (The extra IMFs hold
  less than 0.01 % of the energy; they come from the ends of the record.)
* **B**: IMF 1 follows the rising line $`1+0.2t`$ with a root-mean-square error of 0.003 Hz.
* **C**: one IMF; its frequency oscillates between 0.57 and 1.55 Hz, against the exact 0.50 to
  1.50 Hz, with a root-mean-square error of 0.046 Hz. The "harmonics" are gone: it is one wave.
* **D**: IMF 1 carries 100 % of the energy and has the same intrawave oscillation on top of the
  drift, with a root-mean-square error of 0.092 Hz against the exact $`(1+0.1t)(1+0.5\cos\theta)`$ Hz.

## 7. So does EMD only work for non-linear, non-stationary signals?

No, and the box above shows why it is easy to think so.

* **It runs on anything.** A and C are stationary, and EMD decomposes both.
* **On a linear, stationary signal it is not better than Fourier**, and it can be worse: two
  sinusoids with close frequencies are not separated ([EMD in practice](emd_algorithms.md)), and the ends of the record
  produce small spurious IMFs. If the signal really is a stationary sum of sinusoids, use the Fourier
  transform.
* **The distortion has limits.** For $`\varepsilon<1`$ the phase of C is increasing and C is a valid
  IMF. At $`\varepsilon=1.2`$ the exact frequency goes negative (the phase turns back), C no longer
  satisfies the IMF definition, and EMD returns 5 IMFs whose first one does not follow the
  true frequency (Exercise 5). The error of the estimate also grows as $`\varepsilon`$ approaches 1
  (Exercise 5; compare [Nuttall's theorem](nuttall.md)).
* **Non-stationary does not mean noise.** B and D are deterministic. EMD is a statement about the
  shape of the oscillations, not about randomness.

## 8. What the literature says about the requirements and limits

The statements below are taken from the papers themselves; the quotation marks are exact, and the
section where each is found is given.

**1. What HHT was built for.** Huang's own introduction states that "traditional data-analysis
methods are all based on linear and stationary assumptions", that wavelet analysis and the
Wigner–Ville distribution were designed for "linear but nonstationary" data, and that the
non-linear time-series methods were designed for "nonlinear but stationary and deterministic
systems". Most real data, he says, are both. His list of what the HHT offers is an adaptive basis
and a frequency obtained "by differentiation rather than convolution", so that "there is no need for
the spurious harmonics to represent nonlinear waveform deformations" (Huang 2005, sections 1.1,
1.2.2). The intrawave frequency modulation of section 4 is called there "the hallmark of nonlinear
systems", and harmonics "may have mathematical meaning, but not a physical meaning". This is a
statement of motivation, not a restriction of the input.

**2. The requirements on the signal.** They are stated for the Hilbert step, not for EMD.

* Each IMF must have the same number of extrema and zero crossings (or differ by one) and a zero
  local mean (Huang 2005, section 1.2.1; [IMF](imf.md)). The same text says that "obtaining
  IMFs satisfies only the necessary condition", and adds the Bedrosian and Nuttall theorems as
  further limitations (section 1.3.1).
* Huang et al. (2009): the data "has to be not only monocomponent, but also narrow band", and an
  IMF "does not satisfy this requirement automatically". Where it fails, the Hilbert transform
  "will give physically meaningless" frequencies, and the damage is greater where the amplitude is
  locally small. The two theorems "have firm theoretic foundations, and must be satisfied", which
  is the reason for their normalisation scheme ([Bedrosian](bedrosian.md), [Nuttall](nuttall.md)).
* The same paper says that the zero-crossing (extrema-interval) method "cannot resolve the subtlety of intrawave
  frequency modulation"; the Hilbert transform is the tool that is meant to, under the conditions above.

Sections 5 and 6 are these requirements seen on data: one oscillation at a time, centred on zero.

**3. The limits of the method.**

* **It is empirical.** "Powerful as it is, the method is entirely empirical" and "tested and
  validated exhaustively, but only empirically"; Huang's table of Fourier, wavelet and HHT lists
  the theoretical base of the last as "empirical" (Huang 2005, sections 1.1, 1.2.2 and the list of open
  problems in 1.4). The open problems he names are the general theory of adaptive analysis, non-linear
  system identification, **end effects** (as a prediction problem for non-stationary processes),
  the **spline** used for the envelopes, the **uniqueness** of the decomposition and mode mixing, and
  the fidelity of the Hilbert transform to the true quadrature.
* **Resolution.** Rilling and Flandrin (2008) study the sum of two tones. They find two clearly different
  regimes, depending on whether the amplitude ratio of the tones is above or below one, and a
  critical frequency ratio beyond which the two components cannot be separated whatever the amplitude
  ratio. When the amplitude of one tone is small the EMD behaves "very close to that of a linear filter". So, on a signal as simple as two
  stationary tones, EMD does not resolve what Fourier resolves easily. They show that the same
  regimes exist for a non-linear model as well. (The numerical value of the cutoff is printed in
  their paper; it is not reproduced here.)
* **End effects** and the choice of **stopping rule** change the IMFs, which is why this
  repository has options for both ([EMD in practice](emd_algorithms.md)).

Here is the two-tone result on this repository's EMD (equal amplitudes, one tone at 1 Hz, the other
at $`r`$ Hz, 60 s at 100 Hz, interior; [solutions/nonlinear_nonstationary.py](solutions/nonlinear_nonstationary.py)):

| $`r`$ | IMFs | energy of IMF 1, IMF 2 | IMF 1 frequency: mean, standard deviation |
|---|---|---|---|
| 0.35 | 5 | 50.5 %, 49.5 % | 1.000, 0.007 Hz (two tones recovered) |
| 0.6 | 6 | 97.9 %, 1.3 % | 1.000, 0.296 Hz (not separated) |
| 0.8 | 6 | 99.8 %, 0.2 % | 1.000, 0.236 Hz (one IMF with a beat) |
| 0.9 | 6 | 99.95 %, 0.03 % | 1.000, 0.178 Hz (one IMF with a beat) |

Close tones come back as one IMF whose amplitude beats, which the Hilbert transform then reports
as a frequency that wobbles around the stronger tone. This is the same limit as in Rilling and
Flandrin, seen on a stationary linear signal.

**Summary.** EMD needs only that the signal has enough oscillations (extrema) to build envelopes.
The HHT needs, for each IMF, a single narrow-band oscillation for the Hilbert transform to give a
meaningful frequency. Non-linear and non-stationary are the cases it was designed for; they are
neither required nor sufficient.

## 9. Exercises

1. For each of A–D, cut the record into four equal windows and report the root-mean-square value and
   the dominant frequency. Which are stationary?
2. Show that B and B reversed in time have the same Fourier amplitude, and that the instantaneous
   frequency of IMF 1 tells them apart.
3. Compute the harmonic amplitudes of C for $`\varepsilon=0.2,0.5,0.9`$ from the FFT and from
   $`J_{k-1}+(-1)^{k+1}J_{k+1}`$. What happens to the harmonics as $`\varepsilon`$ grows?
4. Take the instantaneous frequency of the raw record A (no EMD). What range does it have, and how
   many samples are negative? Compare with the IMFs of A.
5. Run EMD on C for $`\varepsilon=0.5,0.9,1.0,1.2`$ and compare the first IMF's frequency with the
   exact one. What changes at $`\varepsilon>1`$, and why?
6. Apply the Hilbert transform to the raw records B, C, D, and to E, F, G. Compare each with the exact
   frequency and with the result of EMD followed by the Hilbert transform. Which condition does each
   of E, F, G violate?

## 10. Solutions

All numbers come from [solutions/nonlinear_nonstationary.py](solutions/nonlinear_nonstationary.py).

**Exercise 1.** The table in section 1. A and C have the same value in every window: stationary.
B and D have a different dominant frequency in every window (B rises by 1 Hz per window, D by
0.5 Hz): non-stationary. In B the rms also grows, because its amplitude grows.

**Exercise 2.** The largest difference between the two Fourier amplitudes is $`8\times10^{-17}`$:
reversing a real record only changes the phase. IMF 1 has frequency 1.4, 3.0, 4.6 Hz at
$`t=2,10,18`$ s for B and 4.6, 3.0, 1.4 Hz for B reversed. Reason: reversal maps $`x(t)`$ to
$`x(T-t)`$, so the DFT is multiplied by a phase factor and its magnitude is unchanged, while the
frequency of the reversed record at time $`t`$ is that of the original at $`T-t`$.

**Exercise 3.** Relative amplitudes at $`f_0,2f_0,3f_0,4f_0`$, FFT and formula agree to the digits
shown:

| $`\varepsilon`$ | 2nd | 3rd | 4th |
|---|---|---|---|
| 0.2 | 0.0998 | 0.0050 | 0.0002 |
| 0.5 | 0.2474 | 0.0317 | 0.0026 |
| 0.9 | 0.4340 | 0.1067 | 0.0158 |

The harmonics grow with $`\varepsilon`$: a stronger distortion needs more of them. The same single
oscillation is behind all of them.

**Exercise 4.** The raw record has an instantaneous frequency from −2.6 to 1.94 Hz, with 17.5 % of
the interior samples below zero, a meaningless result for two steady tones at 1 and 3.5 Hz. The
IMFs have frequencies of 3.500 Hz (standard deviation 0.015) and 1.000 Hz (0.005). The Hilbert
transform needs one oscillation at a time ([Bedrosian](bedrosian.md), [IMF](imf.md)).

**Exercise 5.**

| $`\varepsilon`$ | exact frequency range (Hz) | IMFs | IMF 1 frequency range (Hz) | rms error (Hz) |
|---|---|---|---|---|
| 0.5 | 0.50 to 1.50 | 1 | 0.57 to 1.55 | 0.046 |
| 0.9 | 0.10 to 1.90 | 1 | 0.36 to 2.04 | 0.152 |
| 1.0 | 0.00 to 2.00 | 1 | 0.33 to 2.16 | 0.188 |
| 1.2 | −0.20 to 2.20 | 5 | 1.59 to 2.51 | 1.139 |

The error already grows before $`\varepsilon=1`$. At $`\varepsilon>1`$ the phase $`\theta+\varepsilon\sin\theta`$ is not
monotone, so the signal violates the IMF definition ([IMF](imf.md), the backward loop), and the
instantaneous frequency of the decomposition no longer follows the true one.

**Exercise 6.** On the raw records, the root-mean-square errors are 0.000 Hz (B), 0.046 Hz (C) and
0.092 Hz (D), with no negative frequency: a single oscillation, even a chirp or a distorted wave, is
fine. For the others (interior of the record):

| record | raw Hilbert: range, negative | raw rms error | EMD IMF 1 rms error | IMFs from EMD |
|---|---|---|---|---|
| E | 0.6 to 14.4 Hz, 0.0 % | 1.589 Hz | 0.092 Hz | 3 |
| F | −2.8 to 1.5 Hz, 41.5 % | 2.081 Hz | 0.092 Hz | 4 |
| G | 0.7 to 2.2 Hz, 0.0 % | 0.445 Hz | 0.046 Hz | 1 (the trend is the residue) |

E contains two oscillations; F has an offset larger than the amplitude; G has a trend. In each case
the IMF has the same error as the clean signal (D or C), so EMD removed the problem. The extra IMFs
of E and F carry a negligible part of the energy or are the slow oscillation itself.

## 11. References

* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* N. E. Huang, Z. Wu, "A review on Hilbert–Huang transform: method and its applications to geophysical studies," *Rev. Geophys.* **46**, RG2006 (2008). doi:10.1029/2007RG000228
* N. E. Huang, "Introduction to the Hilbert–Huang transform and its related mathematical problems," chapter 1 of N. E. Huang and S. S. P. Shen (eds.), *Hilbert–Huang Transform and Its Applications*, World Scientific (2005).
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009).
* N. E. Huang, Z. Shen, S. R. Long, "A new view of nonlinear water waves: the Hilbert spectrum," *Annu. Rev. Fluid Mech.* **31**, 417–457 (1999).
* G. Rilling, P. Flandrin, "One or two frequencies? The empirical mode decomposition answers," *IEEE Trans. Signal Process.* **56**(1), 85–95 (2008).
