# Fourier Analysis: From the Series to the Short-Time Transform

[繁體中文](fourier_analysis.zh-TW.md)

The Fourier transform is the tool every other method in this repository is compared with, and it is
what the Hilbert–Huang transform was built to improve on. This tutorial derives it from the start,
shows what it does well, and ends where it stops working. The next tutorial, on
[wavelets](wavelet_analysis.md), continues from there, and the last one compares the three methods
with the HHT on the same signals ([comparison](fourier_wavelet_hht.md)).

The figures come from [demo_fourier.py](demo_fourier.py), and the numbers in the text and in the
solutions from [solutions/fourier_analysis.py](solutions/fourier_analysis.py).

## 1. The idea

Write a signal as a sum of simple pieces whose behaviour is known, here sinusoids
$`\cos(2\pi f t)`$ and $`\sin(2\pi f t)`$. Sinusoids are the natural pieces for linear systems that
do not change with time: such a system maps a sinusoid to a sinusoid of the same frequency, only
scaled and shifted in phase, so describing the input by its sinusoids describes the output at once.
The question is how much of each frequency the signal contains.

## 2. The Fourier series

Let $`x(t)`$ have period $`T`$ and write $`\omega_0=2\pi/T`$. The claim is

```math
x(t)=\frac{a_0}{2}+\sum_{k=1}^{\infty}\Big(a_k\cos k\omega_0 t+b_k\sin k\omega_0 t\Big).
```

**Orthogonality.** Over one period, for integers $`m,n\ge1`$,

```math
\int_0^T\cos m\omega_0 t\,\cos n\omega_0 t\,dt=\frac T2\,\delta_{mn},\qquad
\int_0^T\sin m\omega_0 t\,\sin n\omega_0 t\,dt=\frac T2\,\delta_{mn},\qquad
\int_0^T\cos m\omega_0 t\,\sin n\omega_0 t\,dt=0.
```

These follow from the product formulas, for example
$`\cos m\omega_0 t\cos n\omega_0 t=\tfrac12[\cos(m-n)\omega_0 t+\cos(m+n)\omega_0 t]`$, whose integral over a
period is zero unless $`m=n`$.

**Coefficients.** Multiply the series by $`\cos n\omega_0 t`$ and integrate over a period. Every term
but one vanishes by orthogonality, leaving

```math
a_n=\frac2T\int_0^T x(t)\cos n\omega_0 t\,dt,\qquad
b_n=\frac2T\int_0^T x(t)\sin n\omega_0 t\,dt .
```

**Complex form.** With $`\cos\theta=\tfrac12(e^{i\theta}+e^{-i\theta})`$ the series becomes
$`x(t)=\sum_{k=-\infty}^{\infty}c_k e^{ik\omega_0 t}`$ with $`c_k=\frac1T\int_0^T x(t)e^{-ik\omega_0 t}dt`$,
and $`|c_k|=\tfrac12\sqrt{a_k^2+b_k^2}`$ for $`k\ge1`$. **Parseval's identity** says the power is the
same in both descriptions: $`\frac1T\int_0^T|x|^2dt=\sum_k|c_k|^2`$.

**Example: the square wave.** For $`x(t)=\mathrm{sign}\sin 2\pi t`$ ($`T=1`$) the integral gives
$`b_k=\frac{4}{\pi k}`$ for odd $`k`$ and zero otherwise (Exercise 1), so

```math
x(t)=\frac4\pi\Big(\sin\omega_0 t+\tfrac13\sin3\omega_0 t+\tfrac15\sin5\omega_0 t+\cdots\Big).
```

![partial sums of the Fourier series of a square wave](figures/fourier_series.png)

**The Gibbs phenomenon.** Near the jump the partial sums overshoot, and the overshoot does not
shrink when more terms are added; only the region it occupies does. For a jump of 2 the overshoot
above the level 1 is 0.1823 with harmonics up to 9, 0.1791 up to 49, 0.1790 up to 199 and
0.1790 up to 999. The limit is $`\frac2\pi\mathrm{Si}(\pi)-1=0.1790`$, about 9 % of the jump
(Exercise 2). A sharp edge needs all the harmonics, and a truncated series cannot represent it
without ringing.

## 3. The Fourier transform

A signal that is not periodic can be seen as the limit $`T\to\infty`$. The spacing
$`\Delta f=1/T`$ of the frequencies $`k/T`$ goes to zero and the sum over $`k`$ becomes an integral.
Setting $`X(f)=\lim_{T\to\infty}T\,c_k`$ with $`f=k/T`$ gives the pair

```math
X(f)=\int_{-\infty}^{\infty}x(t)\,e^{-2\pi i f t}\,dt,\qquad
x(t)=\int_{-\infty}^{\infty}X(f)\,e^{2\pi i f t}\,df .
```

$`|X(f)|`$ is the amplitude density at frequency $`f`$ and $`\arg X(f)`$ the phase. The properties
that are used throughout:

| property | in time | in frequency |
|---|---|---|
| linearity | $`ax+by`$ | $`aX+bY`$ |
| shift in time | $`x(t-t_0)`$ | $`X(f)\,e^{-2\pi i f t_0}`$ (the amplitude is unchanged) |
| shift in frequency | $`x(t)\,e^{2\pi i f_0 t}`$ | $`X(f-f_0)`$ |
| scaling | $`x(at)`$ | $`\frac1{\|a\|}X(f/a)`$ |
| convolution | $`(x*h)(t)`$ | $`X(f)\,H(f)`$ |
| product | $`x(t)\,w(t)`$ | $`(X*W)(f)`$ |
| Parseval | $`\int\|x\|^2dt`$ | $`\int\|X\|^2df`$ |

Three pairs are worth knowing: a tone $`\cos 2\pi f_0 t`$ becomes two spikes at $`\pm f_0`$; a
rectangle of width $`T`$ becomes $`T\mathrm{sinc}(fT)`$ (with sinc defined as
$`\sin\pi u/\pi u`$); a Gaussian becomes a Gaussian, wide in one domain when narrow in the other.

**Linearity is the property to keep in mind.** The transform of a sum is the sum of the transforms,
exactly (to $`3\times10^{-13}`$ for two tones in floating point, in the
[comparison](fourier_wavelet_hht.md)). The HHT does not have this property.

## 4. Sampling and the discrete transform

A record of $`N`$ samples taken every $`1/f_s`$ seconds lasts $`T=N/f_s`$. Its discrete Fourier
transform is

```math
X_k=\sum_{n=0}^{N-1}x_n\,e^{-2\pi i kn/N},\qquad k=0,\dots,N-1,
```

the discrete-time Fourier transform of the finite record, sampled at
$`f_k=kf_s/N=k/T`$. It approximates $`f_s\,X(f_k)`$, with $`X`$ the continuous
Fourier transform, only for a signal that is time-limited to the record and
approximately band-limited to $`|f|<f_s/2`$. The bin spacing is therefore $`1/T`$, the
reciprocal of the record length, and no choice of method changes it. A real tone of amplitude $`A`$
on a bin appears as $`|X_k|=AN/2`$, so the amplitude spectrum is plotted as $`2|X_k|/N`$. The fast
Fourier transform (Cooley and Tukey, 1965) computes all $`N`$ values in $`O(N\log N)`$ operations
instead of $`O(N^2)`$.

**Aliasing.** For integer $`m`$, $`e^{2\pi i (f+mf_s)n/f_s}=e^{2\pi i fn/f_s}`$: at the sample times,
frequencies that differ by a multiple of the sampling frequency cannot be told apart. A tone of
frequency $`f`$ therefore appears at its distance to the nearest multiple of $`f_s`$, folded into
$`[0,f_s/2]`$. A 9 Hz tone sampled at 10 Hz appears at 1 Hz, and its samples differ from those of a
1 Hz tone by $`8\times10^{-14}`$, rounding only (Exercise 5). Only frequencies below the Nyquist
frequency $`f_s/2`$ can be represented, and the signal must be low-pass filtered before sampling if
it contains more.

## 5. Leakage and windows

A record of finite length is the infinite signal multiplied by a rectangle, so by the product rule its
spectrum is the true spectrum convolved with the transform of the rectangle, a sinc. If the tone's
frequency falls exactly on a bin, the sinc is sampled at its zeros and all its sidelobes disappear.
If it falls between two bins, they do not, and the energy **leaks** into the neighbouring bins and
loses part of the peak.

![spectra of a tone on a bin and between two bins, with a rectangular and a Hann window](figures/fourier_leakage.png)

A **window** $`w(t)`$ that goes smoothly to zero at both ends reduces the leakage at the price of a
wider main lobe. For a unit tone in 4 s of data at 100 Hz (no zero padding):

| window | peak, tone on a bin | peak, tone between two bins | level at 30 Hz, tone between two bins |
|---|---|---|---|
| rectangular | 1.0000 | 0.6440 | −40.2 dB |
| Hann | 1.0000 | 0.8495 | −130.1 dB |

The loss between bins (the scalloping loss) falls from 36 % to 15 %, and the far leakage from 1 % of
the peak to $`3\times10^{-7}`$ of it. The choice of window is a compromise between the width of the
main lobe and the height of the sidelobes (Harris, 1978).

## 6. Resolution

Two tones closer than about the bin spacing $`1/T`$ cannot be seen as two. It is a property of the
record length, not of the algorithm: **zero padding** interpolates between the same information, and
gives a smoother-looking curve without separating anything.

![two tones 0.4 Hz apart with 1 s, 2 s and 8 s of data](figures/fourier_resolution.png)

Take two equal tones at 5.0 and 5.4 Hz ($`1/\Delta f=2.5`$ s). Whether the spectrum shows two peaks
(zero-padded 16 times) depends on the window and on the record length:

| record length | 1 s | 1.5 s | 1.75 s | 2 s | 2.5 s | 4 s |
|---|---|---|---|---|---|---|
| rectangular | one peak | one peak | two peaks | two peaks | two peaks | two peaks |
| Hann | one peak | one peak | one peak | two peaks | two peaks | two peaks |

So 1/T is a rule of thumb, not a sharp limit: here two peaks first appear at a record length
between 0.6/Δf and 0.7/Δf (rectangular) or between 0.7/Δf and 0.8/Δf (Hann). The relative phase of the tones also matters: with 1.5 s of data and the second
tone's phase at 0, $`\pi/2`$ and $`\pi`$, the rectangular-window spectrum has 1, 2 and 3 local maxima
(Exercise 4). A statement about resolution has to say how a "separation" is detected.

## 7. What Fourier does not say

$`X(f)`$ is a property of the whole record. It says which frequencies are present and not when. Move
a pulse in time and only the phase of $`X`$ changes; reverse a chirp and $`|X|`$ is unchanged
(the largest difference is $`8\times10^{-17}`$ in the [non-linear and non-stationary
tutorial](nonlinear_nonstationary.md)). For a stationary signal this is no loss. For a signal whose
frequency changes, the information is in the phase of $`X`$, which is hard to read.

## 8. The uncertainty principle

How well can a function be localised in time and in frequency at once? Let $`g`$ be real with
$`\int g^2dt=1`$ and define the spreads $`\sigma_t^2=\int t^2g^2dt`$ (about the centre at 0) and
$`\sigma_\omega^2=\int\omega^2|G(\omega)|^2\frac{d\omega}{2\pi}=\int g'(t)^2dt`$ (Parseval, since the
transform of $`g'`$ is $`i\omega G`$). By the Cauchy–Schwarz inequality,

```math
\sigma_t^2\,\sigma_\omega^2=\int(tg)^2dt\int(g')^2dt\ \ge\ \Big(\int t\,g\,g'\,dt\Big)^2 .
```

Integrating by parts, $`\int t\,g\,g'dt=\tfrac12\int t\,(g^2)'dt=-\tfrac12\int g^2dt=-\tfrac12`$ (the boundary
term vanishes for a function that decays), so

```math
\sigma_t\,\sigma_\omega\ \ge\ \tfrac12 ,
```

with equality only for the Gaussian. Numerically the product is 0.5000 for a Gaussian and 0.5131 for
a Hann window (Exercise 6). A signal cannot be both short and narrow-band: this is the
reason for the compromise of the next section, and it limits every linear time-frequency method
(Gabor, 1946).

## 9. The short-time Fourier transform

To see the change of frequency with time, cut the record into short pieces with a window $`w`$
centred at time $`\tau`$ and transform each:

```math
S(\tau,f)=\int x(t)\,w(t-\tau)\,e^{-2\pi i f t}\,dt,
```

and plot $`|S|^2`$, the **spectrogram**. The window length $`L`$ sets one resolution in time, about
$`L`$, and one in frequency, about $`1/L`$, the same everywhere in the plane. The figure shows a
chirp followed by a short burst at 10 s, with three windows.

![spectrograms of a chirp with a burst, for windows of 0.25 s, 1 s and 4 s](figures/fourier_stft_tradeoff.png)

* **0.25 s:** the burst is sharp in time, but the chirp is blurred over several hertz.
* **4 s:** the chirp is a thin line in frequency, but the burst is smeared over about 4 s.
* **1 s:** neither is good.

One window must serve the whole plane, and the uncertainty principle forbids a window that is good
in both. A frequency that moves faster than the window can follow is not tracked, and a pattern
repeating faster than the window, such as the within-cycle frequency change of a distorted wave,
is averaged. The wavelet transform removes the first restriction by letting the window depend on
the frequency.

## 10. Exercises

1. Compute the Fourier coefficients $`b_k`$ of the unit square wave numerically and compare with
   $`4/(\pi k)`$.
2. Find the maximum of the partial sums of the series in section 2 above the level 1, for harmonics up
   to 9, 49, 199 and 999. Compare with $`\frac2\pi\mathrm{Si}(\pi)-1`$.
3. For a unit tone sampled for 4 s at 100 Hz, find the peak of the amplitude spectrum with a
   rectangular and a Hann window, when the tone is on a bin (5 Hz) and half a bin off (5.125 Hz).
   What is the level at 30 Hz for the tone between two bins?
4. For two equal tones at 5.0 and 5.4 Hz, find the shortest record that gives two spectral peaks, with
   a rectangular and with a Hann window. Show that for 1.5 s the answer depends on the relative
   phase.
5. What frequency appears when a tone of 9, 4, 13 or 60 Hz is sampled at 10, 10, 10 and 100 Hz?
   Compare the samples of a 9 Hz and a 1 Hz tone at 10 Hz.
6. Compute $`\sigma_t\sigma_\omega`$ for a Gaussian and for a Hann window and compare with 1/2.

## 11. Solutions

The numbers are from [solutions/fourier_analysis.py](solutions/fourier_analysis.py).

**Exercise 1.** Integrating $`x(t)\sin 2\pi kt`$ over a period gives 1.273240, 0, 0.424413, 0.254648
and 0.181891 for $`k=1,2,3,5,7`$, equal to $`4/(\pi k)`$ for odd $`k`$ and 0 for even $`k`$. Derivation: shifting by half a period multiplies $`\sin2\pi kt`$ by $`(-1)^k`$, so for odd $`k`$ the two half-periods
contribute equally and $`b_k=2\int_0^1\mathrm{sign}(\sin2\pi t)\sin2\pi kt\,dt=4\int_0^{1/2}\sin2\pi kt\,dt=\frac{2(1-\cos\pi k)}{\pi k}=\frac4{\pi k}`$;
for even $`k`$ they cancel.

**Exercise 2.** 0.18233, 0.17911, 0.17899 and 0.17898; the limit is 0.178980. The first maximum of the partial sum lies at a distance of order $`1/K`$ from the jump, and its value
tends to $`\frac2\pi\mathrm{Si}(\pi)`$, with $`\mathrm{Si}(\pi)=\int_0^\pi\sin u/u\,du=1.8519`$ (the script
integrates it numerically).

**Exercise 3.** Peaks: rectangular 1.0000 and 0.6440, Hann 1.0000 and 0.8495. The level at 30 Hz
for the tone between bins: −40.2 dB rectangular, −130.1 dB Hann.

**Exercise 4.** The tones are 0.4 Hz apart. Rectangular: two peaks from 1.75 s. Hann: from 2 s.
At 1.5 s with the rectangular window, the second tone's phase 0, $`\pi/2`$, $`\pi`$ gives 1, 2 and 3
local maxima.

**Exercise 5.** 9 Hz at 10 Hz appears at 1 Hz; 4 Hz at 10 Hz stays at 4 Hz; 13 Hz at 10 Hz appears
at 3 Hz; 60 Hz at 100 Hz appears at 40 Hz. The samples of the 9 Hz and the 1 Hz tone differ by
$`8\times10^{-14}`$, rounding error.

**Exercise 6.** 0.5000 for the Gaussian, 0.5131 for the Hann window; both are at least 1/2.

## 12. References

* J. W. Cooley, J. W. Tukey, "An algorithm for the machine calculation of complex Fourier series," *Math. Comp.* **19**, 297–301 (1965). doi:10.1090/S0025-5718-1965-0178586-1
* F. J. Harris, "On the use of windows for harmonic analysis with the discrete Fourier transform," *Proc. IEEE* **66**(1), 51–83 (1978). doi:10.1109/PROC.1978.10837
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. IEE* **93** (Part III), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
