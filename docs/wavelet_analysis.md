# Wavelet Analysis: A Window That Follows the Frequency

[繁體中文](wavelet_analysis.zh-TW.md)

The [short-time Fourier transform](fourier_analysis.md) looks at the signal through one window for
every frequency, and the uncertainty principle then forces a single compromise between time and
frequency resolution. The wavelet transform makes the window depend on the frequency. This tutorial
derives the continuous transform with the Morlet wavelet, shows what its resolution is, and where
it stops being enough. [The comparison](fourier_wavelet_hht.md) puts it next to Fourier and the HHT.

The figures come from [demo_wavelet.py](demo_wavelet.py), the code of the transform is in
[_tfr.py](_tfr.py), and the numbers in the solutions come from
[solutions/wavelet_analysis.py](solutions/wavelet_analysis.py).

## 1. The motivation

A signal often contains slow oscillations that last long and fast events that last briefly. To
resolve two slow oscillations that are close in frequency a long window is needed; to place a fast
click in time a short one is needed. A fixed window serves one of them. The remedy is to use a
long window for low frequencies and a short one for high frequencies: the same shape, stretched.

## 2. The continuous wavelet transform

Take a function $`\psi(u)`$, the **mother wavelet**, with zero mean and concentrated near $`u=0`$.
Stretch it by a scale $`s>0`$ and move it to time $`\tau`$, and define

```math
W(s,\tau)=\int_{-\infty}^{\infty}x(t)\,\frac1s\,\psi^{*}\!\Big(\frac{t-\tau}{s}\Big)\,dt ,
```

the correlation of the signal with the stretched and shifted wavelet. The factor $`1/s`$ is a
normalisation chosen below. The function $`\psi`$ must be **admissible**,
$`\int|\Psi(\omega)|^2/|\omega|\,d\omega<\infty`$ (with $`\Psi`$ its Fourier transform), which requires
$`\Psi(0)=0`$, zero mean. Then the signal can be recovered from its transform (Grossmann and Morlet,
1984), so no information is lost.

## 3. The Morlet wavelet and the meaning of scale

The wavelet used here is a complex sinusoid under a Gaussian:

```math
\psi(u)=\pi^{-1/4}\,e^{i\omega_0 u}\,e^{-u^2/2},\qquad
\Psi(\omega)=\sqrt2\,\pi^{1/4}\,e^{-(\omega-\omega_0)^2/2}\quad(\text{up to a negligible part at }\omega<0).
```

Its mean is $`\Psi(0)\propto e^{-\omega_0^2/2}`$, which for $`\omega_0=6`$ is $`1.5\times10^{-8}`$ of the
peak: admissible for every practical purpose. The wavelet at scale $`s`$ has the transform
$`\Psi(s\omega)`$, a bump centred at $`\omega=\omega_0/s`$, so **the scale corresponds to the
frequency**

```math
f=\frac{\omega_0}{2\pi s},\qquad s=\frac{\omega_0}{2\pi f}.
```

For $`\omega_0=6`$, 0.5, 1, 2 and 4 Hz correspond to scales 1.910, 0.955, 0.477 and 0.239 s, and the
frequency response of each peaks at exactly these frequencies (Exercise 1).

![the Morlet wavelet for centre frequencies 0.5, 1 and 2 Hz, and its frequency response](figures/wavelet_morlet.png)

## 4. The resolution

The squared modulus of $`\psi(t/s)/s`$ is a Gaussian $`\propto e^{-t^2/s^2}`$ of standard deviation
$`\sigma_t=s/\sqrt2`$, and $`|\Psi(s\omega)|^2`$ is a Gaussian in $`\omega`$ of standard deviation
$`\sigma_\omega=1/(\sqrt2\,s)`$ about its centre. Written for the frequency $`f`$ at which the wavelet is used,

```math
\sigma_t=\frac{\omega_0}{2\sqrt2\,\pi f},\qquad
\sigma_f=\frac{\sigma_\omega}{2\pi}=\frac{f}{\sqrt2\,\omega_0},\qquad
\frac{\sigma_f}{f}=\frac1{\sqrt2\,\omega_0}=0.1179\ \ (\omega_0=6).
```

The product $`2\pi\sigma_t\sigma_f=\sigma_t\sigma_\omega=\tfrac12`$, the minimum of the
[uncertainty principle](fourier_analysis.md). What changes with frequency is the shape of the
box:

| frequency | 0.5 Hz | 1 Hz | 2 Hz | 4 Hz | 8 Hz |
|---|---|---|---|---|---|
| time spread $`\sigma_t`$ | 1.351 s | 0.675 s | 0.338 s | 0.169 s | 0.084 s |
| frequency spread $`\sigma_f`$ | 0.059 Hz | 0.118 Hz | 0.236 Hz | 0.471 Hz | 0.943 Hz |
| $`\sigma_f/f`$ | 0.118 | 0.118 | 0.118 | 0.118 | 0.118 |

The relative frequency resolution is the same at every frequency, a **constant-Q** analysis, with
$`Q=f/\sigma_f=\sqrt2\,\omega_0=8.5`$. Low frequencies are resolved finely in frequency and coarsely
in time; high frequencies the other way round. A larger $`\omega_0`$ gives a finer frequency
resolution and a coarser time resolution at every frequency.

## 5. Computing it with the FFT

The transform is a convolution, and the Fourier transform turns a convolution into a product
([the properties](fourier_analysis.md)). So for each scale,

```math
W(s,\cdot)=\mathcal F^{-1}\Big[X(\omega)\,\Psi(s\omega)\Big],
```

where $`X`$ is the transform of the signal, which is computed once. `cwt` in [_tfr.py](_tfr.py) does
this for a list of frequencies; its cost is one inverse FFT per frequency.

**A detail that changes the answer: normalisation.** Suppose the wavelet is multiplied by $`\sqrt s`$
(so that every scale has the same energy) instead of being used as it is. A pure tone of angular
frequency $`\omega_t`$ then gives $`|W|\propto\sqrt s\,e^{-(s\omega_t-\omega_0)^2/2}`$, which is no longer
largest at $`s=\omega_0/\omega_t`$. Put $`u=s\omega_t/\omega_0`$ ($`u=1`$ is the intended scale); the maximum of
$`\tfrac12\ln u-\tfrac12\omega_0^2(u-1)^2`$ satisfies $`u(u-1)=1/(2\omega_0^2)=0.0139`$, so $`u=1.0138`$ and the
ridge sits at $`0.986f`$, 1.4 % too low for $`\omega_0=6`$: 0.043 Hz at 3 Hz. The code uses the transform
without the factor $`\sqrt s`$, for which a tone gives the same peak value at every scale and the ridge is at
$`f`$.

## 6. An example

The signal is a 1 Hz tone, a 6 Hz tone of half the amplitude, and a click (a Gaussian pulse 0.01 s wide) at
10 s. The figure shows two spectrograms and the wavelet transform.

![the 1 Hz and 6 Hz tones with a click, seen by two STFT windows and by the wavelet transform](figures/wavelet_scalogram.png)

With a 0.25 s window the click is a thin vertical line and the tones are blurred; with a 4 s window
the tones are fine lines and the click is smeared over seconds. The wavelet transform shows both:
the tones as lines (the 1 Hz one thinner on the logarithmic axis) and the click as a spike that narrows
toward high frequencies. In numbers, the standard deviation in time of the response to a unit
sample at 10 s is

| | 1 Hz | 2 Hz | 4 Hz | 8 Hz |
|---|---|---|---|---|
| Morlet wavelet | 0.675 s | 0.338 s | 0.169 s | 0.084 s |

and for the STFT, at 4 Hz, 0.034 s with a 0.25 s window, 0.140 s with 1 s and 0.564 s with 4 s: the
same at every frequency (Exercise 3). The wavelet's response is proportional to $`1/f`$, as in the
table of section 4.

## 7. The edges of the record

A wavelet near the end of the record is partly outside it. If the data are taken to be zero outside,
the transform is too small there. For a unit tone at 1.37 Hz (scale 0.697 s) in 30 s of data,
padded with zeros, $`|W|`$ relative to its value in the middle is

| distance from the start | 0 s | 0.25 s | 0.5 s | 1 s | 1.5 s | 2 s | 3 s |
|---|---|---|---|---|---|---|---|
| $`\|W\|`$ relative to the middle | 0.507 | 0.645 | 0.767 | 0.925 | 0.984 | 0.998 | 1.000 |

It is half the right value at the edge and recovers within about three scales. The region where
this matters, whose size grows with the scale, is the **cone of influence**. Other padding
choices (circular, as the FFT does by default, or reflection) give different artefacts at the edge.

## 8. Reading a frequency off the transform

The **ridge**, the scale of the largest $`|W|`$ at each time, gives a frequency estimate. The estimate
is limited to the grid of frequencies unless the maximum is refined: `ridge` in [_tfr.py](_tfr.py)
fits a parabola through the maximum and its two neighbours. Without this, the error is the
grid spacing over $`\sqrt{12}`$, an artefact of the computation and not of the method. Whatever the
refinement, the ridge answers with the frequency of the wavelet that fits best, a
spread over $`\sigma_f`$ in frequency and $`\sigma_t`$ in time. A frequency that changes faster
than that is averaged.

## 9. Discrete wavelets and multiresolution

The continuous transform is redundant: neighbouring scales and times carry overlapping information.
Choosing the scales $`2^j`$ and the shifts $`k2^j`$ gives a non-redundant transform that can be computed in
$`O(N)`$ operations. The simplest one is the **Haar** transform. In one step, replace each pair of
samples by their average and their difference, both divided by $`\sqrt2`$:

```math
a_k=\frac{x_{2k}+x_{2k+1}}{\sqrt2},\qquad d_k=\frac{x_{2k}-x_{2k+1}}{\sqrt2}.
```

Repeating on the averages gives details at scales 2, 4, 8, …, and a final coarse average. The
operation is orthonormal: for 64 random samples, the energy of the signal and of its coefficients is
53.51425124636668 and 53.51425124636667, and the reconstruction from the coefficients reproduces the
signal to $`9\times10^{-16}`$. A step in the signal affects one detail coefficient per level: for a step
between samples 20 and 21 of 64 there is one non-zero detail coefficient in each of the levels with 32, 16 and 8 coefficients.

![Haar details of a noisy step](figures/wavelet_haar.png)

This is the basis of compression and of denoising by thresholding (Daubechies, 1992; Mallat, 2008).
The Haar wavelet is discontinuous; smoother families (Daubechies, symlets) exist, with the same
structure.

## 10. What wavelets do not change

* **The transform is linear**: the transform of a sum is the sum of the transforms. That is an
  advantage (components do not interact), and a limit: a distorted wave is described by its
  fundamental and its harmonics, each in its own band, as with the Fourier transform (see the
  [comparison](fourier_wavelet_hht.md)).
* **The basis is chosen in advance.** The width of the Morlet wavelet, $`\omega_0`$, is a choice, and
  so is the mother wavelet itself. The data do not choose.
* **The product of the resolutions is at least 1/2.** The wavelet changes the shape of the box
  with frequency, not its area.

## 11. Exercises

1. For $`\omega_0=6`$, find the scale for 0.5, 1, 2 and 4 Hz and check numerically that the frequency
   response of the wavelet of that scale peaks at that frequency.
2. Measure $`\sigma_t`$ and $`\sigma_f`$ of the wavelets for 0.5, 1, 2, 4 and 8 Hz and check
   the formulas of section 4.
3. Compare the time spread of the response to a click at 1, 2, 4 and 8 Hz for the wavelet transform,
   and at 4 Hz for STFT windows of 0.25, 1 and 4 s.
4. Verify for 64 random samples that the Haar transform preserves energy and is exactly invertible,
   and count the non-zero detail coefficients produced by a step.
5. Measure the edge effect for a 1.37 Hz tone in 30 s of data padded with 10 s of zeros on each side.

## 12. Solutions

The numbers are from [solutions/wavelet_analysis.py](solutions/wavelet_analysis.py).

**Exercise 1.** $`s=\omega_0/(2\pi f)`$ is 1.9099, 0.9549, 0.4775 and 0.2387 s; the peak of the response
is at 0.5000, 1.0000, 2.0000 and 4.0000 Hz.

**Exercise 2.** The table of section 4. $`2\pi\sigma_t\sigma_f=0.5000`$ at every frequency, and
$`\sigma_f/f=0.1179=1/(\sqrt2\cdot6)`$.

**Exercise 3.** Wavelet: 0.675, 0.338, 0.169 and 0.084 s at 1, 2, 4 and 8 Hz, halving when the
frequency doubles. STFT at 4 Hz: 0.034, 0.140 and 0.564 s for the windows of 0.25, 1 and 4 s.

**Exercise 4.** The two energies agree to the last digits shown, the largest reconstruction error is
$`8.9\times10^{-16}`$, and a step gives one non-zero detail coefficient on each of the three levels.

**Exercise 5.** The table of section 7; the scale is 0.697 s and the amplitude has recovered to
within 0.2 % after 2 s, about three scales.

## 13. References

* A. Grossmann, J. Morlet, "Decomposition of Hardy functions into square integrable wavelets of constant shape," *SIAM J. Math. Anal.* **15**(4), 723–736 (1984). doi:10.1137/0515056
* I. Daubechies, *Ten Lectures on Wavelets*, CBMS-NSF Regional Conference Series in Applied Mathematics **61**, SIAM (1992). doi:10.1137/1.9781611970104
* S. Mallat, *A Wavelet Tour of Signal Processing: The Sparse Way*, 3rd ed., Academic Press (Elsevier). ISBN 978-0-12-374370-1
