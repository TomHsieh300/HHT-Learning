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

## 2. The method in plain steps

Before the definition, here is what the transform does, with nothing but multiplication and addition.

**The symbols first.** $`t`$ is the time axis of the signal, in seconds. $`\tau`$ (tau) says **where** the
measurement is made: the time on the signal's axis at which the centre of the packet is put. "$`\tau=10`$ s" means that the packet sits
on the signal around the 10 s mark and only the data near 10 s take part. Changing $`\tau`$ slides the packet along the
time axis, like moving a cursor; it is a position in time and has nothing to do with the frequency of the signal. The
**scale** $`s`$ says **what size** the packet has (a larger $`s`$ is a longer, slower packet), and it is tied to a
frequency by $`s=\omega_0/(2\pi f)`$, so "the 1 Hz wavelet" is the packet tuned to 1 Hz oscillations.

**One measurement, in three moves.** Take a short wave packet, the wavelet: a few oscillations under a bell-shaped
envelope.

1. Put its centre at time $`\tau`$ on the signal.
2. At every instant, multiply the signal's value by the packet's value (the packet is nearly zero away from $`\tau`$,
   so only the neighbourhood of $`\tau`$ counts).
3. Add up all the products. The sum is one number, a **coefficient**.

![the same measurement, with the 1 Hz wavelet at tau = 10 s, on four signals: wavelet over signal, and the product](figures/wavelet_one.png)

The figure does this for four signals. The top row shows the signal (grey) and the packet (blue, real part only for now), the
bottom row their product, green where it is positive and red where it is negative; the sum is the green area minus the red area. Call this sum $`a`$.

- **The signal oscillates like the packet** (1 Hz, crests line up with the packet's crests): where the packet is positive the
  signal is positive, where it is negative the signal is negative, so every product is positive. The sum is large,
  $`a=0.9414`$.
- **The signal is faster** (3 Hz): the signal changes sign several times inside each lobe of the packet, so green and red
  areas appear in equal amounts and cancel, $`a=0.0000`$. A slower signal cancels in the same way.
- **The signal is constant**: the packet has as much positive as negative area (its mean is zero), so the products cancel,
  $`a=3\times10^{-8}`$.
- **The signal is 1 Hz but a quarter period late** (a sine instead of a cosine): the crests no longer line up and the sum of
  the cosine packet is again $`a=0.0000`$, although the oscillation is there. That is why a second packet, shifted by a quarter
  period, is used next.

A coefficient therefore answers one question: *how much of this oscillation is in the signal, around $`\tau`$?*

**Two numbers, not one.** The Morlet wavelet is complex: a cosine packet (real part) and a sine packet
(imaginary part). The coefficient is then complex, $`W=a+ib`$, where $`a`$ is the match with the cosine
packet and $`b`$ the match with the sine packet. The modulus $`|W|=\sqrt{a^2+b^2}`$ is the amount of the oscillation,
whatever its phase; the angle of $`W`$ is the phase. A real wavelet alone would make the answer rise and fall as
the crests of the signal move past the crests of the packet (the fourth signal of the figure, the sine, has $`a=0`$ and $`b=-0.9414`$: all
of the match is in the sine packet). For $`x(t)=\cos2\pi t`$ and the 1 Hz wavelet
(scale 0.9549 s), computed from the definition by a sum on a 100 Hz grid:

| $`\tau`$ | 10 s | 10.25 s | 10.5 s | 10.75 s |
|---|---|---|---|---|
| $`W`$ | $`+0.9414`$ | $`+0.9414\,i`$ | $`-0.9414`$ | $`-0.9414\,i`$ |
| real part | $`+0.9414`$ | 0 | $`-0.9414`$ | 0 |
| modulus $`\|W\|`$ | 0.9414 | 0.9414 | 0.9414 | 0.9414 |

The real part alone oscillates and vanishes twice per cycle; the modulus is steady and the phase of $`W`$ advances by a
quarter turn every quarter period, a tone of frequency 1 Hz. The value 0.9414 is $`\sqrt2\,\pi^{1/4}/2`$: the
peak of the wavelet's frequency response, times one half because a cosine is half of a complex tone.

**Where the frequency comes from.** A wavelet does not measure a frequency; it *has* one. The packet of scale $`s`$
oscillates at a fixed rate, $`f=\omega_0/(2\pi s)`$ (the "1 Hz wavelet" goes through one oscillation per second), and a
coefficient says only how well the signal matches *that* oscillation. The frequency of the signal is read from the **label of
the wavelet that matches best**, like trying a set of tuning forks on a sound and noting which one rings.

![the same 1 Hz cosine tried with wavelets of 0.5, 1, 2 and 4 Hz at tau = 10 s: wavelet over signal, and the product](figures/wavelet_bank.png)

The figure tries wavelets of 0.5, 1, 2 and 4 Hz on the same 1 Hz cosine at $`\tau=10`$ s. (The packets are drawn with
equal height; the coefficient also has the factor $`1/s`$ of section 3.) The moduli are $`7\times10^{-8}`$, 0.9414, 0.0105 and
$`4\times10^{-5}`$. A packet slower than the signal (0.5 Hz) finds the signal changing sign inside each of its lobes, and the
products cancel. A packet faster than the signal (2 Hz, 4 Hz) is so short that the signal changes little across it, and a
constant cancels as well because the packet has zero mean (a constant signal gives $`2.9\times10^{-8}`$ with the 1 Hz wavelet). Only the
packet of 1 Hz fits, so the largest modulus belongs to the 1 Hz wavelet and the reading is: *near 10 s the signal oscillates at about 1 Hz.*

Do this at every $`\tau`$ and for a whole grid of wavelet frequencies and the result is $`|W|`$ as a function of time and frequency; the
frequency at each time is that of the largest $`|W|`$ (section 9). The reading has a limited precision, because a wavelet also
answers a little to frequencies near its own, over the width $`\sigma_f`$ of section 5. The word "frequency" therefore
means here the frequency of the best-fitting wavelet, a label found by trying, and not a derivative of a phase as it is in the HHT.
That is how the transform tells frequencies apart: each wavelet is a filter that lets one band through.

**Slide, then change the size.** Repeat the measurement at every $`\tau`$: the sequence of coefficients is a curve
$`|W(\tau)|`$ for this wavelet, high where the signal contains that oscillation and low elsewhere.
Then stretch the wavelet (a larger **scale** $`s`$ makes a slower and longer packet), repeat, and stack the curves
as rows of an image, one row per frequency. The image is the **scalogram**.

![a 1 Hz and a 4 Hz wavelet on a signal that changes from 1 Hz to 4 Hz, the two rows of coefficients, and the stacked rows](figures/wavelet_how.png)

In the figure the signal is 1 Hz for 10 s and then 4 Hz. The 1 Hz wavelet (blue) gives a high modulus in the first
half and a low one in the second; the 4 Hz wavelet (red) does the opposite. The transitions are gradual because
the wavelet has a width, which is the subject of section 5. At the two ends the wavelet sticks out of the record
(section 8).

**The whole algorithm**, for a signal sampled at $`f_s`$:

1. choose the frequencies $`f_1,\dots,f_M`$ to look at (often spaced geometrically) and the parameter $`\omega_0`$;
2. for each $`f_m`$ compute the scale $`s_m=\omega_0/(2\pi f_m)`$ and sample the wavelet $`\psi^{*}(t/s_m)/s_m`$;
3. slide it along the signal, multiplying and summing at every $`\tau`$ (a convolution): this is row $`m`$ of $`W`$;
4. display $`|W|`$ as an image of time against frequency.

Step 3 costs one multiply-add per wavelet sample and per $`\tau`$; section 6 shows how the FFT does it faster.
The same coefficient computed by the FFT route and by the sum of this section agree to six digits.

## 3. The continuous wavelet transform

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

**Why a wave packet can describe a signal.** The Fourier transform writes a signal as a sum of sinusoids,
each lasting for ever, so it says which frequencies are present but not when. A wave packet is a sinusoid
that starts and stops smoothly (the bell-shaped envelope), so it has a place in time as well as a frequency. The
signal can be written as a sum of such packets for two reasons.

1. *Each row of $`W`$ is the signal seen through a band.* The wavelet of scale $`s`$ has a Fourier transform that is a
   bump around one frequency $`f`$ (section 4), so the product with the signal's transform keeps
   only the part of the signal near $`f`$ (and only positive frequencies, which is why $`W`$ is complex). Row $`s`$ of $`W`$ is that
   part of the signal: an oscillation near $`f`$ whose amplitude and phase change slowly with $`\tau`$. An oscillation of this kind
   is a train of overlapping packets placed at successive $`\tau`$.
2. *The bands cover all the frequencies.* On a geometric grid of frequencies the bumps overlap and their sum is nearly
   constant, so adding the rows adds back the whole spectrum, with the same factor $`C`$ at every frequency. The
   signal is then twice the real part of the sum of the rows, divided by $`C`$ (the factor 2 undoes the loss of the negative
   frequencies, and $`C=\sqrt{2\pi}\sum_m\Psi(s_m\omega)`$ is computed in [_tfr.py](_tfr.py), `rebuild`).

![a signal made of a 1 Hz tone, a 4 Hz burst and a short pulse; three of its rows; and the sum of the 82 rows](figures/wavelet_rebuild.png)

The figure does it. The signal is a 1 Hz tone, a smooth 4 Hz burst around 20 s and a short pulse at 8 s. The 1 Hz row (blue)
contains the tone and the 4 Hz row (red) the burst, each at the time where it occurs; the pulse is spread over several rows
and appears only briefly in each. The sum of the 82 rows, from 0.25 to 15 Hz in steps of 5 %, differs from
the signal by 0.0011 rms between 3 s and 37 s, against 0.743 for the signal itself (the largest difference is 0.0033). So the
description by packets loses nothing: it is a change of coordinates from time $`t`$ to the pair (time $`\tau`$, frequency
$`f`$).

Three limits come with this. The packets have zero mean, so a constant cannot be built from them: adding 1 to the signal
leaves the rebuilt mean at 0.0008 instead of 1 (the discrete transform of section 10 adds a separate scaling function for the
mean). Only the frequencies inside the grid are rebuilt. And the description is *redundant*: the 82 rows have 82 times as many numbers as the
signal, and neighbouring packets overlap and carry the same information. The Haar transform of section 10 is the version
with no redundancy.

## 4. The Morlet wavelet and the meaning of scale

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

## 5. The resolution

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

**Compared with the windowed Fourier transform.** "Cut out a window and take its FFT" is how the short-time Fourier
transform is computed, but what it computes is an inner product with a packet:

```math
S(\tau,f)=\int x(t)\,w(t-\tau)\,e^{-i2\pi ft}\,dt=\int x(t)\,\overline{\big[w(t-\tau)\,e^{i2\pi ft}\big]}\,dt ,
```

where the kernel in brackets, a window $`w`$ times a sinusoid of the frequency being tested, is a wave packet (a Gabor atom). The
measurement is therefore the same as in section 2: place a packet at $`\tau`$, multiply with the signal, add. The sum is the coefficient; nothing is
transformed afterwards (`tests/test_tfr.py` checks that a value of the STFT of [_tfr.py](_tfr.py) equals this sum). The difference is in how the packet
changes with the frequency. In the STFT the window $`w`$ has one fixed length and only the oscillation inside it changes, so that a
high frequency fits many oscillations in the window and a low frequency fewer than one. In the wavelet transform the envelope and
the oscillation are stretched together, so that the number of oscillations inside the packet is the same at every frequency. For a Gaussian
window the two kernels are equal at one frequency; they differ in whether the window changes with the frequency.

| | windowed Fourier (STFT) | wavelet (Morlet) |
|---|---|---|
| window length | one value for all frequencies | $`\propto1/f`$ |
| oscillations inside the window | many at high frequency, few at low frequency | the same number at every frequency |
| time spread $`\sigma_t`$ | the same at every frequency (0.140 s for a 1 s window, at 1, 2, 4 and 8 Hz) | 0.675, 0.338, 0.169, 0.084 s at 1, 2, 4, 8 Hz |
| frequency spread $`\sigma_f`$ | the same at every frequency | $`\propto f`$, with $`\sigma_f/f`$ constant |
| resolution box | one shape, everywhere | the shape changes with $`f`$, the area stays at its minimum |
| what has to be chosen | the window length, for all frequencies at once | $`\omega_0`$, the shape of the packet |

The consequence is that an STFT has to compromise. A window short enough to follow a fast change cannot separate slow
oscillations in frequency, and a window long enough to separate them smears the fast change. The wavelet transform makes that
compromise differently at each frequency: fine in frequency where the oscillations are slow, fine in time where they are fast. For a
signal with both slow oscillations and brief events this is the natural choice. Neither method adapts to the data, and
both are linear in the signal; the comparison on the same signals is in [fourier_wavelet_hht.md](fourier_wavelet_hht.md).

## 6. Computing it with the FFT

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
$`\tfrac12\ln u-\tfrac12\omega_0^2(u-1)^2`$ satisfies $`u(u-1)=1/(2\omega_0^2)=0.0139`$, so $`u=\bigl(1+\sqrt{1+2/\omega_0^2}\bigr)/2=1.0137`$ and the
ridge sits at $`0.9865f`$, 1.35 % too low for $`\omega_0=6`$: 0.041 Hz at 3 Hz. The code uses the transform
without the factor $`\sqrt s`$, for which a tone gives the same peak value at every scale and the ridge is at
$`f`$.

## 7. An example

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
table of section 5.

## 8. The edges of the record

A wavelet near the end of the record is partly outside it. If the data are taken to be zero outside,
the transform is too small there. For a unit tone at 1.37 Hz (scale 0.697 s) in 30 s of data,
padded with zeros, $`|W|`$ relative to its value in the middle is

| distance from the start | 0 s | 0.25 s | 0.5 s | 1 s | 1.5 s | 2 s | 3 s |
|---|---|---|---|---|---|---|---|
| $`\|W\|`$ relative to the middle | 0.507 | 0.645 | 0.767 | 0.925 | 0.984 | 0.998 | 1.000 |

It is half the right value at the edge and recovers within about three scales. The region where
this matters, whose size grows with the scale, is the **cone of influence**. Other padding
choices (circular, as the FFT does by default, or reflection) give different artefacts at the edge.

## 9. Reading a frequency off the transform

The **ridge**, the scale of the largest $`|W|`$ at each time, gives a frequency estimate. The estimate
is limited to the grid of frequencies unless the maximum is refined: `ridge` in [_tfr.py](_tfr.py)
fits a parabola through the maximum and its two neighbours. Without this, the RMS error is the
grid spacing over $`\sqrt{12}`$ (the error itself can reach half the spacing), an artefact of the computation and not of the method. Whatever the
refinement, the ridge answers with the frequency of the wavelet that fits best, a
spread over $`\sigma_f`$ in frequency and $`\sigma_t`$ in time. A frequency that changes faster
than that is averaged.

## 10. Discrete wavelets and multiresolution

The continuous transform is redundant: neighbouring scales and times carry overlapping information.
Choosing the scales $`2^j`$ and the shifts $`k2^j`$ gives a non-redundant transform, computable in
$`O(N)`$ operations, only for wavelets built to be orthonormal on that grid (Haar, Daubechies); sampling
the Morlet transform on the same grid does not give an orthonormal basis. The simplest one is the **Haar** transform. In one step, replace each pair of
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

## 11. What wavelets do not change

* **The transform is linear**: the transform of a sum is the sum of the transforms. That is an
  advantage (components do not interact), and a limit: a distorted wave is described by its
  fundamental and its harmonics, each in its own band, as with the Fourier transform (see the
  [comparison](fourier_wavelet_hht.md)).
* **The basis is chosen in advance.** The width of the Morlet wavelet, $`\omega_0`$, is a choice, and
  so is the mother wavelet itself. The data do not choose.
* **The product of the resolutions is at least 1/2.** The wavelet changes the shape of the box
  with frequency, not its area.

## 12. Exercises

1. For $`\omega_0=6`$, find the scale for 0.5, 1, 2 and 4 Hz and check numerically that the frequency
   response of the wavelet of that scale peaks at that frequency.
2. Measure $`\sigma_t`$ and $`\sigma_f`$ of the wavelets for 0.5, 1, 2, 4 and 8 Hz and check
   the formulas of section 5.
3. Compare the time spread of the response to a click at 1, 2, 4 and 8 Hz for the wavelet transform,
   and at 4 Hz for STFT windows of 0.25, 1 and 4 s, and for a 1 s window at all four frequencies.
4. Verify for 64 random samples that the Haar transform preserves energy and is exactly invertible,
   and count the non-zero detail coefficients produced by a step.
5. Measure the edge effect for a 1.37 Hz tone in 30 s of data padded with 10 s of zeros on each side.
6. For $`x(t)=\cos2\pi t`$ compute the coefficient of the 1 Hz wavelet at $`\tau=10,10.25,10.5,10.75`$ s directly from
   the definition (a sum on the sampled signal), and the modulus for wavelets of 0.5, 1, 2 and 4 Hz at $`\tau=15`$ s.
   Compare with the FFT computation.
7. Add the rows of the complex transform of the signal of section 3 (82 frequencies from 0.25 to 15 Hz in steps of 5 %), divide by $`C`$,
   take twice the real part, and measure the difference from the signal. Repeat with 1 added to the signal.

## 13. Solutions

The numbers are from [solutions/wavelet_analysis.py](solutions/wavelet_analysis.py).

**Exercise 1.** $`s=\omega_0/(2\pi f)`$ is 1.9099, 0.9549, 0.4775 and 0.2387 s; the peak of the response
is at 0.5000, 1.0000, 2.0000 and 4.0000 Hz.

**Exercise 2.** The table of section 5. $`2\pi\sigma_t\sigma_f=0.5000`$ at every frequency, and
$`\sigma_f/f=0.1179=1/(\sqrt2\cdot6)`$.

**Exercise 3.** Wavelet: 0.675, 0.338, 0.169 and 0.084 s at 1, 2, 4 and 8 Hz, halving when the
frequency doubles. STFT at 4 Hz: 0.034, 0.140 and 0.564 s for the windows of 0.25, 1 and 4 s. With the 1 s window the spread is 0.140 s at 1, 2, 4 and 8 Hz alike.

**Exercise 4.** The two energies agree to the last digits shown, the largest reconstruction error is
$`8.9\times10^{-16}`$, and a step gives one non-zero detail coefficient on each of the three levels.

**Exercise 5.** The table of section 8; the scale is 0.697 s and the amplitude has recovered to
within 0.2 % after 2 s, about three scales.

**Exercise 6.** The table of section 2: $`|W|=0.9414`$ at the four times, with $`W`$ running through
$`+0.9414,\ +0.9414i,\ -0.9414,\ -0.9414i`$; the other wavelets give $`1.4\times10^{-8}`$, 0.9414, 0.0105 and $`3.8\times10^{-5}`$. The FFT
computation gives 0.941396 and 0.010458 for the 1 Hz and 2 Hz wavelets, the same six digits as the sum. For the four signals of the
figure at $`\tau=10`$ s, $`(a,b)`$ is $`(+0.9414,0)`$, $`(0,0)`$, $`(0,0)`$ and $`(0,-0.9414)`$ for the 1 Hz cosine, the 3 Hz cosine, the constant and the 1 Hz sine.

**Exercise 7.** The sum of the rows differs from the signal by 0.0011 rms between 3 s and 37 s (the signal's rms is 0.7428; the largest
difference is 0.0033). With 1 added, the mean of the signal is 1.000 and the mean of the rebuilt signal 0.0008: the constant is lost.

## 14. References

* A. Grossmann, J. Morlet, "Decomposition of Hardy functions into square integrable wavelets of constant shape," *SIAM J. Math. Anal.* **15**(4), 723–736 (1984). doi:10.1137/0515056
* I. Daubechies, *Ten Lectures on Wavelets*, CBMS-NSF Regional Conference Series in Applied Mathematics **61**, SIAM (1992). doi:10.1137/1.9781611970104
* S. Mallat, *A Wavelet Tour of Signal Processing: The Sparse Way*, 3rd ed., Academic Press (Elsevier). ISBN 978-0-12-374370-1
