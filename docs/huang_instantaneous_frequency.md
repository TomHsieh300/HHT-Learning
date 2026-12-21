# Instantaneous Frequency in the HHT Literature: The Issues Raised by Huang et al. (2009)

*Companion to [instantaneous_frequency.md](instantaneous_frequency.md),
[bedrosian.md](bedrosian.md), [imf.md](imf.md),
[analytic_signal.md](analytic_signal.md) and
[hilbert_transform_basics.md](hilbert_transform_basics.md).
中文版：[huang_instantaneous_frequency.zh-TW.md](huang_instantaneous_frequency.zh-TW.md).
All numbers below are printed by [`demo_huang_if.py`](demo_huang_if.py).*

---

## 1. Why you should care

Every Hilbert–Huang analysis ends in the same step: take an IMF, compute an
instantaneous frequency (IF), and put it in the Hilbert spectrum. The standard
recipe for that step is the analytic signal: $`z=x+i\mathcal H\{x\}`$, frequency
$`=\dot\theta/2\pi`$ with $`\theta=\arg z`$. The paper

> N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank,
> "On instantaneous frequency", *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009)

is an extended statement from the HHT authors of what they see as wrong with that
recipe, and of what they propose instead. It does three things:

1. it argues *why* an instantaneous frequency is a legitimate, necessary concept
   (and why Fourier-type definitions cannot supply it);
2. it collects the known limits of the analytic-signal route (Bedrosian, Nuttall,
   amplitude and phase non-uniqueness) and shows how they bite on real data;
3. it proposes an **empirical AM/FM decomposition** (repeated spline envelope
   normalisation) and, on top of it, two new IF methods, **direct quadrature
   (DQ)** and the **normalized Hilbert transform (NHT)**, and compares them with
   the **generalized zero-crossing (GZC)** and **Teager energy operator (TEO)**
   methods.

This tutorial summarises the argument in plain words, states each algorithm as
the paper gives it, **implements every method from scratch in the demo script**
(NumPy only; nothing in `src/` is changed), and runs them on test signals next
to `hht.instantaneous_frequency`.

**How claims are labelled.** *Paper:* marks something the paper states. *Here:*
marks a number produced by `demo_huang_if.py`. Where the two disagree or the
paper is silent, the text says so. The paper's figures and tables are not reproduced;
its speech example ("Hello") needs data that is not available here, but its model function,
Eq. (42), is simple enough to reproduce (Section 5.4).

**Conventions.** The paper calls the plain analytic-signal method "HT"; so do the
tables below (it is `hht.instantaneous_frequency`). Frequencies are in Hz. An
"interior" statistic drops 0.5 s at each end of the record (50 samples for the
Duffing model), because the FFT-based analytic signal and the spline envelopes
all have end effects. Test signals use deliberately non-commensurate frequencies
(10.3 Hz carrier, 1.1 Hz and 0.7 Hz modulation, 10 s at 200 Hz) so that nothing
is periodic in the window.

---

## 2. Motivation: why instantaneous frequency, and what is wrong with the alternatives

### 2.1 The case for IF

*Paper.* In classical wave theory a wave is the real part of $`a\,e^{i\theta}`$
with slowly varying $`a`$ and $`\theta`$, and the frequency and wavenumber are
$`\omega=-\partial\theta/\partial t`$ and $`k=\partial\theta/\partial x`$. Cross
differentiation gives the wave-conservation law $`\partial k/\partial t+\partial\omega/\partial x=0`$,
which already requires frequency to be a differentiable function of time. So the
mathematical case is that frequency *must* be allowed to vary from instant to
instant.

The physical case rests on nonlinear oscillators. For the Duffing equation
$`\ddot x+x+\varepsilon x^3=\gamma\cos\omega t`$ the spring constant
$`1+\varepsilon x^2`$ depends on position, so the frequency changes *within* a
single oscillation (intrawave modulation). The paper's argument is that
Fourier analysis represents the resulting waveform distortion by harmonics, which
are mathematical artefacts with no physical meaning (for water waves they do not
satisfy the dispersion relation), and that the natural description is a single
oscillation with variable frequency. Chirps, speech and any nonlinear system are
named as further examples.

### 2.2 Why other definitions fall short (paper's critique)

| Definition | What the paper says is wrong with it |
|---|---|
| Inverse of the period, $`\omega=1/T`$ (Eq. 6), via zero crossings | needs a whole cycle, so no resolution finer than a period; cannot show intrawave modulation; multiple extrema between zero crossings defeat it (the Rice problem); used only on band-passed data, and band-pass filtering removes the nonlinear structure |
| Hamiltonian / action variable (Eqs. 7–8) | an average over one period; usable only where the dynamical system has a known integrable solution |
| Fourier transform (Eqs. 9–10) | constants over the whole record; physically meaningful only for linear, stationary data |
| Short-time Fourier / wavelet | limited by the uncertainty principle (the paper quotes Gröchenig: "The uncertainty principle makes the concept of an Instantaneous Frequency impossible"); wavelets give uniformly poor frequency resolution and remain tied to harmonics |
| Wigner–Ville distribution (Eqs. 11–12) | inherits Fourier shortcomings; its first moment is *one* mean frequency per instant, unreasonable for multicomponent data such as an orchestra |

The paper's rebuttal of the uncertainty objection is that the principle is a
property of integral transforms, so a frequency defined by *differentiating a
phase* is not bound by it. It also stresses that IF is a different quantity from
a Fourier frequency: the two have no one-to-one correspondence, and a signal
need not have a single-valued IF at all unless it is first reduced to
monocomponent pieces (the role of EMD or wavelet projection).

---

## 3. The analytic-signal route and its limits

### 3.1 Quadrature versus the Hilbert transform

*Paper.* For a monocomponent signal write

```math
x(t)=a(t)\cos\phi(t),\qquad x_q(t)=a(t)\sin\phi(t),
```

where $`x_q`$ is the **quadrature**, defined as a pure 90-degree phase shift of the
carrier only. The IF is then $`\dot\phi`$ (Eq. 2). The difficulty is that this
pair $`[a,\phi]`$ is not unique and cannot be computed directly from the data.
Gabor's proposal removes the ambiguity by using the Hilbert transform
$`y=\mathcal H\{x\}`$ to build the analytic signal
$`z=x+iy=A\,e^{i\theta}`$ with $`A=\sqrt{x^2+y^2}`$ (Eqs. 15–17), for which

```math
\omega(t)=\frac{d\theta}{dt}=\frac{1}{A^2}\bigl(x\,y'-y\,x'\bigr).
```

*Paper.* The canonical pair $`[A,\theta]`$ is a **proxy** for the quadrature pair
$`[a,\phi]`$. They share the real part, but the imaginary parts are in general
different, and only in very simple cases do they coincide. This non-uniqueness
of amplitude and phase is the root of the controversy about IF. Its second claim
is that the mere existence of $`\mathcal H\{x\}`$ for every $`L^p`$ function does
not make the resulting IF meaningful.

### 3.2 A worked example: a signal with a non-zero mean

*Paper (Eqs. 21–23).* For $`x=a+\cos\alpha t`$ the Hilbert transform is
$`\sin\alpha t`$ and the analytic signal is $`a+e^{i\alpha t}`$, a unit circle
centred at $`a`$ in the complex plane. The IF is the angular speed *about the
origin*:

```math
\omega(t)=\frac{\alpha\,(1+a\cos\alpha t)}{1+2a\cos\alpha t+a^2}.
```

(Eq. (23) is printed with $`\sin\alpha t`$ in the numerator;
differentiating the phase gives $`\cos`$, and that is what the numbers below
follow.) Only $`a=0`$ returns $`\alpha`$. The paper concludes that the data must be
monocomponent, locally zero-mean, and symmetric about zero for the analytic
signal to be physically meaningful, conditions that EMD or wavelet projection
supply.

*Here* ($`\alpha=2\pi`$, so a perfect answer is 6.2832 rad/s; first 100 and last
100 samples dropped; "measured" is `hht.instantaneous_frequency`):

| $`a`$ | 0 | 0.3 | 0.5 | 0.9 | 1.5 |
|---|---|---|---|---|---|
| min IF (rad/s), measured | 6.2832 | 4.8333 | 4.1889 | 3.3070 | -12.5355 |
| closed-form min: $`\alpha/(1+a)`$, or $`\alpha/(1-a)`$ if $`a>1`$ | 6.2832 | 4.8332 | 4.1888 | 3.3069 | -12.5664 |
| max IF (rad/s), measured | 6.2832 | 8.9748 | 12.5602 | 61.1532 | 2.5132 |
| closed-form max: $`\alpha/(1-a)`$, or $`\alpha/(1+a)`$ if $`a>1`$ | - | 8.9760 | 12.5664 | 62.8319 | 2.5133 |
| mean IF (rad/s) | 6.2832 | 6.2832 | 6.2832 | 6.2832 | 0.0000 |
| negative samples | 0% | 0% | 0% | 0% | 26.50% |

For $`a<1`$ the minimum $`\alpha/(1+a)`$ is reached at $`\cos\alpha t=1`$ and the
maximum $`\alpha/(1-a)`$ at $`\cos\alpha t=-1`$; for $`a>1`$ the value at
$`\cos\alpha t=-1`$, $`\alpha/(1-a)`$, is negative and the roles swap.
The closed form with $`\cos`$ matches the measurement to $`3\times10^{-12}`$ at
$`a=0`$, $`1.2\times10^{-3}`$ at $`a=0.3`$ and $`6.2\times10^{-3}`$ at $`a=0.5`$
(the larger values at $`a=0.9`$ and $`1.5`$ are finite-difference error at the
sharp peaks); the version with $`\sin`$ is off by 4.6 and 13.7 rad/s at
$`a=0.3`$ and $`0.5`$. The mean IF is $`\alpha`$ as long as the circle encloses the
origin ($`a<1`$) and 0 once it does not ($`a>1`$), where the IF is negative for a
fraction $`1-\arccos(-1/a)/\pi=26.77\%`$ of the time (26.50% measured). This is the
mechanism the paper blames for negative frequencies: it has nothing to do with
Gabor's discarding of negative-frequency Fourier components (the paper calls that
a misunderstanding); it is the phase loop failing to circle the origin. See
[analytic_signal.md](analytic_signal.md) for the complex-plane picture.

### 3.3 Bedrosian and Nuttall

*Paper.* Two theorems state when the Hilbert-transform route is exact.

* **Bedrosian** (Eq. 24): $`\mathcal H\{a(t)\cos\theta(t)\}=a(t)\,\mathcal H\{\cos\theta(t)\}`$
  provided the envelope is the low-pass factor and the carrier the high-pass one:
  $`\hat a(\omega)=0`$ for $`|\omega|>\omega_0`$ and the spectrum of $`\cos\theta`$
  vanishes for $`|\omega|<\omega_0`$. Non-overlapping spectra alone are not enough;
  the order of the two bands matters ([bedrosian.md](bedrosian.md), Section 2).
  The paper's reading: the data must be not merely monocomponent but also
  **narrow band**, otherwise AM contaminates the FM part. An IMF does not satisfy
  this automatically, and, strictly speaking, any local AM variation violates it
  unless the data are band-passed. This is the subject of
  [bedrosian.md](bedrosian.md), which proves the theorem and gives an exact
  error formula.
* **Nuttall** (Eqs. 25–28): even with a fixed carrier, one needs
  $`\mathcal H\{\cos\phi\}=\sin\phi`$ for an *arbitrary* phase function
  $`\phi(t)`$, which Bedrosian does not guarantee. Nuttall's result is that for
  $`x=a\cos\phi`$ with Hilbert transform $`x_h`$ and quadrature $`x_q`$,

```math
E=\int\bigl(x_h(t)-x_q(t)\bigr)^2\,dt
```

is twice the energy of the negative-frequency part of the complex signal
$`x+ix_q`$, so $`E=0`$ is necessary and sufficient for the Hilbert transform to
equal the quadrature. The paper lists three deficiencies of this index: it needs
the (unknown) quadrature spectrum, it is one global number that cannot say *where*
the error occurs, and it is energy-based, so it does not bound the IF error
(Picinbono's point). The paper's conclusion is that its caution about the Hilbert route has a
solid theoretical footing, and that the route is practical only when
the data are reduced to something that meets both conditions, which is what the
normalisation below aims at.

*Here* (Section 5.3): the identity "E = 2 × energy of the negative-frequency part
of $`x+ix_q`$" holds to the printed digits in all four test cases, and $`E`$ is
zero (round-off, below $`3\times10^{-18}`$ of the signal energy) for AM, FM and AM-FM
test signals but $`3.4\times10^{-3}`$ for the intrawave signal, whose phase is
nonlinear.

---

## 4. The methods, as the paper states them (with the implementation choices)

All methods require the data to be reduced to an IMF first; the paper says this
explicitly for every one of them.

### 4.1 Empirical AM/FM decomposition by spline normalisation (Sec. 3.1)

*Paper's algorithm.*

1. Find all local maxima of $`|x(t)|`$ (the absolute value guarantees that the
   normalised data are symmetric about zero).
2. Pass a cubic spline through them: the **empirical envelope** $`e_1(t)`$.
3. Normalise, $`y_1=x/e_1`$ (Eq. 29). Because the spline passes through maxima
   only, it can dip below some data points where the amplitude changes quickly,
   so $`y_1`$ may still exceed 1.
4. Repeat, $`y_n=y_{n-1}/e_n`$ (Eq. 30), until every $`|y_n|\le1`$. Then
   $`F(t)=y_n=\cos\phi(t)`$ is the empirical FM part (unit amplitude), and the
   AM part is $`A(t)=x/F=e_1e_2\cdots e_n`$ (Eqs. 31–33), so
   $`x=A(t)\cos\phi(t)`$.

*Paper's claims.* The envelope is unique, because the extrema are fixed; it is
smoother than the modulus of the analytic signal (which ripples under nonlinear
waveform distortion); it equals the theoretical envelope when one exists in
closed form; two or three passes are typically enough; zero crossings are not
moved. The modulus of the analytic signal could be used as the normaliser
instead, which guarantees no dips below the data, but the paper rejects it
because distorted waveforms give a jagged modulus. It also mentions a monotone
Hermite spline (rejected because its slope is discontinuous).

*Implementation choices* (the paper does not specify them): the cubic spline is
`hht.natural_cubic_spline`; the two end knots take the larger of the end sample
and the nearest maximum; division uses a tiny floor on the envelope; iteration
stops at $`\max|y_n|\le1+10^{-6}`$ (at most 50 passes); the maxima of $`|y|`$ are
taken on the sample grid.

### 4.2 Direct quadrature (DQ, Sec. 3.2)

*Paper.* With $`F=\cos\phi`$ the quadrature follows without any integral
transform:

```math
\sin\phi=\sqrt{1-F^2}\qquad(\text{Eq. 34}),
```

and the phase comes from a four-quadrant inverse tangent (Eq. 35) rather than
from $`\arccos F`$, which only returns angles in $`[0,\pi]`$ and so needs an
extra, error-prone flipping step before unwrapping. The IF is the derivative of
the unwrapped phase, optionally smoothed with a three-point median filter (the
paper's default). Properties claimed: no Hilbert transform, no integral, as local
as a first derivative, exact for any phase function once $`F`$ is perfectly
normalised (hence $`E=0`$ identically). Weaknesses admitted: instability near
the extrema, where $`1-F^2`$ is near zero, and sensitivity to sparse sampling,
for which the paper suggests adding points by a local spline.

*Implementation choices.* Eq. (35) is printed with $`F`$ over
$`\sqrt{1-F^2}`$, which taken literally is $`\cot\phi`$; the code uses the
four-quadrant $`\arctan2(\sin\phi,\cos\phi)`$, which is what the surrounding
text describes. The sign of $`\sin\phi`$ is fixed segment by segment (positive
after a maximum of $`F`$ until the next minimum, negative after a minimum),
$`F`$ is clipped to $`[-1,1]`$ before the square root, differentiation is
`np.gradient`, and the median filter is applied after differentiation. An
optional `up` argument spline-upsamples the data before normalising and
decimates the result, following the paper's sparse-data remedy (8× here).

### 4.3 Normalized Hilbert transform (NHT, Sec. 3.3)

*Paper.* Apply the ordinary Hilbert transform to the empirical carrier $`F`$
instead of to $`x`$. Because $`F`$ has unit amplitude, Bedrosian's condition is
met automatically, and negative IF caused by amplitude minima disappears. The
index

```math
E(t)=\bigl(|z(t)|-1\bigr)^2
```

(Eq. 36), with $`z`$ the analytic signal of $`F`$, measures *locally* how far the
Hilbert transform is from the quadrature (a pair with modulus exactly 1 is a
quadrature pair). The paper attributes the remaining error to two sources: bad
normalisation where the amplitude changes drastically or is tiny, and nonlinear
phase (the Nuttall term). Its verdict: NHT has slightly better numerical
stability than DQ, DQ is more accurate if the data are dense enough.

### 4.4 Teager energy operator (TEO, Sec. 3.4)

*Paper.* For $`x=a\sin\omega t`$ define $`\psi(x)=\dot x^2-x\ddot x`$. Then
$`\psi(x)=a^2\omega^2`$ and $`\psi(\dot x)=a^2\omega^4`$, hence

```math
\omega=\sqrt{\frac{\psi(\dot x)}{\psi(x)}},\qquad a=\frac{\psi(x)}{\sqrt{\psi(\dot x)}}\qquad(\text{Eqs. 38–40}).
```

For AM-FM signals this is only an approximation. Strengths: extreme locality
(about five neighbouring samples), no transform. Weaknesses: it assumes a single
linear harmonic component, so it breaks down for amplitude modulation and worse
for intrawave frequency modulation; it needs band-passed or IMF data. The paper
turns the last weakness into a use: TEO misbehaviour flags nonlinear waveform
distortion.

*Implementation choices.* Central differences (`np.gradient`) applied to $`x`$ and to
$`\dot x`$; samples where the ratio is not positive are returned as 0.

### 4.5 Generalized zero-crossing (GZC, Sec. 3.5)

*Paper.* Treat all zero crossings and local extrema as critical points. Intervals
between them give period estimates of three kinds: four whole-period classes
$`T_{4j}`$ (up crossing to next up crossing, down to down, maximum to maximum,
minimum to minimum; weight 1), two half-period classes $`T_{2j}`$ (zero crossing
to next zero crossing, extremum to next extremum; weight 2) and one
quarter-period class $`T_1`$ (between an extremum and an adjacent zero crossing;
weight 4). At each instant there is exactly one value from each class, and the
mean frequency is the weighted combination in Eq. (41). A standard deviation
across the seven values is also available.

Claims: the most direct and robust definition, local to a quarter wave, no
transforms or derivatives; but it cannot show intrawave modulation or harmonic
distortion, so it returns the same frequency as a sinusoid unless the waveform is
asymmetric. The paper uses GZC as the baseline "mean": any method that disagrees
grossly with it in the mean is deemed wrong.

*Implementation choices.* Eq. (41) is printed as
$`\tfrac1{12}\bigl(1/T_1+\sum 1/T_{2j}+\sum 1/T_{4j}\bigr)`$, and it is correct
when the $`T`$ are the raw lengths of the intervals (quarter, half and whole
period): for a sinusoid of period $`P`$ it gives
$`\tfrac1{12}(4+2\cdot2+4)/P=1/P`$. The weights 4, 2, 1 of the text are already
inside it, because converting an interval to a whole period multiplies it by 4, 2
or 1 and the weight is the same factor, so that weight$`\times`$(1/(factor$`\times T`$))
equals $`1/T`$. The code does exactly this (convert to a whole period, weight 4, 2,
1, divide by the total weight 12), so it follows Eq. (41). The one choice of ours
is that the sum is divided by the weight actually available at each sample, so
that it stays defined near the ends of the record where some intervals do not
exist. Crossings are located by linear interpolation and extrema by a parabola
through three samples.

### 4.6 Other items in the paper

* **The window method.** An unnormalised IMF can be analysed in narrow windows in
  which the amplitude is held within limits; the paper says it improves the result but is only a
  patch, not a true solution, and is hard to implement.
* **AM and FM representations (Sec. 5).** Once $`x=A\cos\phi`$ is separated, one
  can build a Hilbert spectrum of the FM part (the usual one) and a second one
  of the AM part ($`A`$ is itself decomposed by EMD). A beating pair
  $`\cos at+\cos bt=2\cos\frac{a+b}2t\,\cos\frac{a-b}2t`$ (Eqs. 43–44) is then one
  carrier at $`(a+b)/2`$ with a rectified-cosine envelope, rather than two
  components; the paper says the choice between the Fourier and the Hilbert
  description should be made by which is more familiar and revealing, since both
  are correct. See Section 5.6.
* **Ensemble EMD.** EEMD IMFs always contain a little residual noise, which can
  make spline envelopes overshoot; the paper's preliminary advice is to use the
  ordinary analytic signal for EEMD output, with a Hermite or linear spline as
  the next best.
* **Misconceptions about IF (Sec. 6).** A discrete line spectrum and a
  continuous IF are two views of the same data (harmonics versus intrawave
  modulation; beating pair versus AM-FM), not a contradiction; and IF values need
  not coincide with any Fourier frequency.

---

## 5. Experiments

Throughout, "error" is the difference from the known true IF, summarised as an
rms over the interior samples. The two extra rows `NHT8` and `DQ8` run NHT and DQ
on an 8× spline-upsampled copy.

### 5.1 Clean signals

Four signals at $`f_s=200`$ Hz, $`T=10`$ s:

* **AM:** $`(1+0.5\cos2\pi1.1t)\cos2\pi10.3t`$; true IF 10.3 Hz.
* **FM:** $`\cos(2\pi10.3t+3\sin2\pi0.7t)`$; IF $`10.3+2.1\cos2\pi0.7t`$.
* **AM-FM:** the product of the two.
* **Intrawave:** $`\cos(\varphi+0.5\sin\varphi)`$ with $`\varphi=2\pi5t`$; IF
  $`5(1+0.5\cos\varphi)`$, ranging over 2.5–7.5 Hz (a nonlinear waveform).

RMS IF error (Hz):

| method | AM | FM | AM-FM | intrawave |
|---|---|---|---|---|
| HT (plain analytic signal) | < 5e-5 | 0.0001 | 0.0001 | 0.2281 |
| NHT | 0.0023 | 0.0041 | 0.0046 | 0.2281 |
| DQ | 0.3940 | 0.3939 | 0.3956 | **0.0115** |
| GZC | 0.0954 | 0.0472 | 0.1070 | 1.1836 |
| TEO | 0.1752 | 0.2041 | 0.2024 | 0.6570 |
| NHT8 | 0.0059 | 0.0058 | 0.0056 | 0.2289 |
| DQ8 | 0.0107 | 0.0170 | 0.0170 | **0.0070** |

Reading the table honestly:

* On the three narrow-band signals the plain analytic signal is essentially
  exact, because they satisfy Bedrosian's condition (the envelope's highest
  frequency, 1.1 Hz, is far below the carrier). **Normalising does not help
  there; it adds a small error** (0.002–0.005 Hz) from the spline envelope. The
  paper's case for NHT and DQ does not show on well-behaved data.
  This is what the theory predicts, not a counter-example to the paper. Its
  criticism concerns data that break the Bedrosian or Nuttall conditions, and
  those are exactly the cases below (the Duffing model, the intrawave signal)
  where the methods separate. A narrow-band, slowly modulated signal is the
  regime in which the plain analytic signal is already enough (see
  [bedrosian.md](bedrosian.md)); the table therefore checks that these
  implementations do no harm there, not that they win.
* On the intrawave signal the analytic signal and NHT share the same error
  (0.2281 Hz): the signal has unit amplitude already, so normalisation changes
  nothing, and the fault is the nonlinear phase (the Nuttall term). DQ, which
  avoids the Hilbert transform, is accurate (0.0115 Hz, 0.0070 Hz with
  upsampling). This agrees with the paper's argument for DQ.
* GZC averages over quarter waves: good on AM and FM, but on the intrawave
  signal its range is 4.44–6.00 Hz against the true 2.50–7.50 Hz (standard
  deviation 0.75 Hz against 1.77 Hz): it reports the mean (5.03 against 5.00),
  not the modulation, as the paper says.
* **DQ without upsampling is poor on smooth data** (0.39 Hz, about 4% of the
  frequency, at 19.4 samples per cycle). A likely cause, consistent with the sparse-data
  warning in the paper, is that sampled peaks fall short of the true peaks by
  varying amounts, so the normalisation flattens the carrier tops, and
  $`\sqrt{1-F^2}`$ near an extremum amplifies the error (this
  mechanism was not isolated separately; the 8× result below supports it). Eight-fold upsampling
  reduces it to 0.011–0.017 Hz. A sweep over sampling rates is in Exercise 2. So
  the paper's remedy is needed, not optional, at this sampling density.
* TEO errs on all four: a bias of 0.18 Hz even for a pure 10.3 Hz tone (a
  discretisation effect derived in Exercise 3) plus a genuine approximation error
  for AM and a large one for intrawave modulation.

### 5.2 Noise

White Gaussian noise of standard deviation $`\sigma`$ added to the AM-FM signal
(unit-scale amplitude), methods applied directly to the noisy data. RMS error (Hz):

| method | $`\sigma=0.01`$ | $`\sigma=0.05`$ |
|---|---|---|
| HT | 0.2739 | 1.3901 |
| NHT | 0.2744 | 1.4895 |
| DQ | 0.6203 | 2.9357 |
| GZC | **0.1584** | 6.2815 |
| TEO | 0.8820 | 4.2435 |
| NHT8 | 0.5202 | 258.8087 |
| DQ8 | 0.6213 | 93.4618 |

All methods degrade quickly, as expected for any estimate that differentiates a
phase; the paper does not claim noise robustness for them. The spread of failure
is informative: at $`\sigma=0.01`$ GZC is best, but at $`\sigma=0.05`$ the
spurious extrema and zero crossings make it the worst of the five direct methods
(6.3 Hz), and spline upsampling of noisy data is disastrous (tens to hundreds of Hz). In
practice noise has to be dealt with before IF estimation (EEMD, band limiting),
which is also why the paper says its methods apply to IMFs.

### 5.3 Normalisation and the error indices

Largest $`|y_n|`$ after $`n`$ normalisation passes (stopping at $`10^{-6}`$):

| signal | $`\max\|y_1\|`$ | $`\max\|y_2\|`$ | $`\max\|y_3\|`$ | passes | rms error of $`A`$ |
|---|---|---|---|---|---|
| pure tone | 1.0000 | 1.0000 | 1.0000 | 1 | 0.0057 |
| AM | 1.0167 | 1.0000 | 1.0000 | 2 | 0.0060 |
| AM-FM | 1.0147 | 1.0000 | 1.0000 | 2 | 0.0068 |
| intrawave | 1.0000 | 1.0000 | 1.0000 | 1 | 0.0000 |
| Duffing (Sec. 5.4) | - | - | - | 2 | 0.0276 |

The paper's two-to-three passes is confirmed (one or two here), and the first
pass indeed leaves some samples above 1 where the amplitude changes (by up to 1.7% for AM).

The paper's claim that the empirical envelope is smoother than $`|z|`$ depends on
the signal. For the clean AM-FM signal there is nothing to see: $`|z|`$ is exact
(error below $`10^{-4}`$) and the spline envelope is *worse* (0.0068). For the
intrawave signal, with true amplitude 1, the spline envelope is exact while
$`|z|`$ ripples (rms deviation 0.0338, peak-to-peak 0.0555). For the Duffing model
below the empirical envelope's rms error is 0.0276 against 0.1078 for $`|z|`$.

The error indices of Section 3.3 (interior; $`E/\text{energy}`$ is the Nuttall
integral divided by the signal energy, using the *true* quadrature):

| signal | mean $`E_{\rm NHT}(t)`$ | max $`E_{\rm NHT}(t)`$ | Nuttall $`E/\text{energy}`$ |
|---|---|---|---|
| AM | 3.3e-5 | 1.7e-4 | 1.5e-27 |
| FM | 3.8e-5 | 3.4e-4 | 3.4e-19 |
| AM-FM | 3.8e-5 | 3.4e-4 | 2.2e-18 |
| intrawave | 1.1e-3 | 3.1e-3 | 3.4e-3 |

Both indices are near zero where Bedrosian holds and larger for the intrawave
signal, as they should be. But they do not rank the *IF errors*: the Duffing
model's NHT index has mean 0.0465 and maximum 0.364 (large) while its NHT IF
error is only 0.0028 Hz rms, and the AM-FM index of 3.8e-5 coexists with IF error
0.0046 Hz. The paper itself says the index is a necessary-condition guide, not a
measure of IF error; the numbers agree.

### 5.4 The paper's damped chirp Duffing model

This is the paper's validation function, Eq. (42) as read here ($`t=0,1,\dots,1024`$,
sampling rate 1):

```math
x(t)=e^{-t/256}\cos\Bigl(\frac{\pi}{64}\Bigl(\frac{t^2}{512}+32\Bigr)+0.3\sin\Bigl(\frac{\pi}{32}\Bigl(\frac{t^2}{512}+32\Bigr)\Bigr)\Bigr).
```

The true IF is the analytic derivative of the phase (it rises from 0 to a maximum of 0.0496 Hz, with an oscillation). RMS and maximum IF error over the interior
(50 samples dropped at each end):

| method | rms (Hz) | max (Hz) | negative samples |
|---|---|---|---|
| HT | 0.0168 | 0.2454 | 5.73% |
| NHT | 0.0028 | 0.0082 | 0% |
| DQ | **0.0008** | 0.0086 | 0% |
| GZC | 0.0075 | 0.0177 | 0% |
| TEO | 0.0124 | 0.0350 | 0% |
| DQ8 | **0.0002** | 0.0029 | 0% |

Over the whole record the HT IF is negative for 7.4% of the samples and the TEO
returns exactly 0 for 25.1%. In the window $`t=850`$–$`950`$ near the end the rms
errors are HT 0.0316, NHT 0.0047, DQ 0.0015, GZC 0.0117, TEO 0.0185.

![duffing](figures/huangif_duffing.png)

*Top: full record. Bottom: zoom near the end. The truth (black) is hidden under
DQ; HT (red) goes negative; GZC (olive) is nearly flat; TEO (green) is clipped at
zero and overshoots.*

How much intrawave modulation survives? The standard deviation of each IF minus
its 31-sample moving average (interior) is: truth 0.0082, DQ 0.0078, NHT 0.0052,
GZC 0.0002, HT 0.0132, TEO 0.0155. NHT under-modulates (0.0052 against 0.0082)
and GZC reports essentially none, both as the paper describes (it calls the NHT
values insufficiently modulated). GZC's mean is right though: 0.0156 Hz against the true mean
0.0157 Hz.

Amplitude errors (rms against $`e^{-t/256}`$): spline envelope 0.0276, $`|z|`$
0.1078, TEO 0.2242. The analytic-signal modulus ranges from 0.03 to 3.4 times the
true amplitude (to 6.6 over the whole record, where the jump between the two ends
of the record hurts).

**Agreement with the paper.** The ranking of the paper's Figs. 16–20 is
reproduced: DQ best, NHT a clear improvement on HT, HT with negative values near
the end, GZC a stable mean, TEO erratic with zeros. The TEO here is not the worst by
rms (the HT is, 0.0168 against 0.0124), though TEO has the worst amplitude error;
the paper's ratio plots (Figs. 19–20) are not reproduced here.

**The arccosine/arctangent comparison** (paper's Figs. 21–22): without the
segment-sign step, the arccosine-based phase gives rms 0.0262 Hz and 49% negative
IF samples, against 0.0015 Hz for the four-quadrant version (0.0008 Hz with the
median filter), the same conclusion as the paper.

### 5.5 Two components

$`x=\cos2\pi4t+0.5\cos2\pi16.3t`$. Applied to the raw sum (truth taken as the
larger 4 Hz component), no method is usable: rms errors HT 4.77, GZC 8.46, TEO
15.72, DQ 23.49, NHT 45.76 Hz; HT is negative for 21.8% of the samples. After
EMD splits it into two IMFs the picture changes (rms Hz):

| IMF | HT | NHT | DQ | GZC | TEO |
|---|---|---|---|---|---|
| 1 (16.3 Hz) | 0.0829 | 0.0768 | 0.8227 | **0.0460** | 0.7043 |
| 2 (4 Hz) | 0.0312 | 0.0312 | 0.0463 | **0.0175** | 0.1225 |

This is the paper's premise (monocomponent first), demonstrated. The IMF-level
errors are small for HT, NHT and GZC; DQ without upsampling suffers on IMF 1
(12 samples per cycle).

### 5.6 A beating pair (paper's Eqs. 43–44)

$`\cos2\pi9t+\cos2\pi11t=2\cos2\pi10t\,\cos2\pi t`$. Run through the empirical
AM/FM split (2 passes), the carrier $`F`$ has IF median 10.0023 Hz, with 234 of
1800 interior samples more than 1 Hz away: spikes where the envelope $`|2\cos2\pi t|`$
touches zero and the carrier changes sign. Their phase jumps of $`\pi`$ push the mean
up to 11.0000 Hz (unwrapping counts them as advances), which is why the *median* is
the honest summary. The empirical AM has 20 maxima over the whole record at mean spacing
0.4984 s (2.006 Hz): the rectified cosine peaks twice per beat period. Its rms
difference from $`|2\cos2\pi t|`$ is 0.0184. The plain analytic signal of the raw sum
is 10 Hz almost everywhere but swings between $`-44.58`$ and 60 Hz at the nulls
(1.72% of the samples negative).

![beating](figures/huangif_beating.png)

*Top: the data and the empirical AM (rectified cosine, with the shallow spline
minima). Bottom: the IF of the empirical carrier, blue, against the plain analytic
signal of the sum, red.*

So the same data can be described as two Fourier lines (9 and 11 Hz) or as a
10 Hz carrier with a 1 Hz rectified envelope. The paper's position is that both are
correct. The numbers show the second description is computable, at the price of
$`\pi`$ phase jumps.

![normalization](figures/huangif_normalization.png)

*The empirical AM/FM split of the AM-FM test signal: spline envelope through the
maxima of $`|x|`$ (top), first normalisation (middle; a few samples exceed 1),
carrier after two passes and the product envelope (bottom).*

---

## 6. Paper's claims against the reproduced results

| Paper's claim | Status here |
|---|---|
| Analytic-signal IF gives negative or wild values on data that break Bedrosian/Nuttall | reproduced on the Duffing model (5.7% negative) and the constant-offset example; not on the clean narrow-band signals, where it is exact |
| NHT removes negative IF and improves on HT | reproduced (Duffing: 0% negative, rms 0.0168 to 0.0028); on clean signals NHT is slightly worse than HT |
| DQ is the most accurate | reproduced on Duffing (0.0008 Hz) and intrawave (0.0115 Hz); **not** on smooth data at about 19 samples per cycle unless spline upsampling is used |
| DQ needs an arctangent, not an arccosine, and a median filter helps | reproduced (49% negative samples without the quadrant step; 0.0015 to 0.0008 with the median) |
| TEO fails with amplitude and waveform distortion | reproduced (intrawave 0.6570 Hz; zeros on the Duffing model); TEO also carries a finite-difference bias of $`\sin(\omega\Delta)/\Delta`$ |
| GZC is a robust mean but shows no intrawave detail | reproduced (Duffing mean 0.0156 versus 0.0157; intrawave std 0.75 versus 1.77) but it is the worst direct method at $`\sigma=0.05`$ |
| Spline envelope is smoother and better than $`\|z\|`$ | reproduced on Duffing and on intrawave, not on a clean AM-FM signal |
| Normalisation converges in two or three passes | reproduced (one or two) |
| Energy-based error indices are only a guide, not an IF error | consistent with the numbers |
| Printed formulas (23), (35), (41) | (23) and (35) need the corrections noted in 3.2 and 4.2 to match the text and the numbers; (41) is correct as printed |

---

## 7. What this means for HHT

1. **Use the plain analytic signal for well-formed IMFs.** On narrow-band IMFs it
   is exact, and the normalised methods add small errors. This repository's
   `hht.instantaneous_frequency` is that choice.
2. **When the waveform is nonlinear or the amplitude has deep minima, compare
   with DQ.** The Duffing and intrawave cases show the failure mode (negative IF,
   systematic error from the Nuttall term). Spline-upsample first (8× here)
   unless the data have many tens of samples per cycle (the paper's own caveat).
3. **Check Bedrosian and Nuttall indices, but do not read them as IF errors.**
   $`E(t)=(|z|-1)^2`$ for the normalised carrier is a cheap local flag for
   suspicious regions.
4. **GZC is a good sanity baseline** for the *mean* frequency of an IMF; the paper
   uses it that way.
5. **Negative IF is a symptom**, not a Gabor artefact: either multiple extrema
   between zero crossings or amplitude changes that break Bedrosian. It is a
   sign the data are not an IMF, or that normalisation is warranted.
6. **IF is not the Fourier frequency.** Do not expect a line spectrum to match the
   IF values; harmonics and intrawave modulation are two descriptions of one
   waveform.

---

## 8. Exercises

1. For $`x=a+\cos\alpha t`$ derive the analytic-signal IF of Eq. (23) and show
   that its minimum and maximum are $`\alpha/(1+a)`$ and $`\alpha/(1-a)`$. For
   which $`a`$ is the IF negative somewhere, what fraction of the time, and
   what is its mean?
2. Derive $`\sin\phi=\sqrt{1-F^2}`$ and explain why the sign of $`\sin\phi`$ must
   be supplied separately. Using the printed numbers, compare arccosine and
   arctangent phase recovery, then describe how DQ accuracy changes with the
   number of samples per cycle and what the 8× upsampling remedy achieves.
3. For $`x=\cos\omega t`$ show $`\psi(x)=\omega^2`$ and $`\psi(\dot x)=\omega^4`$. Then show
   that with central differences (`np.gradient`) the TEO returns
   $`\sin(\omega\Delta)/\Delta`$ instead of $`\omega`$ ($`\Delta`$ the sample interval),
   and compare with the measured values at several sampling rates. How does TEO
   behave for an AM signal?
4. Using the GZC weights, show that for a pure sinusoid each class gives the same
   frequency, and explain why on the intrawave signal GZC returns only the mean.
   Quote the measured ranges.
5. Why can the first normalisation pass leave $`|y_1|>1`$, and why does the second
   pass converge? Use the measured values $`\max|y_1|`$ for the AM and AM-FM
   signals.
6. For the beating pair $`\cos2\pi9t+\cos2\pi11t`$ write the AM/FM form, state
   what the empirical decomposition should return, and explain why the mean IF
   of the carrier is 11 Hz while its median is 10 Hz.

---

## 9. Solutions

### Exercise 1

With $`y=\mathcal H\{x\}=\sin\alpha t`$ (a constant has zero Hilbert transform),
$`z=a+\cos\alpha t+i\sin\alpha t=a+e^{i\alpha t}`$. Then
$`\omega=(x\,y'-y\,x')/A^2`$ with $`x=a+\cos\alpha t`$, $`x'=-\alpha\sin\alpha t`$,
$`y'=\alpha\cos\alpha t`$:

```math
x\,y'-y\,x'=\alpha\bigl(a\cos\alpha t+\cos^2\alpha t+\sin^2\alpha t\bigr)=\alpha\,(1+a\cos\alpha t),
\qquad A^2=1+2a\cos\alpha t+a^2 .
```

Write $`c=\cos\alpha t`$ and $`g(c)=\alpha(1+ac)/(1+2ac+a^2)`$. Its derivative with
respect to $`c`$ is $`\alpha a(a^2-1)/(1+2ac+a^2)^2`$, so for $`|a|<1`$ the function is
monotone decreasing in $`c`$ (for $`a>0`$): the extremes are at $`c=\pm1`$, giving
the minimum $`g(1)=\alpha/(1+a)`$ and the maximum $`g(-1)=\alpha/(1-a)`$. For $`a>1`$ the
function is increasing (away from the pole at $`c=-(1+a^2)/2a`$, which lies outside
$`[-1,1]`$), so $`g(-1)=\alpha/(1-a)<0`$ is the minimum and $`g(1)`$ the maximum.

The IF is negative where $`1+ac<0`$, that is $`c<-1/a`$, possible only if $`a>1`$. Then
the fraction of time is the share of the cycle with $`\cos\alpha t<-1/a`$, namely
$`1-\arccos(-1/a)/\pi`$. The mean of $`\dot\theta`$ over a period is $`2\pi`$ times the
winding number of $`z`$ about the origin divided by the period, so it is $`\alpha`$ for
$`a<1`$ (the circle encloses the origin) and 0 for $`a>1`$.

Measured ($`\alpha=2\pi`$; table in Section 3.2): for $`a=0.5`$ the IF ranges over
4.1889–12.5602 rad/s against $`\alpha/(1+a)=4.1888`$ and $`\alpha/(1-a)=12.5664`$; for
$`a=1.5`$ it ranges over $`-12.5355`$ to 2.5132 (closed form $`-12.5664`$, 2.5133), with mean 0.0000 and
negative 26.50% of the time against $`1-\arccos(-2/3)/\pi=26.77\%`$ (the shortfall is
the 100 samples dropped at each end and finite sampling). Only $`a=0`$ returns exactly $`\alpha`$.

### Exercise 2

With $`x=A\cos\phi`$ and a normalised carrier $`F=\cos\phi`$, $`\sin^2\phi=1-F^2`$, so
$`|\sin\phi|=\sqrt{1-F^2}`$. The square root returns only the nonnegative branch,
whereas $`\sin\phi`$ is positive when $`F`$ is falling and negative when it is rising,
so the sign must come from the monotonic segment of $`F`$ (the demo uses the extrema
of $`F`$ to switch). An arccosine alone returns angles in $`[0,\pi]`$, the same
ambiguity.

Measured on the AM-FM signal ($`f_s=200`$ Hz): arccosine rms error 14.2019 Hz with
50.06% negative samples (the unwrapped phase does not increase); arctangent 0.7974 Hz;
arctangent plus the three-point median filter 0.3956 Hz.

DQ rms error for pure FM versus sampling rate (carrier 10.3 Hz, Hz):

| $`f_s`$ | samples per cycle | DQ raw | DQ + median | DQ + median, 8× upsampling | NHT |
|---|---|---|---|---|---|
| 400 | 38.8 | 0.5761 | 0.3023 | 0.0104 | 0.0012 |
| 200 | 19.4 | 0.7964 | 0.3939 | 0.0170 | 0.0041 |
| 100 | 9.7 | 1.1225 | 0.6045 | 0.0414 | 0.0107 |
| 60 | 5.8 | 1.3855 | 0.6069 | 0.1325 | 0.0810 |
| 40 | 3.9 | 4.9453 | 4.4953 | 0.5139 | 0.0633 |

The error grows steadily as the sampling gets sparser; the median filter halves it;
upsampling the data by an interpolating spline before normalising removes most of
it (0.3939 to 0.0170 at 19.4 samples per cycle). In these tests NHT is the more
stable of the two on smooth data, which matches the paper's remark that NHT is slightly
more stable numerically. The mechanism is the near-extremum behaviour of
$`\sqrt{1-F^2}`$: an error $`\epsilon`$ in $`F`$ near $`F=1`$ becomes a phase error of
order $`\sqrt{2\epsilon}`$.

### Exercise 3

With $`x=\cos\omega t`$: $`\dot x=-\omega\sin\omega t`$, $`\ddot x=-\omega^2\cos\omega t`$,
so $`\psi(x)=\omega^2\sin^2\omega t+\omega^2\cos^2\omega t=\omega^2`$. Applying $`\psi`$
to $`\dot x`$ (amplitude $`\omega`$, frequency $`\omega`$) gives $`\omega^2\cdot\omega^2=\omega^4`$, so
$`\sqrt{\psi(\dot x)/\psi(x)}=\omega`$.

With central differences, each differentiation multiplies a sinusoid of frequency
$`\omega`$ by $`\omega s`$ with $`s=\sin(\omega\Delta)/(\omega\Delta)`$ instead of $`\omega`$.
Hence $`\psi(x)=\omega^2s^2`$ and $`\psi(\dot x_{\rm est})=\omega^4s^4`$, and the
estimate is $`\omega s=\sin(\omega\Delta)/\Delta`$. Measured IF for a 3 Hz tone: 2.99556 Hz at
200 Hz sampling, 2.92944 at 50 Hz, 2.57518 at 20 Hz, equal to the prediction
$`\sin(2\pi\,3\Delta)/(2\pi\Delta)`$ to the printed five digits (2.99556, 2.92944,
2.57518). The 0.18 Hz error of the 10.3 Hz tone at 200 Hz in Section 5.1 is the
same bias.

For a damped tone $`e^{-\gamma t}\cos\omega t`$ the continuous operator returns
$`\sqrt{\omega^2+\gamma^2}`$: with $`\gamma=0.5`$, 3.00106 Hz; the measured mean 2.9966 Hz is that
minus the 200 Hz discretisation bias ($`-0.00444`$ Hz).

For AM, TEO is only approximate. An AM 1 Hz, $`m=0.5`$ signal on 10 Hz gives IF
between 9.7102 and 9.8850 Hz (rms error 0.1613 Hz) at 200 Hz sampling; at 2000 Hz,
where the discretisation bias nearly vanishes, the TEO IF still ranges over
9.8556–10.0523 Hz (rms error 0.0474 Hz), an error that is genuinely due to the
amplitude modulation. The plain analytic signal gives 5.1e-13 rms on the same signal.

### Exercise 4

Take $`x=\sin\omega t`$ with period $`T=2\pi/\omega`$. Up crossings occur every $`T`$, as
do down crossings, maxima and minima, so each of the four $`T_{4j}`$ gives $`1/T`$.
Zero crossings alternate up/down at spacing $`T/2`$, and extrema alternate at $`T/2`$,
so the two $`T_{2j}`$ (half-period class, converted by 2) give $`1/T`$. Extremum
to adjacent crossing takes $`T/4`$, so the quarter class converted by 4 gives $`1/T`$.
With weights 4, 2, 1 and counts 1, 2, 4 the total weight is 12, and the weighted
mean is $`(4+2\cdot2+4)/(12\,T)=1/T`$, the right frequency. (Measured on a pure 10.3 Hz
tone: rms error 0.0020 Hz, max 0.0030 Hz.)

GZC only measures time between critical points. A signal with intrawave modulation
(here $`\cos(\varphi+0.5\sin\varphi)`$, whose IF swings between 2.5 and 7.5 Hz) has
extrema and crossings that are only mildly displaced from those of a sinusoid at
5 Hz, so every interval is close to the mean period. Measured: true IF range
2.500–7.500 Hz (standard deviation 1.7678), GZC 4.444–6.002 Hz (mean 5.0282,
standard deviation 0.7546), DQ 2.541–7.459 Hz (mean 5.0000, standard deviation
1.7584). GZC recovers the mean and loses most of the modulation; DQ keeps nearly all of it.

### Exercise 5

The spline passes through the *sampled* maxima of $`|y|`$. Between knots a cubic spline
can dip below the data, especially where the amplitude changes quickly, and the knots
themselves are only the sampled peaks, not the continuous ones, so some samples of
$`y_1=x/e_1`$ exceed 1. Measured: $`\max|y_1|=1.0167`$ (AM) and 1.0147 (AM-FM).

At the knots of pass 1, $`|y_1|=1`$ exactly, so the overshoot lies only between knots and
is small. In the second pass the envelope $`e_2`$ is therefore within about 0.02 of 1, so the pass only has to remove

an error of order 0.017; what remains is of second order, and the overshoot after it is below $`10^{-6}`$: $`\max|y_2|=1.0000`$ in both cases (2 passes). A pure tone and the intrawave signal,
whose amplitude is already constant, need one pass (1.0000). The amplitude recovered
as $`e_1e_2`$ has rms error 0.0060 (AM) and 0.0068 (AM-FM), which is the price of using
a spline through sampled peaks.

### Exercise 6

$`\cos2\pi9t+\cos2\pi11t=2\cos2\pi10t\,\cos2\pi t`$ (sum-to-product, with
$`(a+b)/2=10`$ Hz and $`(a-b)/2=1`$ Hz in Hz). An AM/FM split with unit-amplitude
carrier is $`A=|2\cos2\pi t|`$ and $`F=\mathrm{sgn}(\cos2\pi t)\cos2\pi10t`$: the
envelope has to be positive, so the sign of the cosine is moved into the carrier,
which flips by $`\pi`$ at each zero of $`\cos2\pi t`$ (twice per second).

Measured: 2 normalisation passes; the empirical AM has 20 maxima over the whole record,
spacing 0.4984 s (2.006 Hz) and differs from $`|2\cos2\pi t|`$ by 0.0184 rms; the carrier's
IF is 10.0023 Hz at the median with 234 of 1800 samples more than 1 Hz from 10 Hz (the
spikes at the sign flips). Each flip is a phase jump of $`\pi`$, i.e. $`\pm1/2`$ cycle; the
unwrapping resolves every one as $`+\pi`$, adding $`2\times\tfrac12=1`$ cycle per second to the
average slope of the phase, so the mean IF is 11.0000 Hz (its printed value) while the
typical value, the median, is the carrier 10 Hz. The plain analytic signal of the
raw sum is also 10 Hz except at the nulls, where it swings from $`-44.58`$ to 60 Hz
(1.72% of the samples negative).

---

## 10. References

* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
* N. E. Huang, Z. Shen, S. R. Long, M. C. Wu, H. H. Shih, Q. Zheng, N.-C. Yen, C. C. Tung, H. H. Liu, "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992). doi:10.1109/5.135376
* P. Maragos, J. F. Kaiser, T. F. Quatieri, "Energy separation in signal modulations with application to speech analysis," *IEEE Trans. Signal Process.* **41**(10), 3024–3051 (1993). doi:10.1109/78.277799
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946).
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995).
