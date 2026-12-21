# The Analytic Signal: Complex Representation of a Real Signal

*Companion to [hilbert_transform_basics.md](hilbert_transform_basics.md),
[hilbert_transform.md](hilbert_transform.md), [bedrosian.md](bedrosian.md) and
[instantaneous_frequency.md](instantaneous_frequency.md).
中文版：[analytic_signal.zh-TW.md](analytic_signal.zh-TW.md).
All numbers below are printed by [`demo_analytic_signal.py`](demo_analytic_signal.py).*

---

## 1. Why a complex signal

A real signal $`x(t)`$ has a Fourier transform $`\hat x(\omega)=\int x(t)e^{-i\omega t}dt`$ with the symmetry

```math
\hat x(-\omega)=\overline{\hat x(\omega)} .
```

The negative-frequency half is the complex conjugate of the positive-frequency half, so it carries no
information of its own. For $`N`$ real samples the DFT has $`N`$ real degrees of freedom, and
bins $`k=N/2+1,\dots,N-1`$ are mirror images of bins $`1,\dots,N/2-1`$. Measured on a
white-noise record with $`N=2048`$: $`\max_k|X[N-k]-\overline{X[k]}|=3.4\times10^{-14}`$.

A real tone shows the cost of this redundancy. $`\cos(\omega_0t+\theta)`$ is the sum of two
counter-rotating complex exponentials,

```math
\cos(\omega_0t+\theta)=\tfrac12e^{i(\omega_0t+\theta)}+\tfrac12e^{-i(\omega_0t+\theta)},
```

and the quantity we want, the amplitude $`1`$ and the phase $`\omega_0t+\theta`$, is read off only
if we keep **one** of them: $`e^{i(\omega_0t+\theta)}`$ has modulus $`1`$ and argument
$`\omega_0t+\theta`$. The idea of the **analytic signal** is to do this for every
signal at once: discard the negative frequencies, double the positive ones (so that the real part
is still $`x`$), and obtain a complex signal

```math
z(t)=x(t)+i\,y(t),\qquad y=\mathcal H\{x\},
```

whose modulus and argument are the natural candidates for an instantaneous amplitude and phase.
This tutorial derives $`z`$ from first principles, proves its properties, shows where the
amplitude/phase reading is exact and where it is not, and covers the discrete (FFT) version.
The Hilbert transform on its own is the subject of
[hilbert_transform_basics.md](hilbert_transform_basics.md); the sampling and end-effect details of
the discrete transform are in [hilbert_transform.md](hilbert_transform.md).

**Conventions.** $`\hat x(\omega)=\int x(t)e^{-i\omega t}dt`$,
$`x(t)=\frac1{2\pi}\int\hat x(\omega)e^{i\omega t}d\omega`$. $`\mathrm{sgn}(\omega)`$ is $`1,\,0,\,-1`$ for
$`\omega>0,\,=0,\,<0`$, and $`U(\omega)=\tfrac12\bigl(1+\mathrm{sgn}\,\omega\bigr)`$ is the unit step (with
$`U(0)=\tfrac12`$). The Hilbert transform $`\mathcal H`$ has Fourier multiplier $`-i\,\mathrm{sgn}(\omega)`$, so
$`\mathcal H\{\cos\omega_0t\}=\sin\omega_0t`$ for $`\omega_0>0`$; in the time domain
$`\mathcal H\{x\}(t)=\frac1\pi\,\mathrm{PV}\!\int\frac{x(s)}{t-s}\,ds`$.

---

## 2. Construction

### 2.1 In the frequency domain

**Definition.** The analytic signal of a real $`x`$ is the complex signal whose spectrum is

```math
\hat z(\omega)=2\,U(\omega)\,\hat x(\omega)=\bigl(1+\mathrm{sgn}\,\omega\bigr)\hat x(\omega),
```

that is: the positive-frequency half of $`\hat x`$ doubled, the negative half removed, and the
$`\omega=0`$ component kept once. Equivalently

```math
z(t)=\frac1{\pi}\int_0^{\infty}\hat x(\omega)\,e^{i\omega t}\,d\omega ,
```

where a point mass of $`\hat x`$ at $`\omega=0`$ (a constant part of $`x`$) is counted once, not doubled.

### 2.2 Equivalence with $`x+i\mathcal H\{x\}`$

**Claim.** $`z=x+i\,\mathcal H\{x\}`$, i.e. $`\mathrm{Re}\,z=x`$ and $`\mathrm{Im}\,z=\mathcal H\{x\}`$.

*Proof.* In one direction, take $`x+i\mathcal H\{x\}`$ and transform it. Its spectrum is

```math
\hat x(\omega)+i\bigl(-i\,\mathrm{sgn}\,\omega\bigr)\hat x(\omega)=\bigl(1+\mathrm{sgn}\,\omega\bigr)\hat x(\omega)=2U(\omega)\hat x(\omega),
```

which is the definition. Conversely, start from the definition and read off the two parts of
$`z`$. The spectrum of $`\bar z`$ is $`\overline{\hat z(-\omega)}=2U(-\omega)\,\overline{\hat x(-\omega)}=2U(-\omega)\hat x(\omega)`$,
using the symmetry of section 1. Hence

```math
\widehat{\mathrm{Re}\,z}=\tfrac12\bigl(\hat z+\widehat{\bar z}\bigr)=\bigl(U(\omega)+U(-\omega)\bigr)\hat x(\omega)=\hat x(\omega),
```

because $`U(\omega)+U(-\omega)=1`$, and

```math
\widehat{\mathrm{Im}\,z}=\frac1{2i}\bigl(\hat z-\widehat{\bar z}\bigr)=\frac{U(\omega)-U(-\omega)}{i}\,\hat x(\omega)=\frac{\mathrm{sgn}\,\omega}{i}\,\hat x(\omega)=-i\,\mathrm{sgn}(\omega)\,\hat x(\omega),
```

the Hilbert multiplier. $`\blacksquare`$

In the time domain the same statement reads $`z=x*\bigl(\delta+\tfrac{i}{\pi t}\bigr)`$: the analytic
signal is $`x`$ convolved with a complex kernel whose real part is a unit impulse and whose
imaginary part is the Hilbert kernel $`1/(\pi t)`$.

Numerically (`demo_analytic_signal.py`, S1; $`N=2048`$ white noise, `hht.analytic_signal`):
$`\max|z-\mathrm{ifft}(h\hat x)|=0`$ with the weights $`h=1+\mathrm{sgn}`$,
$`\max|\mathrm{Re}\,z-x|=1.3\times10^{-15}`$, $`\max|\mathrm{Im}\,z-\mathcal H x|=1.3\times10^{-15}`$, and the fraction of the energy of $`z`$ at negative frequencies is
$`4.6\times10^{-32}`$.

---

## 3. Properties and proofs

### 3.1 The spectrum is one-sided

$`\hat z(\omega)=2U(\omega)\hat x(\omega)=0`$ for $`\omega<0`$ by construction. Conversely, a complex
signal whose spectrum vanishes for $`\omega<0`$ is called **analytic**. This is the defining
property: everything below follows from it.

### 3.2 The real part is the signal; the imaginary part is determined by it

$`\mathrm{Re}\,z=x`$ was proved in section 2.2. The stronger statement is a uniqueness result.

> **Proposition (uniqueness of the one-sided extension).** If $`w`$ is a complex signal with
> $`\mathrm{Re}\,w=x`$ and $`\hat w(\omega)=0`$ for $`\omega<0`$, then $`w=z`$ (up to an additive
> imaginary constant, which is invisible for $`w\in L^2`$).

*Proof.* $`\hat x=\tfrac12(\hat w(\omega)+\overline{\hat w(-\omega)})`$. For $`\omega>0`$ the
second term involves $`\hat w`$ at $`-\omega<0`$, which is zero, so $`\hat w(\omega)=2\hat x(\omega)`$.
For $`\omega<0`$, $`\hat w(\omega)=0`$ by hypothesis. The single point $`\omega=0`$ is
irrelevant for $`w\in L^2`$ (for a signal with a constant part, only $`\mathrm{Re}\,\hat w(0)=\hat x(0)`$
is fixed, which is the imaginary-constant freedom). So $`\hat w=2U\hat x=\hat z`$. $`\blacksquare`$

So there is exactly one way to complete a real signal to a complex signal without
negative frequencies, and it is $`z=x+i\mathcal H\{x\}`$. Numerically (S6), adding a negative-frequency
term $`0.3e^{-i2\pi\,2t}`$ to $`z`$ changes $`\mathrm{Re}\,z`$ by $`0.30`$, so the result is no longer a
completion of $`x`$.

### 3.3 $`|z|\ge|x|`$, and when equality holds

Since $`|z|^2=x^2+(\mathcal H x)^2`$,

```math
|z(t)|\ \ge\ |x(t)|,\qquad\text{with equality at }t\text{ if and only if }\ \mathcal H\{x\}(t)=0 .
```

Equality everywhere would force $`\mathcal H x\equiv0`$, i.e. $`i\,\mathrm{sgn}(\omega)\hat x=0`$, so $`\hat x`$ is
supported at $`\omega=0`$: $`x`$ is a constant (and $`x=0`$ if $`x\in L^2`$). In particular **every
non-constant signal has points where $`|z|>|x|`$**: $`|z|`$ is an envelope that touches $`|x|`$ only where
the quadrature component crosses zero. For $`x=\cos\omega_0t`$, $`\mathcal H x=\sin\omega_0t`$ vanishes at the
extrema of $`x`$, where $`|z|=|x|=1`$, and $`|z|`$ is $`1`$ everywhere.

Measured (S1): for white noise ($`N=2048`$), $`|z|\ge|x|`$ at every sample with
$`\min(|z|-|x|)=9.6\times10^{-9}`$; for $`\cos 2\pi\,8t`$, $`|z|=1.000000`$ throughout and at
$`t=0.3125`$ s, where $`\mathcal H x=7.7\times10^{-17}`$, $`|z|-|x|=0`$; for the constant $`3`$, $`\mathcal H x=0`$ and
$`|z|=|x|=3`$.

### 3.4 Idempotence

Since $`\mathrm{Re}\,z=x`$, "take the real part, then form the analytic signal" is the identity:

```math
\mathcal A\{\mathrm{Re}\,z\}=\mathcal A\{x\}=z ,
```

where $`\mathcal A`$ denotes the analytic-signal operator. The converse is also useful: *any* complex signal with a one-sided spectrum is the analytic
signal of its own real part (by the proposition of 3.2). Measured: $`\max|\mathcal A\{\mathrm{Re}\,z\}-z|=1.5\times10^{-15}`$ (S1).

### 3.5 Sum, scaling, derivative, shift, reversal

All of these follow from the fact that $`\mathcal A`$ is multiplication of the spectrum by the fixed function
$`2U(\omega)`$, and from the uniqueness proposition.

| Operation on $`x`$ | Effect on $`z`$ | Reason |
|---|---|---|
| $`x+y`$ | $`z_x+z_y`$ | multiplier is linear |
| $`\alpha x`$, $`\alpha`$ real | $`\alpha z`$ | multiplier is linear |
| $`x'`$ | $`z'`$ | $`2U(\omega)\,i\omega\hat x=i\omega\,\hat z`$ |
| $`x(t-t_0)`$ | $`z(t-t_0)`$ | multiplier commutes with $`e^{-i\omega t_0}`$ |
| $`x(ct)`$, $`c>0`$ | $`z(ct)`$ | spectrum is stretched but positive frequencies stay positive |
| $`x(ct)`$, $`c<0`$ | $`\overline{z(ct)}`$ | positive frequencies of $`x(ct)`$ come from the negative frequencies of $`x`$ |
| $`\mathrm{Re}(e^{i\alpha}z)=\cos\alpha\,x-\sin\alpha\,\mathcal H x`$ | $`e^{i\alpha}z`$ | $`e^{i\alpha}z`$ is one-sided; apply the uniqueness proposition |

The last row says that rotating the phasor by a constant angle gives the analytic signal of the
rotated real part; for $`\alpha=\pi/2`$, $`\mathcal A\{-\mathcal H x\}=iz`$. Note that $`\mathcal A`$ is linear only over the **real** numbers: $`\mathcal A\{\alpha x\}=\alpha z`$
is false for complex $`\alpha`$ (the input must be real).

Measured on band-limited noise (S2; $`N=4096`$, bins $`1..N/4`$, so there is no DC or Nyquist content),
all identities hold to round-off:

| property | max error |
|---|---|
| sum $`\mathcal A\{x+y\}-(z_x+z_y)`$ | $`4.1\times10^{-17}`$ |
| real scaling ($`-2.5`$) | $`8.3\times10^{-17}`$ |
| derivative $`\mathcal A\{x'\}-z'`$ | $`5.1\times10^{-17}`$ |
| circular shift by 37 samples | $`3.6\times10^{-17}`$ |
| reversal $`\mathcal A\{x(-t)\}-\overline{z(-t)}`$ | $`3.6\times10^{-17}`$ |
| $`\mathrm{Re}\,z-x`$ | $`2.4\times10^{-17}`$ |
| $`\mathcal A\{\mathrm{Re}\,z\}-z`$ | $`3.0\times10^{-17}`$ |
| rotation $`\mathcal A\{-\mathcal H x\}-iz`$ | $`3.1\times10^{-17}`$ |

What the table does **not** say: the modulus of a sum is not the sum of moduli. $`z_{x+y}=z_x+z_y`$ is
exactly additive, but $`|z_x+z_y|`$ is not, and this is what makes the two-tone example of
section 5 interesting.

### 3.6 Boundary value of a function analytic in the upper half-plane

Write the defining integral with the time variable continued into the complex plane, $`\zeta=t+iy`$:

```math
Z(\zeta)=\frac1\pi\int_0^\infty\hat x(\omega)\,e^{i\omega\zeta}\,d\omega
=\frac1\pi\int_0^\infty\hat x(\omega)\,e^{i\omega t}e^{-\omega y}\,d\omega .
```

For $`y>0`$ the factor $`e^{-\omega y}`$ makes the integral converge (and the integrand analytic in $`\zeta`$)
whenever $`\hat x`$ is of moderate growth, so $`Z`$ is **analytic in the upper half-plane
$`y>0`$**, and $`z(t)=\lim_{y\downarrow0}Z(t+iy)`$ is its boundary value. The negative-frequency
terms would have been $`e^{-i|\omega|\zeta}=e^{-i|\omega|t}e^{+|\omega|y}`$, which blow up in the upper
half-plane: that is why the analytic signal keeps *exactly* the half of the spectrum that extends analytically
upward.

The connection with the Cauchy integral is the Plemelj (Sokhotski) formula. Define, for $`\mathrm{Im}\,\zeta>0`$,

```math
F(\zeta)=\frac1{2\pi i}\int_{-\infty}^{\infty}\frac{x(s)}{s-\zeta}\,ds .
```

Its boundary value from above is $`F(t+i0)=\tfrac12x(t)+\frac1{2\pi i}\,\mathrm{PV}\!\int\frac{x(s)}{s-t}ds`$, and
since $`\frac1{2\pi i}\mathrm{PV}\!\int\frac{x(s)}{s-t}ds=\frac{i}{2\pi}\mathrm{PV}\!\int\frac{x(s)}{t-s}ds=\tfrac12i\,\mathcal H\{x\}(t)`$,

```math
2F(t+i0)=x(t)+i\,\mathcal H\{x\}(t)=z(t).
```

So the analytic signal is twice the boundary value of the Cauchy integral of $`x`$, and
$`\mathrm{Re}\,Z(t+iy)`$ is the Poisson (harmonic) extension of $`x`$ into the half-plane. The
relations $`\mathrm{Im}\,z=\mathcal H\{\mathrm{Re}\,z\}`$ are the boundary version of the Cauchy–Riemann equations. (This is a sketch: the integrals
need $`x`$ to decay or to be handled as distributions; see Titchmarsh or Bracewell for the
full statements.)

### 3.7 Causal signals

Do not confuse two uses of "causal". Time and frequency play dual roles:

* If $`x(t)=0`$ for $`t<0`$ (a **causal signal**), then $`\hat x(\omega)`$ is the boundary value of a function
  analytic in the *lower* half of the $`\omega`$-plane. Then $`\mathrm{Re}\,\hat x`$ and $`\mathrm{Im}\,\hat x`$
  are a Hilbert pair in the **frequency** variable (the Kramers–Kronig relations).
* The analytic signal is the mirror statement: $`z(t)`$ is the boundary value of a function analytic
  in the upper half of the **time** plane, and $`\mathrm{Re}\,z`$, $`\mathrm{Im}\,z`$ are a Hilbert pair in
  the **time** variable.

**The analytic signal of a causal signal is not causal.** Indeed, no nonzero signal can be both
analytic and causal: if $`z`$ vanished for $`t<0`$, then $`\hat z`$ would be the boundary value of a
function analytic in the lower half-plane, and it also vanishes on the half-line $`\omega<0`$;
a function analytic in a half-plane whose boundary values vanish on an interval is
identically zero (a classical uniqueness theorem for boundary values). Hence if $`x\ne0`$ is causal, $`\mathcal H x`$ cannot vanish for $`t<0`$:
the analytic signal has "pre-echo" before the signal starts. For $`x(t)=e^{-t}u(t)`$ and $`t<0`$ the
Hilbert integral has no singularity and gives

```math
\mathcal H\{x\}(t)=-\frac1\pi\int_0^\infty\frac{e^{-s}}{s+|t|}\,ds=-\frac1\pi\,e^{|t|}E_1(|t|),\qquad E_1(\tau)=\int_\tau^\infty\frac{e^{-u}}{u}\,du .
```

The decay is only $`-1/(\pi|t|)`$ for large $`|t|`$. Measured (S7; $`f_s=50`$, window $`|t|<400`$):

| $`t`$ | $`-1`$ | $`-2`$ | $`-4`$ | $`-8`$ |
|---|---|---|---|---|
| $`\mathcal H x`$, FFT | $`-0.18978`$ | $`-0.11499`$ | $`-0.06567`$ | $`-0.03572`$ |
| $`-\frac1\pi e^{\tau}E_1(\tau)`$ | $`-0.18982`$ | $`-0.11501`$ | $`-0.06568`$ | $`-0.03574`$ |

The fraction of the energy of $`z`$ that lies at $`t<0`$ is $`0.2487`$ (window $`|t|<100`$) and
$`0.2497`$ (window $`|t|<400`$), although $`x`$ itself has no energy there. The FFT computes the periodic
version of the integral and samples the jump at $`t=0`$; the largest difference in the table is $`4.6\times10^{-5}`$.
The ratio $`\sum(\mathcal H x)^2/\sum x^2`$ is $`0.9900`$ and $`0.9975`$ for the two windows: the energy
missing from a finite window is the slow $`1/t`$ tail.
This is the reason an analytic signal cannot be computed in real time without a delay (section 7.5).

---

## 4. Amplitude and phase: the canonical pair is not the only pair

From $`z`$ we define

```math
a(t)=|z(t)|,\qquad \varphi(t)=\arg z(t)\ (\text{unwrapped}),\qquad x=a\cos\varphi,\qquad \dot\varphi/2\pi=\text{instantaneous frequency}.
```

**This is the canonical choice, but not the only way to write $`x=a\cos\varphi`$.** Given
*any* amplitude $`a(t)\ge|x(t)|`$, the phase $`\varphi=\arccos(x/a)`$ satisfies
$`a\cos\varphi=x`$ exactly. Even with $`a\equiv1`$, $`\varphi\to-\varphi`$ is a second solution. So the
representation "amplitude times cosine of a phase" does not determine the pair by itself, and a
definition is needed. Three observations organize the discussion.

1. **Analyticity picks one pair.** By the uniqueness proposition (3.2), among complex signals
   $`u=ae^{i\varphi}`$ with $`\mathrm{Re}\,u=x`$ there is at most one with no negative frequencies, namely $`u=z`$.
   Requiring $`u`$ to be analytic is Gabor's and Ville's definition. It also removes the sign
   ambiguity: $`(1,-2\pi t)`$ and $`(1,2\pi t)`$ both give $`\cos2\pi t`$, but $`e^{-i2\pi t}`$ has all of its
   energy at negative frequency.
2. **Other pairs can be perfectly reasonable representations of $`x`$ and still be wrong as a "frequency".**
   Measured for $`x=\cos2\pi t`$ (S6): the canonical pair has $`|z|=1`$ and a negative-frequency
   energy fraction of $`3.5\times10^{-32}`$. The pair $`a=1.5+0.4\cos6\pi t`$, $`\varphi=\arccos(x/a)`$
   reproduces $`x`$ to $`3.3\times10^{-16}`$, yet its "frequency" $`\dot\varphi/2\pi`$ ranges over
   $`-1.24`$ to $`1.24`$ Hz with mean $`0`$, its phase never winds (it stays in $`[0.940,\,2.712]`$ rad) and $`13.6\%`$ of the
   energy of $`ae^{i\varphi}`$ is at negative frequency. Nothing in "$`x=a\cos\varphi`$" forbids
   this pair; only the one-sidedness requirement does.
3. **The canonical pair need not equal the pair you intended.** If a signal is *built* as
   $`a\cos\varphi`$ with a known $`(a,\varphi)`$, the analytic signal returns that pair exactly when
   $`ae^{i\varphi}`$ has no negative frequencies; otherwise it returns a different pair. For the AM
   signal $`(1+0.5\cos2\pi\,14t)\cos2\pi\,10t`$ the pair $`(a,2\pi\,10t)`$ reproduces $`x`$
   exactly, yet $`5.6\%`$ of the energy of $`ae^{i\varphi}`$ is at negative frequency and
   $`\max|z-ae^{i\varphi}|=0.499`$ (S3 and S6), so the analytic signal does **not** return it. When the
   condition does hold, $`z=ae^{i\varphi}`$ exactly:
   [bedrosian.md](bedrosian.md) states and proves the condition (Bedrosian's theorem) and gives
   an exact formula for the error otherwise.

Historically: Gabor (1946) introduced $`x+i\mathcal H\{x\}`$ as the complex signal associated with a real one;
Ville (1948) developed it as the "analytic signal" and used its phase derivative as the
instantaneous frequency; Bedrosian (1963) gave the product theorem that says when the
amplitude/phase reading is exact. Cohen (*Time-Frequency Analysis*, chapter 2) and Boashash (1992)
discuss why the amplitude/phase pair is not unique, which conditions make the analytic-signal
pair the sensible one, and the paradoxes that appear when they fail (negative frequencies,
frequencies outside the spectrum); Huang et al. (2009) discuss the same question for the HHT. A
different route to amplitude and frequency, which avoids the Hilbert transform, is the energy
separation algorithm of Maragos, Kaiser and Quatieri (1993). The instantaneous frequency itself is
treated in [instantaneous_frequency.md](instantaneous_frequency.md).

---

## 5. Examples with exact analytic signals

All of S3 uses $`f_s=100`$ Hz and $`T=20`$ s with one second trimmed at each end (the FFT assumes
periodicity; see section 7.4).

**Tone.** $`x=A\cos(\omega_0t+\theta)`$ gives $`z=Ae^{i(\omega_0t+\theta)}`$ ($`\omega_0>0`$): a phasor of
constant length turning at constant speed. Measured for $`2\cos(2\pi\,5t+0.7)`$:
$`\max|z-2e^{i(\cdot)}|=2.9\times10^{-13}`$.

**Amplitude modulation (when exact).** $`x=a(t)\cos\omega_0t`$ has $`z=a(t)e^{i\omega_0t}`$ exactly when the
spectrum of $`a`$ stays below $`\omega_0`$ (Bedrosian). With $`a=1+0.5\cos2\pi t`$ and $`f_0=10`$ Hz:
$`3.8\times10^{-13}`$. With $`a=1+0.5\cos2\pi\,14t`$, whose spectrum crosses $`f_0`$:
$`0.499`$, which is the modulation depth $`m=0.5`$ (the lower sideband $`f_0-14=-4`$ Hz folds back).

**Linear chirp.** $`x=\cos\varphi`$ with $`\varphi=2\pi(3t+0.25t^2)`$, sweeping $`3\to13`$ Hz. The
spectrum of $`e^{i\varphi}`$ is spread over $`3`$ to $`13`$ Hz with only a small tail below $`0`$, so
$`z\approx e^{i\varphi}`$: $`\max|z-e^{i\varphi}|=9.6\times10^{-4}`$ and the instantaneous-frequency
error against $`3+0.5t`$ is $`1.0\times10^{-2}`$ Hz. It is small but not zero, because $`e^{i\varphi}`$
is not exactly one-sided.

**Gaussian-windowed tone.** $`x=g(t)\cos\omega_0t`$ with $`g=e^{-t^2/2s^2}`$ has spectrum
$`\hat g(\omega)=s\sqrt{2\pi}e^{-s^2\omega^2/2}`$, never exactly zero below $`\omega_0`$, so
$`z=ge^{i\omega_0t}`$ only approximately. Since $`\mathrm{Re}\,z=x=\mathrm{Re}(ge^{i\omega_0t})`$, the
error is the Bedrosian error $`|\mathcal H x-g\sin\omega_0t|`$, bounded by $`\mathrm{erfc}(\omega_0s/\sqrt2)`$
([bedrosian.md](bedrosian.md), section 3.3). Measured for a 1 Hz tone over the whole record:

| $`\omega_0s`$ | 1.571 | 3.142 | 4.712 | 6.283 |
|---|---|---|---|---|
| $`s`$ in cycles | 0.25 | 0.50 | 0.75 | 1.00 |
| $`\max\lvert z-ge^{i\omega_0t}\rvert`$ | $`6.3\times10^{-2}`$ | $`8.6\times10^{-4}`$ | $`1.2\times10^{-6}`$ | $`1.4\times10^{-10}`$ |
| bound $`\mathrm{erfc}(\omega_0s/\sqrt2)`$ | $`1.2\times10^{-1}`$ | $`1.7\times10^{-3}`$ | $`2.4\times10^{-6}`$ | $`3.3\times10^{-10}`$ |
| ratio | 0.54 | 0.51 | 0.48 | 0.43 |

The error falls like the Gaussian tail: once the standard deviation is half a carrier period
($`\omega_0s\approx3.1`$) the analytic signal is a Gaussian-modulated phasor to better than $`10^{-3}`$ (measured $`8.6\times10^{-4}`$).

**Two tones: not a single phasor.** Let $`x=\cos\omega_1t+b\cos\omega_2t`$ with $`b>0`$ and
$`\omega_2>\omega_1>0`$. Both components are at positive frequency, so exactly

```math
z=e^{i\omega_1t}+b\,e^{i\omega_2t}=e^{i\omega_1t}\bigl(1+b\,e^{i\Delta t}\bigr),\qquad\Delta=\omega_2-\omega_1 .
```

This is the sum of **two** phasors, not one phasor with a slowly varying modulus. Then
(the second formula is derived in Exercise 3)

```math
|z|^2=1+b^2+2b\cos\Delta t,\qquad
f(t)=\frac{\dot\varphi}{2\pi}=f_1+\Delta f\,\frac{b^2+b\cos\Delta t}{1+b^2+2b\cos\Delta t},
```

Consequences:

* The amplitude **beats** between $`|1-b|`$ and $`1+b`$.
* The instantaneous frequency is $`f_1+\Delta f\,\dfrac{b}{1+b}`$ at the amplitude peak ($`\cos\Delta t=1`$) and $`f_1-\Delta f\,\dfrac{b}{1-b}`$ at
  the amplitude trough ($`\cos\Delta t=-1`$). For $`b<1`$ the trough value is **below $`f_1`$**, i.e.
  outside the interval $`[f_1,f_2]`$; for $`b>1`$ it is **above $`f_2`$**, because $`b/(b-1)>1`$.
  The signal contains no energy at those frequencies: instantaneous frequency is a property
  of the complex curve $`z(t)`$, not of the spectrum.
* The average of $`f(t)`$ over a beat is $`f_1`$ if $`b<1`$ and $`f_2`$ if $`b>1`$: the curve
  $`1+be^{i\Delta t}`$ is a circle of radius $`b`$ about $`1`$ and winds around the origin once per beat
  only if $`b>1`$; the winding number decides which tone's frequency the long-time phase follows.
  At $`b=1`$ the circle passes through the origin: $`|z|`$ reaches $`0`$ and the phase jumps by $`\pi`$.

Measured (S4; $`f_1=10`$, $`f_2=12`$ Hz, $`f_s=1000`$ Hz, $`T=20`$ s):

| $`b`$ | $`\lvert z\rvert`$ range | predicted | IF min | IF max | predicted IF range | mean IF |
|---|---|---|---|---|---|---|
| 0.5 | 0.500 .. 1.500 | 0.50 .. 1.50 | 8.00 | 10.67 | 8.00 .. 10.67 | 10.000 |
| 2.0 | 1.000 .. 3.000 | 1.00 .. 3.00 | 11.33 | 14.00 | 11.33 .. 14.00 | 12.000 |

(for every $`b`$ tested, $`\max|z-(e^{i\omega_1t}+be^{i\omega_2t})|`$ is at most $`1.3\times10^{-12}`$). With $`b=0.5`$
the instantaneous frequency dips to $`8`$ Hz, below both tones; with $`b=2`$ it reaches $`14`$ Hz,
above both. A full table for six values of $`b`$ is in Exercise 3, and the
phasor picture is in Figure 1. This is the example behind the warning in
[instantaneous_frequency.md](instantaneous_frequency.md) that the phase derivative is
meaningful only for a single oscillation (an IMF).

![two tones](figures/analytic_two_tone.png)

*Figure 1. Left: $`ze^{-i\omega_1t}=1+be^{i\Delta t}`$ for $`b=0.5`$ (does not enclose the origin) and
$`b=2`$ (encloses it). Middle: the instantaneous frequency leaves $`[10,12]`$ Hz. Right: the amplitude beats.*

---

## 6. Analytic signal versus complex demodulation

**Complex demodulation** of $`x`$ at a reference frequency $`\omega_0`$ multiplies by $`2e^{-i\omega_0t}`$
and low-pass filters. For $`x=\mathrm{Re}\,u`$ with $`u=a(t)e^{i(\omega_0t+\theta_0)}`$,

```math
2x\,e^{-i\omega_0t}=\underbrace{a\,e^{i\theta_0}}_{\text{baseband}}+\underbrace{a\,e^{-i\theta_0}\,e^{-2i\omega_0t}}_{\text{image at }-2\omega_0},
```

the baseband term has spectrum in $`|\omega|\le W`$ ($`W`$ = bandwidth of $`a`$), and the image is centred at
$`-2\omega_0`$ with the same half-width. An ideal low-pass filter with cutoff $`\omega_c`$ returns exactly
$`ae^{i\theta_0}`$ **if and only if $`W\le\omega_c\le2\omega_0-W`$**, a window that is non-empty only
if $`W\le\omega_0`$.

**Equivalence.** The analytic signal shifted down gives the same baseband,
$`z\,e^{-i\omega_0t}=ae^{i\theta_0}`$, exactly when $`W<\omega_0`$ (Bedrosian's condition). More generally,
for $`\omega_c<\omega_0`$ the spectrum of the low-passed product is $`2\hat x(\omega+\omega_0)`$ restricted to
$`|\omega|<\omega_c`$, which is the analytic signal of the **band-pass filtered** $`x`$ (band
$`\omega_0\pm\omega_c`$), shifted down by $`\omega_0`$:

```math
\mathrm{LP}_{\omega_c}\{2x\,e^{-i\omega_0t}\}=e^{-i\omega_0t}\,\mathcal A\{\mathrm{BP}_{\omega_0\pm\omega_c}\,x\} .
```

So the two procedures are the same operation, with demodulation including a band selection and the analytic
signal not. Measured (S5; $`x=(1+0.5\cos2\pi\,0.5t)\cos(2\pi\,10t+0.3)`$, $`T=40`$ s, every frequency an
exact FFT bin, error against the true $`(1+0.5\cos2\pi\,0.5t)e^{0.3i}`$):

| method | $`f_c`$ (Hz) | max error |
|---|---|---|
| analytic signal, shifted | none | $`9.8\times10^{-13}`$ |
| demodulation | 0.25 | $`0.500`$ |
| | 0.40 | $`0.500`$ |
| | 0.60 | $`2.7\times10^{-13}`$ |
| | 1.0 | $`2.9\times10^{-13}`$ |
| | 5 | $`5.3\times10^{-13}`$ |
| | 10 | $`7.7\times10^{-13}`$ |
| | 15 | $`8.5\times10^{-13}`$ |
| | 19 | $`8.0\times10^{-13}`$ |
| | 19.6 | $`0.250`$ |
| | 21 | $`1.500`$ |

The window predicted above is $`W=0.5<f_c<2f_0-W=19.5`$ Hz: outside it, either a sideband of the envelope is cut
(error $`0.5`$ below $`W`$) or an image sideband leaks in ($`0.25`$ for one, $`1.5`$ for all three lines).
Demodulating at a detuned frequency (9.5 Hz instead of 10 Hz, $`f_c=3`$ Hz) gives
the shifted analytic signal to $`6.2\times10^{-13}`$, as the formula predicts.

**When they differ.** Take two tones $`\cos2\pi\,10t+0.5\cos2\pi\,14t`$.

* Demodulating at $`10`$ Hz with $`f_c=2`$ Hz keeps only the $`10`$ Hz tone: $`|b|=1.0000`$, IF
  $`=10.0000`$ Hz.
* The analytic signal keeps both: sampled at 100 Hz, $`|z|`$ ranges $`0.508`$ to $`1.500`$ and the instantaneous
  frequency $`6.38`$ to $`11.33`$ Hz; the sampled minima miss the exact values, $`|z|=0.500`$ and
  $`f_1-\Delta f\,b/(1-b)=6.00`$ Hz, which last only an instant (the two-tone picture of section 5 again).

Demodulation therefore *asks you* which band and which carrier; the analytic signal asks nothing and
accepts whatever spectral content is there, including content for which "amplitude and
frequency" are not meaningful. That is why HHT first uses EMD to hand the Hilbert transform one
oscillation at a time ([imf.md](imf.md)). In practice demodulation also uses a causal low-pass
filter, with a transition band and a delay, while the ideal analytic signal is non-causal
(section 3.7, 7.5).

---

## 7. The discrete analytic signal

### 7.1 FFT weights

For $`N`$ samples the DFT multiplier $`1+\mathrm{sgn}`$ becomes the weight vector $`h[k]`$ applied to
$`X[k]`$ before the inverse FFT. Bins $`1\le k<N/2`$ hold positive frequencies and are doubled;
bins above $`N/2`$ are negative frequencies and are dropped; DC and (for even $`N`$) Nyquist are kept once:

```math
h[k]=\begin{cases}1&k=0,\\2&1\le k<N/2,\\1&k=N/2\ (N\text{ even}),\\0&\text{otherwise.}\end{cases}
```

The code (`hht.analytic_signal`) prints, for example, $`h=[1,2,2,2,1,0,0,0]`$ for $`N=8`$ and
$`h=[1,2,2,2,2,0,0,0,0]`$ for $`N=9`$. The weights equal $`1+\mathrm{sgn}`$ with $`\mathrm{sgn}=0`$ at DC
and at Nyquist (S1, $`\max|h-(1+\mathrm{sgn})|=0`$).

### 7.2 Why DC and Nyquist get weight 1, and what Nyquist does

The mirror image of bin $`k`$ is bin $`N-k`$. Bins $`0`$ and $`N/2`$ are their own mirror
images, and for a real signal $`X[0]`$ and $`X[N/2]`$ are real. There is no "other half" to fold in, so doubling them would add a
spurious copy. Measured (S8, $`N=2048`$, white noise): $`\max|\mathrm{Re}\,z-x|=0`$ with the correct weights,
but $`0.012`$ with weight $`2`$ at DC, $`0.012`$ with weight $`2`$ at Nyquist and $`0.025`$ with weight $`2`$ at both: the real part is then no longer $`x`$.

The Nyquist bin has another peculiarity: the sampled sinusoid $`\cos(\pi n+\phi)=\cos\phi\,(-1)^n`$
has **no observable phase**, because $`\sin(\pi n+\phi)=\sin\phi\cdot(-1)^n`$ is the same alternating
sequence with a different amplitude. The discrete Hilbert transform therefore sends the Nyquist
component to $`0`$, as it does for DC. Measured: $`\cos(\pi n+0.3)`$ and $`\cos(\pi n+1.2)`$ have
$`\max|\mathcal H x|\le1.1\times10^{-12}`$ and $`|z|=0.9553=|\cos0.3|`$, $`0.3624=|\cos1.2|`$ (the phase is lost: $`|z|=|x|`$). Tones at bins $`1020`$ and $`1023`$ (just below the Nyquist bin $`1024`$, for $`N=2048`$) are
exact to $`7.5\times10^{-13}`$ and $`1.3\times10^{-12}`$.

### 7.3 Even versus odd $`N`$

For odd $`N`$ there is no Nyquist bin: bins $`1,\dots,(N-1)/2`$ are positive and
$`(N+1)/2,\dots,N-1`$ negative, with weights $`2`$ and $`0`$. Everything above holds unchanged.
Measured for $`N=2047`$: $`\max|\mathrm{Re}\,z-x|=1.8\times10^{-15}`$, negative-frequency energy $`7.1\times10^{-32}`$. An exact identity (Exercise 5) ties the
energy of $`z`$ to that of $`x`$:

```math
\sum_n|z[n]|^2=2\sum_nx[n]^2-\frac{X[0]^2}{N}-\frac{X[N/2]^2}{N}\quad(N\text{ even; omit the last term for }N\text{ odd}).
```

Numerically $`3927.851131`$ on both sides for $`N=2048`$ and $`4234.652667`$ for $`N=2047`$. The
factor $`2`$ says that the analytic signal has twice the energy of $`x`$ (the imaginary part carries
as much energy as the real part, apart from the DC and Nyquist terms).

### 7.4 The periodic-wrap end effect

The FFT treats the record as one period of a periodic signal, so the discrete $`z`$ is exact only for a
signal that is periodic over the record; otherwise the first and last few cycles are corrupted. The
effect, its size and how much to trim are treated in [hilbert_transform.md](hilbert_transform.md) and
are not repeated here. The two-tone, demodulation and discrete-weight experiments above avoid
it by using records that contain whole periods, or by trimming.

### 7.5 A causal FIR approximation is a different object

The ideal Hilbert filter has impulse response $`h[k]=2/(\pi k)`$ for odd $`k`$ and $`0`$ for even
$`k`$, extending to $`\pm\infty`$; it is non-causal. A finite impulse response approximation of odd length
$`L`$, truncated with a window (Hamming here) and delayed by $`D=(L-1)/2`$ samples, is
causal. It differs from the FFT analytic signal in three ways.

1. **Delay.** The output $`\mathrm{Im}\,z`$ lags by $`D`$ samples, so the real part must be delayed by the same
   amount. (S9: the causal use of $`L=63`$ taps equals the centred filter delayed by $`D=31`$ samples, difference $`0`$.)
2. **Edges.** An odd-length antisymmetric filter has $`A(\omega)=2\sum_{k>0}h[k]\sin\omega k`$, which is
   $`0`$ at $`\omega=0`$ and $`\omega=\pi`$; this matches the ideal response at those two points, but the ideal response jumps to $`\pm1`$ immediately
   next to them and a finite filter needs a transition band. Near DC and Nyquist the
   FIR "analytic signal" has an amplitude error.
3. **Length.** The transition width scales like $`1/L`$.

Measured amplitude response $`A(f)`$ (ideal value $`1`$) and the resulting error of the analytic signal of a unit
tone $`\max|z_{\mathrm{FIR}}-z_{\mathrm{FFT}}|`$ (S9; ends of length $`L`$ trimmed):

| $`L`$ | $`A`$ at $`f=0.02`$ | $`0.05`$ | $`0.10`$ | $`0.25`$ | $`0.45`$ | $`0.49`$ |
|---|---|---|---|---|---|---|
| 15 | 0.3018 | 0.6723 | 0.9597 | 0.9925 | 0.6723 | 0.1535 |
| 31 | 0.5937 | 0.9781 | 1.0012 | 0.9968 | 0.9781 | 0.3192 |
| 63 | 0.9303 | 1.0011 | 0.9994 | 0.9984 | 1.0011 | 0.6080 |
| 127 | 1.0023 | 0.9994 | 1.0011 | 0.9992 | 0.9994 | 0.9362 |
| 255 | 1.0023 | 1.0010 | 0.9998 | 0.9996 | 1.0010 | 1.0019 |

| $`L`$ | error at $`f=0.02`$ | $`0.05`$ | $`0.10`$ | $`0.25`$ | $`0.45`$ | $`0.49`$ |
|---|---|---|---|---|---|---|
| 15 | 0.6979 | 0.3272 | 0.0400 | 0.0075 | 0.3272 | 0.8463 |
| 31 | 0.4059 | 0.0217 | 0.0012 | 0.0032 | 0.0217 | 0.6805 |
| 63 | 0.0694 | 0.0011 | 0.0005 | 0.0016 | 0.0011 | 0.3915 |
| 127 | 0.0023 | 0.0006 | 0.0011 | 0.0008 | 0.0006 | 0.0635 |
| 255 | 0.0023 | 0.0010 | 0.0003 | 0.0004 | 0.0010 | 0.0018 |

Mid-band the error is already near $`10^{-3}`$ for $`L=31`$, but near DC or Nyquist the error is $`1-A`$: large unless
$`L`$ is long. The FFT version has no such frequency-dependent error, at the price of being non-causal
and periodic.

---

## 8. The phasor picture

The analytic signal is a point $`z(t)`$ in the complex plane. Its modulus is the distance from the
origin and its argument is the polar angle, so a signal with one oscillation traces a spiral
whose radius is the amplitude and whose angular speed is $`2\pi`$ times the instantaneous frequency.
The original signal $`x=\mathrm{Re}\,z`$ is the **shadow** of this rotating point on the real
axis; $`\mathcal H x=\mathrm{Im}\,z`$ is its shadow on the imaginary axis, a quarter turn behind or ahead.
Figure 2 uses $`x=\sin^2(\pi t/4)\,(1+0.4\cos2\pi\,0.7t)\cos\bigl(2\pi(3t+0.4t^2)\bigr)`$, a chirp from $`3`$ to $`6.2`$ Hz
under a smooth envelope.

![phasor](figures/analytic_phasor.png)

*Figure 2. Left: the real signal has a symmetric spectrum. Middle: the analytic signal has twice the
positive half and nothing at negative frequency. Right: $`z(t)`$ in the complex plane, starting and
ending at the origin; radius is $`|z|`$, angle is $`\arg z`$.*

Three situations can be read from the picture (compare the figure in [imf.md](imf.md)).
A *single oscillation* gives a spiral around the origin that always turns the same way. A *small fast loop riding on a large
slow one* makes $`z(t)`$ itself loop backwards, and then the phase derivative goes
negative: in the two-tone example with $`b=0.9`$ the rotating-frame circle $`1+0.9e^{i\Delta t}`$ does not
enclose the origin, and the instantaneous frequency of $`z`$ reaches $`-7.91`$ Hz. A curve passing through the origin (as at
$`b=1`$ in section 5) has an undefined phase. These are the geometric forms of "the signal is not
one oscillation".

---

## 9. Exercises

1. Prove that $`|z(t)|=|x(t)|`$ at a point if and only if $`\mathcal H\{x\}(t)=0`$, and that for a nonzero
   $`x\in L^2`$ the inequality $`|z|>|x|`$ holds on a set of positive measure. For $`x=\cos2\pi\,8t`$ where is
   $`|z|=|x|`$? For white noise, how close to equality do the samples get?
2. Prove the uniqueness proposition of section 3.2. Then show by an explicit pair
   $`(a,\varphi)`$ with $`a\ne1`$ that $`x=\cos2\pi t`$ has other exact amplitude/phase representations,
   and compute the "frequency" and the negative-frequency energy of that pair.
3. For the two-tone signal derive $`|z|`$, the instantaneous-frequency formula, its extremes and the beat-average of
   the frequency (including the dependence on whether $`b<1`$ or $`b>1`$). Check them against measurements for
   $`b=0.25,\,0.5,\,0.9,\,1.1,\,2,\,4`$.
4. For $`x(t)=e^{-t}u(t)`$ show that $`z`$ is not causal, derive $`\mathcal H x(t)`$ for $`t<0`$, and check the
   value at $`t=-1`$ numerically.
5. Prove the energy identity $`\sum|z|^2=2\sum x^2-(X[0]^2+X[N/2]^2)/N`$ for even $`N`$. What does it
   say about the energy if the weights at DC and Nyquist were $`2`$ instead of $`1`$?
6. A Hamming-windowed odd-length FIR Hilbert transformer is to be used for $`z`$. Using the tables of
   section 7.5, find the smallest tabulated length $`L`$ for which the amplitude error of a unit tone is below
   $`1\%`$ at $`f=0.05`$, at $`f=0.02`$ and at $`f=0.49`$ cycles per sample, and say how $`L`$ scales with the distance of
   the tone from DC or Nyquist.

---

## 10. Solutions

### Exercise 1

**Equality.** From section 2.2, $`z=x+i\mathcal H x`$ with both parts real, so $`|z|^2-|x|^2=(\mathcal H x)^2\ge0`$.
Thus $`|z(t)|=|x(t)|`$ exactly when $`\mathcal H x(t)=0`$. If $`|z|=|x|`$ held for almost every $`t`$ we
would have $`\mathcal H x=0`$ a.e., hence $`\|x\|_2=\|\mathcal H x\|_2=0`$ (the Hilbert transform is an
isometry on $`L^2`$, since its multiplier has modulus $`1`$ except at $`\omega=0`$), so $`x=0`$. Therefore
for $`x\ne0`$, $`\mathcal H x\ne0`$ on a set of positive measure, where $`|z|>|x|`$. (For a periodic or sampled
signal the same argument shows that equality everywhere forces $`x`$ to be constant.)

**Measured.** For $`x=\cos2\pi\,8t`$, $`\mathcal H x=\sin2\pi\,8t`$ vanishes at the extrema of $`x`$ (every $`1/16`$ s), where
$`|z|=|x|=1`$; elsewhere $`|z|=1>|x|`$. The demo prints $`|z|=1.000000`$ everywhere and, at
$`t=0.3125`$ s, $`\mathcal H x=7.7\times10^{-17}`$, $`|z|-|x|=0`$. For white noise ($`N=2048`$) the
inequality holds at all samples with $`\min(|z|-|x|)=9.6\times10^{-9}`$, and $`60`$ of $`2048`$ samples are within $`10^{-3}`$ of
equality, i.e. near the zero crossings of $`\mathcal H x`$.

### Exercise 2

**Uniqueness.** Let $`\mathrm{Re}\,w=x`$ and $`\hat w(\omega)=0`$ for $`\omega<0`$. Since $`x=\tfrac12(w+\bar w)`$,
$`\hat x(\omega)=\tfrac12\bigl(\hat w(\omega)+\overline{\hat w(-\omega)}\bigr)`$. For $`\omega>0`$ we have $`-\omega<0`$ so
$`\hat w(-\omega)=0`$ and $`\hat w(\omega)=2\hat x(\omega)`$. For $`\omega<0`$, $`\hat w=0`$. The point $`\omega=0`$ has
measure zero for $`w\in L^2`$ (and for a constant part only the real part of $`\hat w(0)`$ is fixed by $`x`$).
So $`\hat w=2U\hat x=\hat z`$. $`\blacksquare`$ Consequently
among all pairs $`(a,\varphi)`$ with $`a\cos\varphi=x`$ at most one has
$`ae^{i\varphi}`$ one-sided, and it gives $`ae^{i\varphi}=z`$.

**Another representation.** Take $`x=\cos2\pi t`$ on $`T=10`$ s, $`f_s=100`$ Hz,
$`a=1.5+0.4\cos6\pi t`$ (so $`a\ge1.1>|x|`$) and $`\varphi=\arccos(x/a)`$. Then $`a\cos\varphi=x`$ identically.
Printed by S6:

```python
import numpy as np
from hht import analytic_signal
fs = 100.0
t = np.arange(0, 10, 1 / fs)
x = np.cos(2*np.pi*t)
a = 1.5 + 0.4*np.cos(2*np.pi*3*t)
phi = np.arccos(x / a)
u = a*np.exp(1j*phi)
print(np.max(np.abs(u.real - x)))                  # 3.3e-16
f = np.gradient(phi) * fs / (2*np.pi)
print(f.min(), f.max(), f.mean())                  # -1.24 1.24 -0.000
U = np.fft.fft(u); k = np.arange(u.size)
print(np.sum(np.abs(U[k > u.size//2])**2) / np.sum(np.abs(U)**2))   # 0.136
```

The representation is exact ($`3.3\times10^{-16}`$), but $`\varphi`$ is confined to $`[0.940,2.712]`$ rad so it never winds (mean "frequency" $`0`$,
range $`-1.24`$ to $`1.24`$ Hz), and $`13.6\%`$ of the energy of $`ae^{i\varphi}`$ is at negative frequency. The sign flip
$`(1,-2\pi t)`$ also reproduces $`x`$ (error $`0`$) with negative-frequency fraction $`1.00`$. The
canonical pair has $`|z|=1`$ and fraction $`3.5\times10^{-32}`$. A one-sidedness requirement is what selects the
canonical pair; the amplitude/phase form alone does not.

### Exercise 3

**Amplitude.** $`|z|^2=|1+be^{i\Delta t}|^2=1+b^2+2b\cos\Delta t`$, so $`|z|`$ ranges over $`|1-b|`$ to $`1+b`$.

**Frequency.** $`\varphi=\omega_1t+\arg(1+be^{i\Delta t})`$ and
$`\dfrac{d}{dt}\arg w=\mathrm{Im}\,\dfrac{\dot w}{w}`$ with $`w=1+be^{i\Delta t}`$, $`\dot w=i\Delta be^{i\Delta t}`$:

```math
\dot\varphi=\omega_1+\Delta\,\mathrm{Re}\,\frac{be^{i\Delta t}}{1+be^{i\Delta t}}
=\omega_1+\Delta\,\frac{b^2+b\cos\Delta t}{1+b^2+2b\cos\Delta t},
```

obtained by multiplying numerator and denominator by $`1+be^{-i\Delta t}`$. The fraction is monotone in
$`\cos\Delta t`$ on $`[-1,1]`$ (its derivative in $`c=\cos\Delta t`$ has the sign of $`b(1+b^2+2bc)-2b(b^2+bc)\propto b(1-b^2)`$), so its extremes are at $`c=\pm1`$:

```math
c=+1:\ \frac{b(1+b)}{(1+b)^2}=\frac b{1+b},\qquad c=-1:\ \frac{b(b-1)}{(1-b)^2}=-\frac b{1-b}.
```

Hence the IF takes the values $`f_1+\Delta f\,\dfrac b{1+b}`$ and $`f_1-\Delta f\,\dfrac b{1-b}`$ at the two ends; for
$`b<1`$ the second is the minimum and lies below $`f_1`$; for $`b>1`$, $`-b/(1-b)=b/(b-1)>1`$, so the second is the maximum and lies above $`f_2`$. (For $`b<1`$ the
derivative sign is positive so the larger value is $`c=+1`$; for $`b>1`$ the monotonicity reverses and the
smaller value is $`c=+1`$.)

**Beat average.** $`\dfrac{be^{i\Delta t}}{1+be^{i\Delta t}}`$ expands for $`b<1`$ as
$`\sum_{n\ge1}(-1)^{n-1}b^ne^{in\Delta t}`$, whose average over a beat is $`0`$, so the mean IF is $`f_1`$. For $`b>1`$ write it as
$`\dfrac1{1+b^{-1}e^{-i\Delta t}}=\sum_{n\ge0}(-b^{-1})^ne^{-in\Delta t}`$, whose average is $`1`$, so the mean IF is $`f_1+\Delta f=f_2`$.

**Measured** (S4; $`f_s=1000`$ Hz, $`T=20`$ s, 1 s trimmed; $`f_1=10`$, $`f_2=12`$):

| $`b`$ | $`\lvert z\rvert`$ range | IF min | IF max | predicted IF range | mean IF |
|---|---|---|---|---|---|
| 0.25 | 0.750 .. 1.250 | 9.33 | 10.40 | 9.33 .. 10.40 | 10.000 |
| 0.5 | 0.500 .. 1.500 | 8.00 | 10.67 | 8.00 .. 10.67 | 10.000 |
| 0.9 | 0.100 .. 1.900 | $`-7.91`$ | 10.95 | $`-8.00`$ .. 10.95 | 10.000 |
| 1.1 | 0.100 .. 2.100 | 11.05 | 31.88 | 11.05 .. 32.00 | 12.000 |
| 2.0 | 1.000 .. 3.000 | 11.33 | 14.00 | 11.33 .. 14.00 | 12.000 |
| 4.0 | 3.000 .. 5.000 | 11.60 | 12.67 | 11.60 .. 12.67 | 12.000 |

The measured extremes reach the formula within the sampling of the narrow dip for $`b`$ close to $`1`$ ($`-7.91`$ against $`-8.00`$,
$`31.88`$ against $`32.00`$ at $`f_s=1000`$ Hz). For $`b=0.9`$ the instantaneous frequency is **negative** while the
signal contains only $`10`$ and $`12`$ Hz.

### Exercise 4

**Not causal.** Suppose $`x\ne0`$ is real and causal. If $`z=x+i\mathcal H x`$ were also causal then $`\hat z`$,
being the transform of a causal function, would be the boundary value of a function analytic in the
lower half-plane of $`\omega`$, and $`\hat z(\omega)=0`$ for $`\omega<0`$ since $`z`$ is one-sided. A function analytic in a
half-plane whose boundary values vanish on an interval vanishes identically, giving $`z=0`$, a contradiction.
So $`\mathcal H x`$ is nonzero for some $`t<0`$.

**The value.** For $`t<0`$ the integrand $`x(s)/(t-s)`$ is non-singular ($`s>0>t`$), so

```math
\mathcal H x(t)=\frac1\pi\int_0^\infty\frac{e^{-s}}{t-s}\,ds=-\frac1\pi\int_0^\infty\frac{e^{-s}}{s+\tau}\,ds,\quad\tau=-t>0,
```

and the substitution $`u=s+\tau`$ gives $`-\frac1\pi e^{\tau}\int_\tau^\infty e^{-u}u^{-1}du=-\frac1\pi e^{\tau}E_1(\tau)`$. At $`t=-1`$:
$`E_1(1)=0.219384`$ (computed by quadrature in the demo), so $`-e\cdot0.219384/\pi=-0.18982`$ against the FFT value
$`-0.18978`$ (S7; window $`|t|<400`$, $`f_s=50`$); the same comparison at $`-2,-4,-8`$ gives
$`-0.11499/-0.11501`$, $`-0.06567/-0.06568`$ and $`-0.03572/-0.03574`$. The pre-echo decays only like $`1/(\pi|t|)`$.
About $`0.25`$ of the energy of $`z`$ sits at $`t<0`$ ($`0.2497`$ measured with the window $`|t|<400`$).

### Exercise 5

For even $`N`$ and real $`x`$, Parseval gives $`\sum_n|z[n]|^2=\dfrac1N\sum_k|h[k]X[k]|^2`$ and
$`\sum x^2=\dfrac1N\sum_k|X[k]|^2`$. Split the bins into DC, Nyquist, positive and negative; by symmetry
$`|X[N-k]|=|X[k]|`$:

```math
\sum x^2=\frac1N\Bigl(X[0]^2+X[N/2]^2+2\sum_{k=1}^{N/2-1}|X[k]|^2\Bigr),\qquad
\sum|z|^2=\frac1N\Bigl(X[0]^2+X[N/2]^2+4\sum_{k=1}^{N/2-1}|X[k]|^2\Bigr),
```

so $`\sum|z|^2=2\sum x^2-\dfrac{X[0]^2+X[N/2]^2}N`$. $`\blacksquare`$ (For odd $`N`$ drop $`X[N/2]`$.) Numerically $`3927.851131`$
on both sides for $`N=2048`$ and $`4234.652667`$ for $`N=2047`$. If the weights at DC and Nyquist
were $`2`$, the corresponding terms would be multiplied by $`4`$ instead of $`1`$, the inverse FFT of those bins would have real part $`2X[0]/N`$ and
$`2(-1)^nX[N/2]/N`$ instead of $`X[0]/N`$ and $`(-1)^nX[N/2]/N`$, and $`\mathrm{Re}\,z=x+X[0]/N+(-1)^nX[N/2]/N\ne x`$.
Measured (S8): $`\max|\mathrm{Re}\,z-x|=0.012`$ (DC doubled), $`0.012`$ (Nyquist doubled),
$`0.025`$ (both), against $`0`$ for the correct weights.

### Exercise 6

Reading the error table of section 7.5 (error below $`0.01`$):

* $`f=0.05`$: $`L=31`$ gives $`0.0217`$ (too large); $`L=63`$ gives $`0.0011`$. Smallest: **63**.
* $`f=0.02`$: $`L=63`$ gives $`0.0694`$; $`L=127`$ gives $`0.0023`$. Smallest: **127**.
* $`f=0.49`$ (a distance $`0.01`$ below Nyquist): $`L=127`$ gives $`0.0635`$; $`L=255`$ gives $`0.0018`$. Smallest: **255**.

**Scaling.** Writing $`\delta`$ for the distance of the tone from the nearest of DC and Nyquist, the lengths
$`63,\,127,\,255`$ correspond to $`L\delta=3.15,\,2.54,\,2.55`$, while the failing lengths
($`31,\,63,\,127`$) give $`1.55,\,1.26,\,1.27`$. So for this window $`L\delta\gtrsim2.5`$ is needed in the cases
tested: the length grows like $`1/\delta`$, as expected from a transition band of width $`\propto1/L`$. From $`L=127`$ on the error at $`f=0.02`$ stays at $`0.0023`$ (the
passband ripple of the Hamming window is of this order). The measured error is approximately $`|1-A|`$ (at $`L=15`$, $`f=0.02`$: $`1-A=0.6982`$, measured $`0.6979`$).

---

## 11. References

* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* J. Ville, "Théorie et applications de la notion de signal analytique," *Câbles et Transmission* **2**, 61–74 (1948). English translation: RAND Corp. T-92 (1958).
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992). doi:10.1109/5.135376; "Part 2: Algorithms and applications," ibid. 540–568.
* P. Maragos, J. F. Kaiser, T. F. Quatieri, "Energy separation in signal modulations with application to speech analysis," *IEEE Trans. Signal Process.* **41**(10), 3024–3051 (1993). doi:10.1109/78.277799
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995), chapter 2.
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
* E. C. Titchmarsh, *Introduction to the Theory of Fourier Integrals* (Oxford: Clarendon Press, 1937; 2nd ed., 1948).
* R. N. Bracewell, *The Fourier Transform and Its Applications*, 3rd ed. (McGraw-Hill, 2000).
* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
