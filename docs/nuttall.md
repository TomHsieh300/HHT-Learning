# Nuttall's Theorem: How Wrong Is the Quadrature Approximation?

*Companion to [bedrosian.md](bedrosian.md), [analytic_signal.md](analytic_signal.md),
[instantaneous_frequency.md](instantaneous_frequency.md) and
[huang_instantaneous_frequency.md](huang_instantaneous_frequency.md).
中文版：[nuttall.zh-TW.md](nuttall.zh-TW.md).
All numbers below are printed by [`demo_nuttall.py`](demo_nuttall.py).*

---

## 1. Why you should care

[bedrosian.md](bedrosian.md) answers an all-or-nothing question: if the amplitude
and the carrier occupy strictly separate frequency bands, then
$`\mathcal H\{a\cos\omega_0t\}=a\sin\omega_0t`$ exactly. Real IMFs never satisfy a
strict band separation, and their phase is not a pure carrier. The question that
matters in practice is therefore quantitative:

> For $`x=a\cos\varphi`$, the *quadrature function* is $`q=a\sin\varphi`$. The true
> Hilbert transform is $`\mathcal H\{x\}`$. **How far apart are they, and what
> controls the distance?**

Nuttall and Bedrosian (1966) studied exactly this error, measured as an energy.
This tutorial states the result in the form we can prove and test, derives it step
by step, and measures it on AM, FM, AM-FM, a chirp, a Gaussian pulse and a signal
where the Bedrosian condition fails badly.

**Conventions.** As in [bedrosian.md](bedrosian.md): $`\mathcal H`$ has Fourier
multiplier $`-i\,\mathrm{sgn}(\omega)`$, so $`\mathcal H\{\cos\omega_0t\}=\sin\omega_0t`$
for $`\omega_0>0`$, and $`\hat x(\omega)=\int x(t)e^{-i\omega t}dt`$. The quadrature
function of a pair $`(a,\varphi)`$ is $`q=a\sin\varphi`$, and
$`u=x+iq=a\,e^{i\varphi}`$. For a complex signal $`u`$ we write $`u=u_++u_-`$ with
$`u_+`$ the part with only $`\omega>0`$ and $`u_-`$ the part with only $`\omega<0`$
(the single frequency $`\omega=0`$ has measure zero and is ignored in the continuous
theory; Section 3.6 says what happens on a sampled grid). Norms are
$`\|f\|^2=\int|f(t)|^2dt`$.

---

## 2. What is from the 1966 paper and what is derived here

The 1966 paper, A. H. Nuttall and E. Bedrosian, "On the quadrature approximation to
the Hilbert transform of modulated signals," *Proc. IEEE* **54**(10), 1458-1459,
is not reproduced here. What this tutorial takes from it is limited to what
Huang et al. (2009), "On instantaneous frequency," report about it (summarised in
[huang_instantaneous_frequency.md](huang_instantaneous_frequency.md), Section 3.3):

* **Reported by Huang 2009.** For $`x=a\cos\phi`$ with Hilbert transform $`x_h`$ and
  quadrature $`x_q`$, the energy
  $`E=\int(x_h-x_q)^2dt`$ equals twice the energy of the negative-frequency part of
  the complex signal $`x+ix_q`$, so $`E=0`$ is necessary and sufficient for the
  Hilbert transform to equal the quadrature. Huang 2009 lists three deficiencies of
  this index: it needs the (generally unknown) quadrature, it is a single global
  number that cannot say where the error occurs, and it is energy-based, so it does
  not bound the instantaneous-frequency error.
* **Derived and demonstrated here.** The exact pointwise identity, the proof of the
  energy statement (Section 3), the closed forms for AM, FM and Gaussian envelopes,
  the scaling with $`W/f_0`$, and every number in the tables. The equation
  numbers, wording and any further conditions of the 1966 paper are not claimed.

---

## 3. The statement and a step-by-step derivation

> **Theorem N (the Nuttall-type energy identity, as derived here).** Let
> $`a,\varphi`$ be real, $`x=a\cos\varphi`$, $`q=a\sin\varphi`$, $`u=a\,e^{i\varphi}`$,
> and assume $`x,q`$ are square-integrable. Then
>
> ```math
> \mathcal H\{x\}-q=-2\,\mathrm{Im}\,u_-,
> \qquad
> E=\int\bigl(\mathcal H\{x\}-q\bigr)^2dt=2\int|u_-(t)|^2dt=\frac1{\pi}\int_{-\infty}^{0}|\hat u(\omega)|^2d\omega .
> ```
>
> In particular $`E=0`$ if and only if $`u`$ has no negative-frequency content.

In words: *the error energy is twice the energy that the complex signal
$`a\,e^{i\varphi}`$ keeps at negative frequencies.* The proof is six short steps.

### 3.1 Step 1: split the complex signal

Since $`a`$ and $`\varphi`$ are real, $`x=\mathrm{Re}\,u`$ and $`q=\mathrm{Im}\,u`$. Split
$`u=u_++u_-`$.

### 3.2 Step 2: the analytic signal in terms of $`u_\pm`$

Because $`x=\tfrac12(u+\bar u)`$, its spectrum is
$`\hat x(\omega)=\tfrac12\bigl(\hat u(\omega)+\overline{\hat u(-\omega)}\bigr)`$. The analytic
signal $`z=x+i\mathcal H\{x\}`$ keeps $`\omega>0`$ and doubles it, so for $`\omega>0`$
$`\hat z(\omega)=\hat u(\omega)+\overline{\hat u(-\omega)}`$. The first term is the
spectrum of $`u_+`$. For the second, $`\hat u(-\omega)`$ with $`\omega>0`$ is the
spectrum of $`u_-`$ at the negative frequency $`-\omega`$, and conjugating the argument
flips it back, so it is the spectrum of $`\overline{u_-}`$ (whose support is
$`\omega>0`$). Hence

```math
z=u_++\overline{u_-} .
```

### 3.3 Step 3: the pointwise identity

Subtract $`u=u_++u_-`$ from $`z`$:

```math
z-u=\overline{u_-}-u_-=-2i\,\mathrm{Im}\,u_- .
```

The left side is $`x+i\mathcal H\{x\}-x-iq=i\bigl(\mathcal H\{x\}-q\bigr)`$, which is purely
imaginary, so dividing by $`i`$ gives

```math
\mathcal H\{x\}-q=-2\,\mathrm{Im}\,u_- .
```

This is the identity already boxed in [bedrosian.md](bedrosian.md), Section 3.2.

### 3.4 Step 4: negative-frequency signals are orthogonal to their own square

Claim: $`\int u_-(t)^2dt=0`$. By Parseval (for the bilinear form without conjugation),

```math
\int u_-(t)^2dt=\frac1{2\pi}\int\hat u_-(\omega)\,\hat u_-(-\omega)\,d\omega .
```

$`\hat u_-(\omega)`$ vanishes for $`\omega>0`$ and $`\hat u_-(-\omega)`$ vanishes for
$`\omega<0`$, so the integrand is zero everywhere. The same argument applies to
$`\overline{u_-}^{\,2}`$ (its conjugate).

### 3.5 Step 5: the energy

Write $`\mathrm{Im}\,u_-=(u_--\overline{u_-})/(2i)`$ and square:

```math
\bigl(\mathrm{Im}\,u_-\bigr)^2=-\tfrac14\Bigl(u_-^2-2|u_-|^2+\overline{u_-}^{\,2}\Bigr).
```

Integrate and use Step 4 for the first and third terms:

```math
\int\bigl(\mathrm{Im}\,u_-\bigr)^2dt=\tfrac12\int|u_-|^2dt .
```

Then from Step 3, $`E=4\int(\mathrm{Im}\,u_-)^2dt=2\int|u_-|^2dt`$. A last application of
Parseval gives $`\int|u_-|^2dt=\frac1{2\pi}\int_{-\infty}^0|\hat u|^2d\omega`$, which is the
third form in Theorem N.

### 3.6 Step 6: consequences

1. **Iff.** $`E=0`$ exactly when $`\hat u(\omega)=0`$ for $`\omega<0`$. This is
   the "necessary and sufficient" statement that Huang 2009 attributes to Nuttall,
   and it contains Bedrosian's theorem: for $`\varphi=\omega_0t`$ the condition
   reads $`\hat a(\nu)=0`$ for $`|\nu|\ge\omega_0`$.
2. **Pointwise size.** $`|\mathcal H\{x\}-q|\le2|u_-|`$, so the energy $`E`$ and the
   maximum error are tied to the same object.
3. **Pure carrier, arbitrary envelope.** For $`\varphi=\omega_0t`$ the spectrum of
   $`u`$ is $`\hat a(\omega-\omega_0)`$ and the negative-frequency part consists of the
   envelope frequencies $`\nu<-\omega_0`$. By the symmetry of $`|\hat a|`$,

```math
E=\frac1{\pi}\int_{\omega_0}^{\infty}|\hat a(\nu)|^2d\nu .
```

   The error energy is *twice the energy of the envelope's spectral tail above the
   carrier*, the energy counterpart of the amplitude bound
   $`\frac1\pi\int_{\omega_0}^\infty|\hat a|d\nu`$ of [bedrosian.md](bedrosian.md).
4. **Gaussian envelope (closed form).** For $`a=e^{-t^2/2s^2}`$,
   $`|\hat a(\nu)|^2=2\pi s^2e^{-s^2\nu^2}`$ and

```math
E=s\sqrt\pi\,\mathrm{erfc}(\omega_0s),
```

   obtained from $`E=\frac1\pi\cdot2\pi s^2\int_{\omega_0}^\infty e^{-s^2\nu^2}d\nu=2s^2\cdot\frac{\sqrt\pi}{2s}\mathrm{erfc}(\omega_0s)`$.
   The signal energy is $`\|x\|^2=\tfrac12s\sqrt\pi\bigl(1+e^{-\omega_0^2s^2}\bigr)`$, so

```math
\frac{E}{\|x\|^2}=\frac{2\,\mathrm{erfc}(\omega_0s)}{1+e^{-\omega_0^2s^2}} .
```

5. **Cosine envelope.** $`u=e^{i\omega_0t}(1+m\cos\omega_Wt)`$ has lines of amplitude
   $`1,\,m/2,\,m/2`$ at $`\omega_0,\ \omega_0\pm\omega_W`$. The lower sideband is
   negative exactly when $`\omega_W>\omega_0`$, so over a record of length $`T`$ the
   negative-frequency energy is $`T(m/2)^2`$, $`E=m^2T/2`$, $`\|x\|^2=\tfrac T2(1+m^2/2)`$, and

```math
\frac{E}{\|x\|^2}=\frac{m^2}{1+m^2/2}\quad(W>f_0),\qquad 0\quad(W\le f_0).
```

6. **FM tone.** $`u=\sum_nJ_n(\varepsilon)e^{i(1+n)\omega_0t}`$ (see
   [bedrosian.md](bedrosian.md), Example 4) has negative-frequency lines for
   $`n\le-2`$, with $`J_{-n}^2=J_n^2`$. Thus $`E=2T\sum_{n\ge2}J_n(\varepsilon)^2`$. The signal
   energy is $`\tfrac T2\bigl(1+J_2(2\varepsilon)\bigr)`$, so

```math
\frac{E}{\|x\|^2}=\frac{4\sum_{n\ge2}J_n(\varepsilon)^2}{1+J_2(2\varepsilon)}\approx\frac{\varepsilon^4}{16}\quad(\varepsilon\to0),
```

   because $`J_2(\varepsilon)\approx\varepsilon^2/8`$. The error *energy* scales like the
   fourth power of the modulation depth (the amplitude scales like the square).

### 3.7 A caveat for sampled data

On an $`N`$-point DFT grid the DC bin and (for even $`N`$) the Nyquist bin belong to
neither half-line. The identity is still exact if those two bins are treated
separately:

```math
\mathcal H\{x\}-q=-2\,\mathrm{Im}\,u_--q_{\mathrm{DC,Ny}},\qquad
E=2E_{\mathrm{neg}}+E_{\mathrm{DC,Ny}},
```

where $`u_-`$ now collects the bins strictly above Nyquist and $`q_{\mathrm{DC,Ny}}`$ is
the part of $`q`$ in the DC and Nyquist bins. In the continuous theory these have
measure zero; in the demo they are included in the "$`2E_{\mathrm{neg}}`$" column.

---

## 4. Worked examples

### Example 1: the identity on six signals and one failing case

`demo_nuttall.py`, N1 ($`f_s=200`$ Hz, $`T=10`$ s). "$`E`$" is the sum
$`\sum(\mathcal H\{x\}-q)^2/f_s`$. "$`2E_{\rm neg}`$" is computed from the FFT of
$`u=x+iq`$ with no reference to $`\mathcal H`$. The residual is
$`\max|\mathcal H\{x\}-q+2\,\mathrm{Im}\,u_-+q_{\rm DC,Ny}|`$.

| signal | $`E`$ | $`2E_{\rm neg}`$ | residual | $`E/\|x\|^2`$ |
|---|---|---|---|---|
| AM, $`W=2`$, $`f_0=20`$ | 3.79e-26 | 3.79e-26 | 1.1e-15 | 6.7e-27 |
| FM, $`\beta=3`$ | 4.58e-26 | 4.58e-26 | 1.2e-15 | 9.2e-27 |
| AM-FM | 5.20e-26 | 5.20e-26 | 1.4e-15 | 9.2e-27 |
| chirp 5 to 35 Hz | 5.547e-3 | 5.547e-3 | 1.2e-15 | **1.11e-3** |
| Gaussian pulse, $`\omega_0s=2.5`$ | 3.082e-5 | 3.082e-5 | 2.0e-16 | **6.9e-4** |
| wide-band envelope on 3 Hz carrier | 1.830 | 1.830 | 1.6e-15 | **0.314** |
| AM, $`W=25>f_0=20`$ | 1.2500 | 1.2500 | 1.1e-15 | **0.222** |

The two energy columns agree to the printed digits and the pointwise identity holds
to $`10^{-15}`$ in every row: Theorem N is an exact algebraic fact, not an
approximation. AM, FM and AM-FM with the carrier clear of the modulation sit at the
round-off floor. The chirp puts 0.11% of the signal energy into the error. The last two rows are the failures:
the "wide-band envelope" row uses a 3 Hz carrier whose amplitude is
$`1+0.5\,w(t)`$ with $`w`$ unit-variance noise band-limited to 10 Hz, and puts
31% of the signal energy into the error.

![cases](figures/nuttall_cases.png)

### Example 2: Gaussian pulse, error energy against the closed form

N2 (carrier 5 Hz, $`f_s=100`$ Hz, $`T=400`$ s; take the envelope bandwidth as
$`W=1/(2\pi s)`$ so that $`\omega_0s=f_0/W`$):

| $`W/f_0`$ | 2.00 | 1.00 | 0.667 | 0.500 | 0.400 | 0.333 | 0.286 |
|---|---|---|---|---|---|---|---|
| $`\omega_0s`$ | 0.5 | 1.0 | 1.5 | 2.0 | 2.5 | 3.0 | 3.5 |
| $`E`$ measured | 1.3523e-2 | 8.8688e-3 | 2.8647e-3 | 5.2666e-4 | 5.7208e-5 | 3.7213e-6 | 1.4581e-7 |
| $`s\sqrt\pi\,\mathrm{erfc}(\omega_0s)`$ | 1.3526e-2 | 8.8747e-3 | 2.8685e-3 | 5.2783e-4 | 5.7400e-5 | 3.7390e-6 | 1.4674e-7 |
| ratio | 0.9998 | 0.9993 | 0.9987 | 0.9978 | 0.9967 | 0.9953 | 0.9937 |
| $`E/\|x\|^2`$ measured | 0.539 | 0.230 | 0.0612 | 9.17e-3 | 8.10e-4 | 4.40e-5 | 1.48e-6 |
| $`\dfrac{2\,\mathrm{erfc}}{1+e^{-k^2}}`$ | 0.539 | 0.230 | 0.0613 | 9.19e-3 | 8.12e-4 | 4.42e-5 | 1.49e-6 |

The closed form is reproduced to better than 1% in every column (the small, slowly
growing shortfall is the frequency-grid resolution of a finite record). The
error energy is a Gaussian tail in $`f_0/W`$: above 50% when the envelope is twice as
wide in frequency as the carrier, below 1% from $`W/f_0\approx0.5`$.

![scaling](figures/nuttall_scaling.png)

*Left: relative error energy against $`W/f_0`$, measured (blue) and closed form (red
dashed). Right: the cosine envelope of Example 3.*

### Example 3: cosine envelope, a step at $`W=f_0`$

N3 ($`f_0=20`$ Hz, $`m=0.5`$, $`f_s=100`$ Hz, $`T=10`$ s): $`E/\|x\|^2`$ is between
$`3.1\times10^{-27}`$ and $`4.2\times10^{-27}`$ for $`W=2,5,10,15,19,20`$ Hz and equals
$`0.2222`$ for each of $`W=21,22,25,28`$, which is $`m^2/(1+m^2/2)=0.25/1.125`$. The
absolute error energy is $`E=1.2500=m^2T/2`$. Unlike the Gaussian envelope, the
relative error does not grow smoothly with $`W`$: it is a step at $`W=f_0`$ whose
height depends only on the depth $`m`$ (right panel of the figure above).

### Example 4: FM tone, error energy grows like $`\varepsilon^4`$

N4 ($`f_0=1`$ Hz, $`T=20`$ s):

| $`\varepsilon`$ | 0.1 | 0.2 | 0.4 | 0.8 | 1.5 | 3.0 |
|---|---|---|---|---|---|---|
| $`E/\|x\|^2`$ measured | 6.2104e-6 | 9.7521e-5 | 1.4545e-3 | 1.8630e-2 | 0.15537 | 1.8556 |
| series of Section 3.6, item 6 | 6.2104e-6 | 9.7521e-5 | 1.4545e-3 | 1.8630e-2 | 0.15537 | 1.8556 |
| $`4J_2(\varepsilon)^2`$ | 6.2396e-6 | 9.9335e-5 | 1.5578e-3 | 2.2993e-2 | 0.21546 | 0.94514 |
| $`\varepsilon^4/16`$ | 6.2500e-6 | 1.0000e-4 | 1.6000e-3 | 2.5600e-2 | 0.31641 | 5.0625 |

The series equals the measurement to all printed digits. The log-log slope of the
measured energy between $`\varepsilon=0.1`$ and $`0.2`$ is $`3.97`$, close to 4. The
leading approximation $`4J_2^2`$ is within 2% up to $`\varepsilon=0.2`$ and 7% at $`\varepsilon=0.4`$; at $`\varepsilon=3`$,
where the FM index is far outside the narrow-band regime, it is off by a factor of
two and $`\varepsilon^4/16`$ by a factor of 2.7 in the other direction. Relative to
the amplitude result of [bedrosian.md](bedrosian.md) (error $`\approx\varepsilon^2/4`$),
squaring and integrating gives the fourth power.

![fm](figures/nuttall_fm.png)

### Example 5: a negative-frequency $`u`$ is the worst case

Keep $`x=\cos2\pi\,5t`$ and choose the phase $`\varphi=-2\pi\,5t`$ (so
$`q=-\sin2\pi\,5t`$ and $`u=e^{-i2\pi5t}`$ lies entirely at negative frequency). N5
(d) gives $`E/\|x\|^2=4.0000`$ ($`E=20.0000`$, $`\|x\|^2=5.0000`$): the quadrature
function has the wrong sign everywhere and $`\mathcal H\{x\}-q=2\mathcal H\{x\}`$.

---

## 5. What this means for HHT

1. **Two questions, two theorems.** Bedrosian answers "is the carrier-times-envelope
   formula exact?" with a yes/no spectral condition on $`a`$. The Nuttall-type
   identity answers "for a given $`(a,\varphi)`$, how much energy is wrong?" for
   arbitrary phase. Both reduce to *no negative frequencies in $`a\,e^{i\varphi}`$*.
2. **The index needs the quadrature.** $`E`$ is computed from $`u=a\,e^{i\varphi}`$.
   Given only the data $`x`$, $`a`$ and $`\varphi`$ are not known; that is deficiency
   one in Huang 2009's list. In a demo you can build $`q`$; on measured data you
   cannot, which is why Huang 2009 moves to normalisation and direct-quadrature
   methods.
3. **It is a global number.** $`E`$ integrates over the record and says nothing about
   where the error sits. The pointwise identity $`-2\,\mathrm{Im}\,u_-`$ does, but also
   requires $`u`$.
4. **Small $`E`$ does not mean small frequency error.** Energy is dominated by the
   large-amplitude parts of the record; a small relative $`E`$ can still hide large
   instantaneous-frequency errors where the amplitude is small (the point made by
   Picinbono as reported in Huang 2009). The FM example of
   [bedrosian.md](bedrosian.md) shows how an amplitude error turns into an
   instantaneous-frequency error through the phase.
5. **Rule of thumb for amplitude-modulated IMFs.** For Gaussian-like envelopes a
   relative error energy below 1% needs $`W/f_0\lesssim0.5`$ (Example 2), that is,
   an envelope no wider in frequency than half the carrier.

---

## 6. Pitfalls

* **$`E`$ belongs to the decomposition, not to the signal.** The same $`x`$ can be
  written as $`a\cos\varphi`$ in many ways. For $`x=\cos2\pi\,5t`$, $`a=1`$,
  $`\varphi=2\pi\,5t`$ gives $`E/\|x\|^2=3.5\times10^{-28}`$, while $`a=1.5`$ with
  $`q=\mathrm{sgn}(\sin2\pi\,5t)\sqrt{1.5^2-x^2}`$ (same $`x`$, a different but equally
  legitimate amplitude and phase) gives $`E/\|x\|^2=1.007`$ (N5 b), and the pointwise
  identity still holds to $`1.7\times10^{-15}`$. The Hilbert transform picks one
  particular split; $`E`$ measures how far *your* split is from it.
* **$`E=0`$ does not mean $`|z|`$ is the amplitude you wrote.** With
  $`a=1+1.5\cos2\pi\,2t`$ (negative on 26.0% of samples) and carrier 20 Hz,
  $`E/\|x\|^2=3.7\times10^{-27}`$, yet $`\max\bigl||z|-a\bigr|=1.000`$ and
  $`\max\bigl||z|-|a|\bigr|=1.7\times10^{-13}`$ (N5 a): the analytic signal reports
  $`|a|`$, not $`a`$.
* **A constant phase offset costs nothing.** Adding $`0.7`$ rad to $`\varphi`$ leaves
  $`E/\|x\|^2=3.6\times10^{-27}`$ (N5 c): the shift rotates all of $`u`$ and does not
  move energy across zero frequency.
* **Sampled data.** DC and Nyquist bins need the separate treatment of Section 3.7;
  and a finite record resolves the envelope tail only to the width of a frequency
  bin (the 0.6% shortfall at $`\omega_0s=3.5`$ in Example 2).
* **Do not read $`E`$ as a bound on instantaneous-frequency error.** See Section 5,
  point 4.

---

## 7. Exercises

1. Prove Step 4 of Section 3 for a concrete case: show that
   $`\int u_-^2dt=0`$ for $`u_-=\tfrac m2e^{-i\Omega t}`$ over an integer number of
   periods, and then use Steps 3 to 5 to compute $`E`$ for $`m=0.5`$, $`T=10`$ s.
2. For the cosine envelope with $`m=0.9`$, predict $`E`$ and $`E/\|x\|^2`$ for
   $`W>f_0`$ and compare with a run.
3. For the Gaussian envelope, how large must $`\omega_0s`$ (equivalently how small
   $`W/f_0`$) be for $`E/\|x\|^2\le10^{-2}`$ and $`\le10^{-3}`$?
4. Prove that choosing $`\varphi\to-\varphi`$ gives $`E=4\|x\|^2`$ when $`x`$ has no DC
   component, and explain what it means for the choice of $`(a,\varphi)`$.
5. For the FM tone, find the modulation depth $`\varepsilon`$ at which
   $`E/\|x\|^2`$ reaches $`10^{-3}`$ and $`10^{-2}`$, using the series and the
   $`\varepsilon^4/16`$ approximation.
6. Using the envelope $`a=1+1.5\cos2\pi\,2t`$, explain why $`E=0`$ although $`a`$
   changes sign, and what $`|z|`$ and $`\arg z`$ report.

---

## 8. Solutions

### Exercise 1

$`\int_0^Tu_-^2dt=\tfrac{m^2}{4}\int_0^Te^{-2i\Omega t}dt=\tfrac{m^2}{4}\cdot\frac{1-e^{-2i\Omega T}}{2i\Omega}=0`$
when $`\Omega T`$ is a multiple of $`\pi`$ (an integer number of half periods), which
is the discrete counterpart of "the integrand of the Parseval sum is zero". Then
$`\mathrm{Im}\,u_-=-\tfrac m2\sin\Omega t`$, so $`\mathcal H\{x\}-q=m\sin\Omega t`$ and

```math
E=\int_0^Tm^2\sin^2\Omega t\,dt=\frac{m^2T}2=\frac{0.25\cdot10}{2}=1.25 ,
```

which is $`2\int|u_-|^2dt=2\cdot\tfrac{m^2}4T=1.25`$ and the value measured in Example 3
($`1.2500`$, and $`1.2500`$ in the $`2E_{\rm neg}`$ column of Example 1 for $`W=25`$).

### Exercise 2

With $`m=0.9`$: $`E=m^2T/2=0.81\cdot10/2=4.050`$ and
$`E/\|x\|^2=0.81/(1+0.405)=0.5765`$. Measured for $`W=21,25,28`$ Hz
($`f_0=20`$, $`T=10`$): $`E=4.0500`$ for each and $`E/\|x\|^2=0.57651`$ for each,
against the predicted $`0.57651`$. For $`m=0.5`$ the same calculation gives
$`E=1.2500`$, $`E/\|x\|^2=0.2222`$ (measured $`1.2500`$, $`0.2222`$).

### Exercise 3

Solve $`2\,\mathrm{erfc}(k)/(1+e^{-k^2})=\delta`$ for $`k=\omega_0s`$ by bisection:
$`k=1.980`$ for $`\delta=10^{-2}`$ and $`k=2.461`$ for $`\delta=10^{-3}`$. With
$`k=f_0/W`$ this is $`W/f_0=0.505`$ and $`0.406`$. Consistent with the table of
Example 2: at $`k=2.0`$ the relative error is $`9.2\times10^{-3}`$ and at $`k=2.5`$
it is $`8.1\times10^{-4}`$.

### Exercise 4

If $`\varphi\to-\varphi`$ then $`x`$ is unchanged and $`q\to-q`$, so
$`u\to\bar u`$, which has the mirrored spectrum. Suppose $`x`$ has no DC
component and $`q=\mathcal H\{x\}`$ in the original split, so $`u`$ was analytic and
$`E=0`$. Then $`\bar u`$ has *only* negative frequencies, $`u_-=\bar u`$, and
$`E=2\|\bar u\|^2=2\bigl(\|x\|^2+\|q\|^2\bigr)=4\|x\|^2`$ because $`\|\mathcal H\{x\}\|=\|x\|`$
without DC. Equivalently, $`\mathcal H\{x\}-(-q)=2\mathcal H\{x\}`$ with energy $`4\|x\|^2`$.
Measured (Example 5): $`20.0000=4\cdot5.0000`$. The lesson: the sign of the phase
matters, and a decomposition is only compatible with the Hilbert transform if
its $`u`$ has no negative frequencies.

### Exercise 5

From the series: $`E/\|x\|^2=10^{-3}`$ at $`\varepsilon=0.363`$ and $`10^{-2}`$ at
$`\varepsilon=0.671`$. The approximation $`\varepsilon^4/16`$ at these depths
gives $`1.08\times10^{-3}`$ and $`1.27\times10^{-2}`$, that is $`8\%`$ and $`27\%`$
too large. Direct measurement at $`\varepsilon=0.4`$ gives $`1.4545\times10^{-3}`$
(series $`1.4545\times10^{-3}`$, as in Example 4); at $`0.3`$, $`4.79\times10^{-4}`$;
at $`0.5`$, $`3.38\times10^{-3}`$. For a 1% energy budget one may therefore use FM
depths up to about $`0.67`$, but the $`\varepsilon^4/16`$ formula is not safe much
beyond $`0.4`$.

### Exercise 6

Theorem N constrains the spectrum of $`u=a\,e^{i\omega_0t}`$ with
$`a=1+1.5\cos\omega_Wt`$, $`W=2`$ Hz, $`f_0=20`$ Hz. The lines are at $`20`$ and
$`20\pm2`$ Hz, all positive, so $`u_-=0`$ and $`E=0`$ irrespective of the sign of
$`a`$. Measured $`E/\|x\|^2=3.7\times10^{-27}`$. But $`z=a\,e^{i\omega_0t}=|a|\,e^{i(\omega_0t+\pi)}`$
where $`a<0`$ (26.0% of the samples), so $`|z|=|a|`$ and $`\arg z`$ jumps by $`\pi`$
at each zero crossing. Measured: $`\max\bigl||z|-a\bigr|=1.000`$ and
$`\max\bigl||z|-|a|\bigr|=1.7\times10^{-13}`$. $`E=0`$ certifies that
$`\mathcal H\{x\}=a\sin\omega_0t`$ and nothing more; it does not promise that
$`|z|`$ and $`\arg z`$ are the amplitude and phase you assigned.

---

## 9. References

* A. H. Nuttall, E. Bedrosian, "On the quadrature approximation to the Hilbert transform of modulated signals," *Proc. IEEE* **54**(10), 1458-1459 (1966). doi:10.1109/PROC.1966.5138
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868-869 (1963). doi:10.1109/PROC.1963.2308
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177-229 (2009). doi:10.1142/S1793536909000096
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520-538 (1992). doi:10.1109/5.135376
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995).
* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
