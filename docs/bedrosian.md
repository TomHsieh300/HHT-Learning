# Bedrosian's Theorem: When Is the Hilbert Transform of an Amplitude-Modulated Wave Exact?

*Companion to [hilbert_transform.md](hilbert_transform.md),
[instantaneous_frequency.md](instantaneous_frequency.md) and [imf.md](imf.md).
中文版：[bedrosian.zh-TW.md](bedrosian.zh-TW.md).
All numbers below are printed by [`demo_bedrosian.py`](demo_bedrosian.py).*

*See also: [nuttall.md](nuttall.md) (the energy-sense error when the Bedrosian condition fails), [huang_instantaneous_frequency.md](huang_instantaneous_frequency.md) and [analytic_signal.md](analytic_signal.md).*

---

## 1. Why you should care

The whole Hilbert–Huang pipeline rests on one innocent-looking step. EMD hands us
an IMF that we *write* as

```math
c(t)=a(t)\cos\varphi(t),
```

and then we compute its Hilbert transform and **claim** the result is

```math
\mathcal H\{c\}(t)=a(t)\sin\varphi(t),
```

so that the analytic signal is $`z=a\,e^{i\varphi}`$, its modulus is the amplitude
$`a`$ and its phase derivative is the instantaneous frequency. Nothing in the
definition of the Hilbert transform says this is true. It is true only under a
condition, and **Bedrosian's theorem is the cleanest statement of that
condition**. When the condition fails, the "amplitude" and "frequency" you read
off are not the $`a`$ and $`\dot\varphi`$ you put in.

This tutorial gives the statement, a complete proof, an *exact* formula for the
error when the theorem does not apply, and numerical experiments for each case.

**Conventions.** $`\mathcal H\{x\}`$ is the Hilbert transform, with Fourier
multiplier $`-i\,\mathrm{sgn}(\omega)`$, so $`\mathcal H\{\cos\omega_0 t\}=\sin\omega_0 t`$
for $`\omega_0>0`$. The Fourier transform is
$`\hat x(\omega)=\int x(t)e^{-i\omega t}\,dt`$. "Low-pass" means the spectrum is
confined to $`|\omega|<\omega_0`$ and "high-pass" means confined to $`|\omega|>\omega_0`$.

---

## 2. The statement

> **Theorem (Bedrosian, 1963).** Let $`f`$ and $`g`$ be real, square-integrable
> signals. If $`\hat f(\omega)=0`$ for $`|\omega|>\omega_0`$ (low-pass) and
> $`\hat g(\omega)=0`$ for $`|\omega|<\omega_0`$ (high-pass), then
>
> ```math
> \mathcal H\{f\,g\}=f\,\mathcal H\{g\}.
> ```
>
> The same holds, in the sense of tempered distributions, when $`f`$ or $`g`$ is a
> sinusoid or a finite sum of sinusoids plus a square-integrable part (for example
> $`g=\cos\omega_0t`$, or an envelope $`1+m\cos\omega_Wt`$); this is how it is applied below.

In words: *if the slow factor and the fast factor do not share any frequencies,
the Hilbert transform acts only on the fast factor, and the slow factor passes
through as an ordinary multiplier.*

Special case that matters for us: $`g(t)=\cos\omega_0 t`$ (a single frequency, so it
is trivially high-pass at the cut $`\omega_0`$) and $`f=a(t)`$ with spectrum inside
$`|\omega|<\omega_0`$:

```math
\mathcal H\{a(t)\cos\omega_0 t\}=a(t)\sin\omega_0 t\qquad\text{if }\ \hat a(\omega)=0\ \text{for}\ |\omega|\ge\omega_0 .
```

**Summary of the condition:** *the envelope may not contain any frequency as high
as the carrier.* That single sentence is what you check in practice.

---

## 3. Proof

### 3.1 Fourier-domain proof

Take the Fourier transform of the product. Multiplication in time is
convolution in frequency:

```math
\widehat{fg}(\omega)=\frac1{2\pi}\int_{-\infty}^{\infty}\hat f(\nu)\,\hat g(\omega-\nu)\,d\nu .
```

Because $`\hat f(\nu)=0`$ for $`|\nu|>\omega_0`$, only $`|\nu|\le\omega_0`$ contributes.
Because $`\hat g(\omega-\nu)=0`$ for $`|\omega-\nu|<\omega_0`$, only $`|\omega-\nu|\ge\omega_0`$
contributes. So every surviving pair satisfies

```math
|\nu|\le\omega_0\le|\omega-\nu| .
```

**Key step.** For such a pair, $`\mathrm{sgn}(\omega)=\mathrm{sgn}(\omega-\nu)`$.
Indeed $`\omega=(\omega-\nu)+\nu`$, and the first term is at least as large in
magnitude as the second, so the sum has the sign of the first. (The two boundary
cases $`|\nu|=|\omega-\nu|=\omega_0`$ form a set of measure zero in the integral
and do not matter.)

Now apply the Hilbert multiplier $`-i\,\mathrm{sgn}(\omega)`$ and use the key step
inside the integral:

```math
\begin{aligned}
\widehat{\mathcal H\{fg\}}(\omega)
&=-i\,\mathrm{sgn}(\omega)\,\frac1{2\pi}\int\hat f(\nu)\,\hat g(\omega-\nu)\,d\nu\\
&=\frac1{2\pi}\int\hat f(\nu)\,\bigl[-i\,\mathrm{sgn}(\omega-\nu)\,\hat g(\omega-\nu)\bigr]\,d\nu\\
&=\frac1{2\pi}\int\hat f(\nu)\,\widehat{\mathcal H\{g\}}(\omega-\nu)\,d\nu\\
&=\widehat{f\,\mathcal H\{g\}}(\omega).
\end{aligned}
```

The last line is again "convolution in frequency = product in time". Inverting
the Fourier transform gives $`\mathcal H\{fg\}=f\,\mathcal H\{g\}`$. $`\blacksquare`$

The only place the hypotheses were used is the key step: the sign of $`\omega`$ can
be moved from the product's frequency to the fast factor's frequency.

### 3.2 The same fact seen through the analytic signal (and an exact error formula)

This second view is more useful for HHT because it handles *nonlinear phase* and
gives the error in closed form.

Write the real signal as $`x=\mathrm{Re}\,u`$, where $`u=a\,e^{i\varphi}`$ with $`a`$ and
$`\varphi`$ real. Split $`u`$ into its positive- and negative-frequency parts,
$`u=u_++u_-`$ ($`u_+`$ has only $`\omega>0`$, $`u_-`$ only $`\omega<0`$).

The analytic signal of $`x=\tfrac12(u+\bar u)`$ keeps only the positive-frequency
half of $`x`$ and doubles it. The conjugate $`\bar u`$ has spectrum flipped in
sign, so its positive part is $`\overline{u_-}`$. Hence

```math
z=x+i\,\mathcal H\{x\}=u_++\overline{u_-} .
```

On the other hand $`u=x+i\,a\sin\varphi`$ (just the real and imaginary parts of
$`a\,e^{i\varphi}`$). Subtracting,

```math
z-u=\overline{u_-}-u_-=-2i\,\mathrm{Im}\,u_- ,
```

and reading off the imaginary part of the left side, $`\mathcal H\{x\}-a\sin\varphi`$:

```math
\boxed{\ \mathcal H\{a\cos\varphi\}(t)\;-\;a(t)\sin\varphi(t)\;=\;-2\,\mathrm{Im}\,u_-(t)\ },\qquad u=a\,e^{i\varphi}.
```

This is **exact**. It says:

* the "Bedrosian identity" $`\mathcal H\{a\cos\varphi\}=a\sin\varphi`$ holds **if and only
  if** $`\mathrm{Im}\,u_-\equiv0`$. That is the same as $`u_-\equiv0`$: a real $`u_-`$ would have a
  spectrum symmetric about $`\omega=0`$, and one that lies on $`\omega<0`$ only is then zero. So the
  identity holds exactly when $`u=a\,e^{i\varphi}`$ has **no negative-frequency content** (it is
  itself an analytic signal);
* otherwise the error is **twice the imaginary part of the negative-frequency
  tail of $`a\,e^{i\varphi}`$**, nothing more and nothing less.

For $`\varphi=\omega_0t`$ (pure carrier), $`u=a\,e^{i\omega_0 t}`$ has spectrum
$`\hat a(\omega-\omega_0)`$, which is supported on $`\omega>0`$ exactly when
$`\hat a(\nu)=0`$ for $`\nu\le-\omega_0`$. Because $`a`$ is real, $`\hat a`$ is
symmetric in magnitude, so this is the condition $`\hat a(\nu)=0`$ for
$`|\nu|\ge\omega_0`$, which is Bedrosian's hypothesis. The two proofs agree.

### 3.3 A bound that applies to any envelope

The negative-frequency part is
$`u_-(t)=\frac1{2\pi}\int_{-\infty}^{0}\hat a(\omega-\omega_0)e^{i\omega t}\,d\omega`$, so
$`|u_-|\le\frac1{2\pi}\int_{-\infty}^{-\omega_0}|\hat a(\nu)|\,d\nu`$. Using the
symmetry of $`|\hat a|`$ and the error formula above,

```math
\max_t\bigl|\mathcal H\{a\cos\omega_0t\}-a\sin\omega_0t\bigr|\ \le\ \frac1{\pi}\int_{\omega_0}^{\infty}|\hat a(\nu)|\,d\nu .
```

The error is controlled by **how much of the envelope's spectrum lies above the
carrier frequency**. If the envelope has a tail beyond $`\omega_0`$ the error is
small but not zero; if its spectrum is strictly confined below $`\omega_0`$ it is zero.

---

## 4. Worked examples

### Example 1: a cosine envelope (the cleanest test)

Let $`x=(1+m\cos\omega_Wt)\cos\omega_0t`$ with $`m=0.5`$, carrier $`f_0=20`$ Hz
and envelope frequency $`W`$ (in Hz), where $`\omega_0=2\pi f_0`$ and $`\omega_W=2\pi W`$. Expand into three lines:

```math
x=\cos\omega_0t+\tfrac m2\cos(\omega_0+\omega_W)t+\tfrac m2\cos(\omega_0-\omega_W)t .
```

* **If $`W<f_0`$:** all three frequencies are positive, $`\mathcal H`$ turns each cosine into the
  matching sine, and the result is $`(1+m\cos\omega_Wt)\sin\omega_0t`$. Exact.
* **If $`W>f_0`$:** the lower sideband $`\cos(\omega_0-\omega_W)t`$ has *negative*
  frequency. As a real cosine it is the same function as $`\cos(\omega_W-\omega_0)t`$,
  a positive-frequency wave, so $`\mathcal H`$ gives $`+\sin(\omega_W-\omega_0)t`$, not the
  $`\sin(\omega_0-\omega_W)t=-\sin(\omega_W-\omega_0)t`$ that Bedrosian's formula
  would predict. The sign of that one sideband is wrong, so the error is

```math
\mathcal H\{x\}-a\sin\omega_0t=m\,\sin\bigl((\omega_W-\omega_0)t\bigr),\qquad\text{amplitude }m .
```

(This also follows from the boxed formula, since $`u_-=\tfrac m2e^{i(\omega_0-\omega_W)t}`$.)

Measured (`demo_bedrosian.py`, B1; error = $`\max|\mathcal H\{x\}-a\sin\omega_0t|`$):

| W (Hz) | 2 | 5 | 10 | 15 | 19 | 20 | 21 | 22 | 25 | 28 |
|---|---|---|---|---|---|---|---|---|---|---|
| error | 3e-13 | 2e-13 | 2e-13 | 3e-13 | 3e-13 | 3e-13 | **0.500** | **0.499** | **0.500** | **0.499** |
| predicted | 0 | 0 | 0 | 0 | 0 | 0 | m | m | m | m |

The error is round-off until $`W`$ crosses $`f_0`$, then jumps to exactly $`m=0.5`$.
(Values $`W>30`$ Hz are omitted because $`f_0+W`$ would exceed the 50 Hz Nyquist
frequency and alias.)

![spectra](figures/bedrosian_spectra.png)

*Left: $`W=10`$ Hz, every line at positive frequency. Right: $`W=28`$ Hz, the lower
sideband at $`f_0-W=-8`$ Hz folds to $`+8`$ Hz (red zero line): the cause of the error.*

### Example 2: the product form with a random low-pass signal

Test the theorem in its original form $`\mathcal H\{fg\}=f\,\mathcal H\{g\}`$ with
$`g=\cos 2\pi\,30t`$ and $`f`$ band-limited white noise with cutoff $`B`$
(unit variance). Relative RMS error (B2):

| B (Hz) | 5 | 15 | 25 | 29 | **31** | **40** |
|---|---|---|---|---|---|---|
| rms error / rms($`fg`$) | 2e-13 | 2e-13 | 2e-13 | 2e-13 | **0.229** | **0.690** |

Exact for every cutoff up to 29 Hz, then immediately wrong once the noise reaches
past the 30 Hz carrier, and worse the further it reaches.

### Example 3: a smooth (Gaussian) envelope has a graceful failure

For $`a(t)=e^{-t^2/2s^2}`$ we have $`\hat a(\nu)=s\sqrt{2\pi}\,e^{-s^2\nu^2/2}`$,
which is **never exactly zero**, so the theorem never strictly applies, yet the
bound of section 3.3 evaluates in closed form:

```math
\frac1\pi\int_{\omega_0}^{\infty}s\sqrt{2\pi}\,e^{-s^2\nu^2/2}d\nu
=\mathrm{erfc}\!\Bigl(\frac{\omega_0 s}{\sqrt2}\Bigr).
```

Measured error versus this bound for a 5 Hz carrier (B3):

| $`\omega_0 s`$ | 0.5 | 1.0 | 1.5 | 2.0 | 2.5 | 3.0 | 3.5 |
|---|---|---|---|---|---|---|---|
| measured | 0.358 | 0.177 | 0.0726 | 0.0242 | 6.5e-3 | 1.4e-3 | 2.4e-4 |
| bound erfc | 0.617 | 0.317 | 0.134 | 0.0455 | 0.0124 | 2.7e-3 | 4.7e-4 |
| ratio | 0.58 | 0.56 | 0.54 | 0.53 | 0.53 | 0.52 | 0.52 |

The bound is never violated and is tight within a factor of about two. The error
falls like the Gaussian tail and is below 1% from $`\omega_0 s\approx2.5`$ on, where the
envelope's standard deviation spans about 0.4 carrier periods (so its full width at
half maximum is about one carrier period). Smooth envelopes are forgiving.

![gaussian](figures/bedrosian_gaussian.png)

### Example 4: nonlinear phase (frequency modulation)

Bedrosian's product theorem is stated for a *pure carrier*; an IMF has a *varying*
phase. The boxed formula of section 3.2 still applies. Take
$`x=\cos(\omega_0t+\varepsilon\sin\omega_0t)`$, so $`a\equiv1`$ and
$`u=e^{i\varphi}`$. The Jacobi–Anger expansion

```math
e^{i\varepsilon\sin\omega_0 t}=\sum_{n=-\infty}^{\infty}J_n(\varepsilon)\,e^{in\omega_0t}
\ \Longrightarrow\
u=\sum_n J_n(\varepsilon)\,e^{i(1+n)\omega_0t}
```

has components at frequencies $`(1+n)\omega_0`$, and the negative-frequency ones are
$`n\le-2`$. By the boxed formula

```math
\mathcal H\{x\}-\sin\varphi=-2\sum_{n\le-2}J_n(\varepsilon)\,\sin\bigl((1+n)\omega_0t\bigr).
```

For small $`\varepsilon`$, $`J_n(\varepsilon)\approx(\varepsilon/2)^{|n|}/|n|!`$, so the
leading term is $`n=-2`$ with size $`2J_2(\varepsilon)\approx\varepsilon^2/4`$. The error
therefore grows like $`\varepsilon^2`$: halve the modulation depth and the error
drops fourfold. Measured (B4, $`f_0=1`$ Hz):

| $`\varepsilon`$ | 0.1 | 0.2 | 0.4 | 0.8 | 1.5 |
|---|---|---|---|---|---|
| max error, measured | 0.00250 | 0.00998 | 0.03969 | 0.15510 | 0.50482 |
| max error, series (all $`n\le-2`$) | 0.00250 | 0.00998 | 0.03969 | 0.15510 | 0.50482 |
| $`2J_2(\varepsilon)`$ (leading term) | 0.00250 | 0.00997 | 0.03947 | 0.15164 | 0.46418 |
| IF error, measured (Hz) | 0.0026 | 0.0107 | 0.0452 | 0.1996 | 0.7956 |

The series reproduces the measured error to $`3\times10^{-14}`$ (at $`\varepsilon=0.8`$),
confirming the exact formula, and the leading term is a good approximation while
$`\varepsilon\lesssim0.5`$. The last row is the instantaneous-frequency error this
creates; its $`\varepsilon=0.4`$ and $`\varepsilon=0.1`$ entries are the floors
quoted in [instantaneous_frequency.md](instantaneous_frequency.md).

![fm](figures/bedrosian_fm.png)

*The measured error (grey) coincides with the folded-sideband series (red dashed).*

### Example 5: checking analyticity directly

The two views are the same statement. For $`u=(1+0.5\cos 2\pi Wt)\,e^{i2\pi\,20t}`$ the fraction
of energy at negative frequency is (B5): $`7.8\times10^{-28}`$ for $`W=10`$,
$`1.1\times10^{-27}`$ for $`W=19`$, $`1.1\times10^{-27}`$ for $`W=20`$, and
**5.6%** for $`W=25`$. Zero (to round-off) exactly when the envelope stays below the
carrier.

---

## 5. What this means for HHT

1. **An IMF must be narrow-band relative to its own frequency.** Roughly: the
   envelope spectrum must stay below the carrier, and the phase must not be so
   strongly modulated that $`a\,e^{i\varphi}`$ acquires negative frequencies.
   Example 1 is a *two-component* beat; a signal like
   $`(1+0.5\cos 2\pi\,25t)\cos 2\pi\,20t`$ is not a single oscillation with a slowly
   varying amplitude at all, and the analytic signal cannot represent it
   correctly (see [imf.md](imf.md) for what counts as one oscillation).
2. **Bedrosian is sufficient, not necessary.** The exact criterion is
   "$`a\,e^{i\varphi}`$ has no negative frequencies"; Bedrosian's version is the
   convenient special case for a pure carrier. Necessary-and-sufficient
   conditions for the product identity in general were studied by Xu and Yan (see
   references).
3. **The error is a *distortion of amplitude and frequency together*.** From the
   boxed formula the false component sits at the *mirror* frequency
   $`|\omega_0-\omega_W|`$; this is why strong-modulation errors show up as ripples
   in the instantaneous frequency.
4. **A cheap diagnostic.** Reconstructing $`\mathrm{Re}\,z`$ and comparing it to the
   data proves nothing (it always matches). Look instead at the **fraction of
   samples where the instantaneous frequency is negative or the amplitude
   collapses toward zero**; both are symptoms of a Bedrosian violation or of an
   input that is not an IMF. The `dropped` value returned by
   `hht.hilbert_spectrum` (see [hilbert_spectrum.md](hilbert_spectrum.md))
   reports exactly the weight carried by samples that cannot be placed.
5. **Sampling matters too.** The theorem needs *all* sidebands $`f_0\pm W`$ to lie
   below the Nyquist frequency; otherwise the aliased sideband lands where it does
   not belong and breaks the identity for a different reason.

---

## 6. Exercises

1. Prove directly (without Fourier transforms) that $`\mathcal H\{\cos(\omega_W t)\cos(\omega_0 t)\}=\cos(\omega_Wt)\sin(\omega_0t)`$ for $`\omega_W<\omega_0`$
   using the product-to-sum identity, and find for which $`\omega_W`$ it fails.
2. Let $`m=1.5`$ so the envelope $`1+m\cos\omega_Wt`$ changes sign. Is the identity still
   valid for $`W<f_0`$? What do $`|z|`$ and $`\arg z`$ report for the amplitude and the
   phase when the envelope crosses zero?
3. For the FM example keep only the $`n=-2`$ term of the error and differentiate
   $`\delta\theta\approx\mathrm{err}\cdot\cos\varphi`$ to show that the peak
   instantaneous-frequency error is about $`2J_2(\varepsilon)f_0`$. Compare with the last row of the table.
4. Run `demo_bedrosian.py` with $`m=0.9`$ instead of $`0.5`$. Which numbers change and which do not?
5. Take the Gaussian envelope with $`\omega_0s=1`$. Roughly how many carrier cycles
   fit in one standard deviation of the envelope? Is the error still acceptable
   for an application that needs 1% amplitude accuracy?

---

## 7. Solutions

### Exercise 1

Write $`\omega_W<\omega_0`$ and use $`\cos A\cos B=\tfrac12\cos(A-B)+\tfrac12\cos(A+B)`$:

```math
\cos\omega_Wt\,\cos\omega_0t=\tfrac12\cos(\omega_0-\omega_W)t+\tfrac12\cos(\omega_0+\omega_W)t .
```

Both frequencies $`\omega_0\mp\omega_W`$ are positive, and $`\mathcal H\{\cos\omega t\}=\sin\omega t`$ for $`\omega>0`$, so

```math
\mathcal H\{\cos\omega_Wt\,\cos\omega_0t\}=\tfrac12\sin(\omega_0-\omega_W)t+\tfrac12\sin(\omega_0+\omega_W)t=\cos\omega_Wt\,\sin\omega_0t ,
```

where the last step is $`\sin A\cos B=\tfrac12\bigl(\sin(A-B)+\sin(A+B)\bigr)`$ with $`A=\omega_0t`$, $`B=\omega_Wt`$. $`\blacksquare`$

**Where it fails.** The proof only needs $`\omega_0-\omega_W\ge0`$. At $`\omega_W=\omega_0`$ the lower line becomes a constant, $`\tfrac12\cos0=\tfrac12`$, and $`\mathcal H\{\text{const}\}=0=\tfrac12\sin0`$, so the identity **still holds** at $`\omega_W=\omega_0`$ (the table in Example 1 shows round-off error at $`W=20`$). For $`\omega_W>\omega_0`$ the lower line $`\tfrac12\cos(\omega_0-\omega_W)t=\tfrac12\cos(\omega_W-\omega_0)t`$ is mapped to $`+\tfrac12\sin(\omega_W-\omega_0)t`$ instead of $`\tfrac12\sin(\omega_0-\omega_W)t=-\tfrac12\sin(\omega_W-\omega_0)t`$, giving an error $`\sin(\omega_W-\omega_0)t`$ of amplitude $`1`$. So there is no "first failing $`\omega_W`$": the identity holds for every $`\omega_W\le\omega_0`$ and fails for every $`\omega_W>\omega_0`$. Numerically ($`f_0=20`$ Hz, $`f_s=100`$ Hz, $`T=10`$ s):

```python
import numpy as np
from hht import hilbert
fs, f0 = 100.0, 20.0
t = np.arange(0, 10, 1 / fs)
for W in (10, 19, 20, 20.5, 21, 28):
    x = np.cos(2*np.pi*W*t) * np.cos(2*np.pi*f0*t)
    print(W, np.max(np.abs(hilbert(x) - np.cos(2*np.pi*W*t) * np.sin(2*np.pi*f0*t))))
```

The maximum error is $`1.2\times10^{-13}`$ to $`3.1\times10^{-13}`$ for $`W=5,\,10,\,15,\,19,\,20`$ and jumps to between $`0.998`$ and $`1.000`$ for every $`W\ge20.5`$ tested (20.5, 21, 22, 25, 28), the amplitude $`1`$ predicted above.

### Exercise 2

**Validity.** Yes. Bedrosian's theorem constrains only the *spectrum* of the envelope, not its sign. With $`m=1.5`$ and $`W<f_0`$ the three lines of $`x=(1+m\cos\omega_Wt)\cos\omega_0t`$ are still at positive frequencies, so $`\mathcal H\{x\}=a\sin\omega_0t`$ with $`a=1+m\cos\omega_Wt`$ exactly. Measured $`\max|\mathcal H\{x\}-a\sin\omega_0t|`$ for $`f_0=20`$ Hz: $`5.2\times10^{-13}`$ ($`W=2`$), $`3.2\times10^{-13}`$ ($`W=5`$), $`3.2\times10^{-13}`$ ($`W=10`$), $`5.3\times10^{-13}`$ ($`W=19`$).

**What $`z`$ reports.** Since $`z=a\,e^{i\omega_0t}`$ and $`a`$ can be negative, $`z=|a|\,e^{i(\omega_0t+\pi)}`$ wherever $`a<0`$. Therefore $`|z|=|a|`$ (not $`a`$): the amplitude is the *absolute value* of the envelope, with a kink at each zero crossing, and $`\arg z=\omega_0t+\pi`$ (mod $`2\pi`$): the phase jumps by $`\pi`$ at every zero crossing. The phase is therefore not the carrier phase $`\omega_0t`$, and the instantaneous frequency (derivative of the unwrapped phase) gets a spurious spike at each crossing. For $`W=2`$ Hz, $`f_0=20`$ Hz, $`f_s=100`$ Hz:

```python
from hht import analytic_signal, instantaneous_frequency
a = 1 + 1.5*np.cos(2*np.pi*2*t)
x = a * np.cos(2*np.pi*20*t)
z = analytic_signal(x)
r = instantaneous_frequency(x, fs)
```

gives $`\max\bigl||z|-|a|\bigr|=1.7\times10^{-13}`$; $`\arg z-\omega_0t`$ equals $`0`$ (to $`7\times10^{-13}`$) where $`a>0`$ and $`\pm\pi`$ where $`a<0`$ (26% of the samples); and the instantaneous frequency equals 20 Hz (to $`5\times10^{-12}`$) except for 2 samples at each of the 40 zero crossings (80 samples in all), where it reads $`-5`$ Hz. So the identity $`\mathcal H\{x\}=a\sin\omega_0t`$ survives, but reading $`|z|`$ and $`\arg z`$ as $`a`$ and $`\varphi`$ is correct only while the envelope keeps one sign.

### Exercise 3

**Error term.** From the boxed series with $`n=-2`$ and $`J_{-2}=J_2`$,

```math
\mathrm{err}\approx-2J_{-2}(\varepsilon)\sin\bigl((1-2)\omega_0t\bigr)=2J_2(\varepsilon)\sin\omega_0t .
```

**Phase error.** Write the analytic signal as $`z=\cos\varphi+i(\sin\varphi+\mathrm{err})`$. Its phase is $`\theta=\varphi+\delta\theta`$ with, to first order in $`\mathrm{err}`$,

```math
\delta\theta=\arg\bigl(e^{i\varphi}+i\,\mathrm{err}\bigr)-\varphi\approx\mathrm{err}\,\cos\varphi .
```

For small $`\varepsilon`$, $`\varphi\approx\omega_0t`$, so

```math
\delta\theta\approx2J_2\sin\omega_0t\,\cos\omega_0t=J_2(\varepsilon)\sin2\omega_0t .
```

**Frequency error.** The instantaneous-frequency error is $`\frac1{2\pi}\frac{d}{dt}\delta\theta`$:

```math
\delta f=\frac1{2\pi}\,2\omega_0J_2(\varepsilon)\cos2\omega_0t=2J_2(\varepsilon)f_0\cos2\omega_0t ,
```

whose peak is $`2J_2(\varepsilon)f_0`$. $`\blacksquare`$

**Comparison** ($`f_0=1`$ Hz; the "$`n=-2`$ only" row differentiates $`\mathrm{err}_{n=-2}\cos\varphi`$ numerically with the true $`\varphi`$; "measured" is the last row of the Example 4 table):

| $`\varepsilon`$ | 0.1 | 0.2 | 0.4 | 0.8 | 1.5 |
|---|---|---|---|---|---|
| $`2J_2(\varepsilon)f_0`$ | 0.00250 | 0.00997 | 0.03947 | 0.15164 | 0.46418 |
| $`n=-2`$ only, true $`\varphi`$ | 0.0025 | 0.0102 | 0.0430 | 0.1951 | 0.7573 |
| measured IF error (Hz) | 0.0026 | 0.0107 | 0.0452 | 0.1996 | 0.7956 |
| measured / $`2J_2f_0`$ | 1.04 | 1.07 | 1.15 | 1.32 | 1.71 |

The formula is accurate to about 4% at $`\varepsilon=0.1`$ and 7% at $`0.2`$ and then underestimates: for large $`\varepsilon`$ the approximation $`\varphi\approx\omega_0t`$ fails (the factor $`\cos\varphi`$ contains $`\varepsilon\sin\omega_0t`$) and the higher terms $`n\le-3`$ also matter. Keeping the true $`\varphi`$ but only the $`n=-2`$ term already gives $`0.1951`$ against the measured $`0.1996`$ at $`\varepsilon=0.8`$, so the leading discrepancy comes from the approximation $`\varphi\approx\omega_0t`$, not from the neglected terms $`n\le-3`$.

### Exercise 4

Interpretation: change $`m`$ in B1 (and the literal $`0.5`$ in B5, which is a separate constant in the script). B2, B3 and B4 do not use $`m`$.

* **Unchanged:** the B1 error for $`W\le20`$ Hz (round-off, below $`5\times10^{-13}`$), the location of the transition (between $`W=20`$ and $`W=21`$), and all of B2, B3 and B4.
* **Changed:** the B1 error above the transition equals $`m`$, so it becomes $`0.900`$ at $`W=21`$ and $`25`$ and $`0.898`$ at $`W=28`$ instead of $`0.500`$ and $`0.499`$; the "predicted" row becomes $`0.9`$; the sideband heights in the spectra figure grow from $`0.25`$ to $`0.45`$.
* **B5:** the negative-frequency energy fraction is $`\dfrac{(m/2)^2}{1+2(m/2)^2}=\dfrac{m^2/4}{1+m^2/2}`$, i.e. $`5.6\%`$ for $`m=0.5`$ and $`14.4\%`$ for $`m=0.9`$ whenever $`W>f_0`$ (measured: $`0.0556`$ and $`0.1441`$ at $`W=21,\,25`$); for $`W\le f_0`$ it stays at round-off ($`1.4\times10^{-27}`$ at $`W=20`$ vs $`1.1\times10^{-27}`$).

The mechanism is the boxed formula: the error is $`-2\,\mathrm{Im}\,u_-`$ with $`u_-=\tfrac m2e^{i(\omega_0-\omega_W)t}`$, so its size is proportional to $`m`$ and its onset to the sideband crossing zero, which does not depend on $`m`$.

### Exercise 5

$`\omega_0s=1`$ means $`s=1/\omega_0=T_0/2\pi`$ with $`T_0`$ the carrier period, so one standard deviation spans only $`1/(2\pi)\approx0.16`$ carrier cycles (the full width at half maximum, $`2.355\,s`$, is about $`0.37`$ cycle). The envelope changes substantially within a single carrier cycle, i.e. it is not slowly varying at all.

Measured at $`\omega_0s=1`$ (5 Hz carrier, $`f_s=200`$ Hz, $`T=40`$ s): $`\max|\mathcal H\{x\}-a\sin\omega_0t|=0.177`$ and $`\max\bigl||z|-a\bigr|=0.175`$, against the bound $`\mathrm{erfc}(1/\sqrt2)=0.317`$. A 17.5% amplitude error is far from 1%: **not acceptable**.

For a 1% target, the measured error first drops below $`0.01`$ at $`\omega_0s\approx2.35`$ (amplitude error $`0.0098`$); the guaranteed bound reaches $`1\%`$ at $`\omega_0s=\sqrt2\,\mathrm{erfc}^{-1}(0.01)=2.576`$. In carrier cycles that is $`s\approx0.37`$ to $`0.41`$ cycle, about 2.4 to 2.6 times the $`\omega_0s=1`$ width.

```python
import math
from hht import analytic_signal, hilbert
fs, f0 = 200.0, 5.0
t = np.arange(-20, 20, 1 / fs); w0 = 2*np.pi*f0
for k in (1.0, 2.0, 2.5):
    a = np.exp(-t**2 / (2 * (k / w0)**2)); x = a * np.cos(w0 * t)
    print(k, np.max(np.abs(hilbert(x) - a*np.sin(w0*t))),
          np.max(np.abs(np.abs(analytic_signal(x)) - a)), math.erfc(k/math.sqrt(2)))
```

prints $`0.177,\ 0.175,\ 0.317`$ for $`k=1`$; $`0.0242,\ 0.0241,\ 0.0455`$ for $`k=2`$; $`0.00652,\ 0.00651,\ 0.0124`$ for $`k=2.5`$.

---

## 8. References

* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308 (an earlier RAND memorandum RM-3439, 1962, covers the same result)
* Y. Xu, D. Yan, "The Bedrosian identity for the Hilbert transform of product functions," *Proc. Am. Math. Soc.* **134**(9) (2006).
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376.
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096
