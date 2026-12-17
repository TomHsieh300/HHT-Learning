# Bedrosian's Theorem: When Is the Hilbert Transform of an Amplitude-Modulated Wave Exact?

*Companion to [hilbert_transform.md](hilbert_transform.md),
[instantaneous_frequency.md](instantaneous_frequency.md) and [imf.md](imf.md).
中文版：[bedrosian.zh-TW.md](bedrosian.zh-TW.md).
All numbers below are printed by [`demo_bedrosian.py`](demo_bedrosian.py).*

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
  if** $`\mathrm{Im}\,u_-\equiv0`$, i.e. $`u=a\,e^{i\varphi}`$ has **no negative-frequency
  content** (it is itself an analytic signal);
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

Let $`x=(1+m\cos Wt)\cos\omega_0t`$ with $`m=0.5`$, carrier $`f_0=20`$ Hz
and envelope frequency $`W`$ (in Hz). Expand into three lines:

```math
x=\cos\omega_0t+\tfrac m2\cos(\omega_0+\omega_W)t+\tfrac m2\cos(\omega_0-\omega_W)t .
```

* **If $`W<f_0`$:** all three frequencies are positive, $`\mathcal H`$ turns each cosine into the
  matching sine, and the result is $`(1+m\cos Wt)\sin\omega_0t`$. Exact.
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

The two views are the same statement. For $`u=(1+0.5\cos Wt)\,e^{i2\pi\,20t}`$ the fraction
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
   using the product-to-sum identity, and find the first $`\omega_W`$ where it fails.
2. Let $`m=1.5`$ so the envelope $`1+m\cos Wt`$ changes sign. Is the identity still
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

## 7. References

* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308 (an earlier RAND memorandum RM-3439, 1962, covers the same result)
* Y. Xu, D. Yan, "The Bedrosian identity for the Hilbert transform of product functions," *Proc. Am. Math. Soc.* **134**(9) (2006). (volume and issue from the AMS listing; page range not checked)
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376.
* N. E. Huang, Z. Wu, S. R. Long, K. C. Arnold, X. Chen, K. Blank, "On instantaneous frequency," *Adv. Adapt. Data Anal.* **1**(2), 177–229 (2009). doi:10.1142/S1793536909000096

*Reference details were checked against publisher/index records. The error
formula $`-2\,\mathrm{Im}\,u_-`$ and the erfc bound in this tutorial are derived here
and verified numerically; they are not quoted from the references.*
