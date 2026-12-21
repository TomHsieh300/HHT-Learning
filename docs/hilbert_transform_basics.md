# The Hilbert Transform: Definition, Properties and Examples

*Companion to [hilbert_transform.md](hilbert_transform.md) (the discrete, practical side),
[analytic_signal.md](analytic_signal.md) and [bedrosian.md](bedrosian.md).
中文版：[hilbert_transform_basics.zh-TW.md](hilbert_transform_basics.zh-TW.md).
All numbers below are printed by [`demo_hilbert_theory.py`](demo_hilbert_theory.py).*

---

## 1. Why a "90-degree phase shifter" matters

The Hilbert transform $`\mathcal H`$ takes a real signal and returns another real signal in which
**every positive-frequency component has been delayed by a quarter of a cycle and no amplitude has
changed**. Cosine becomes sine, sine becomes minus cosine:

```math
\mathcal H\{\cos\omega_0 t\}=\sin\omega_0 t,\qquad
\mathcal H\{\sin\omega_0 t\}=-\cos\omega_0 t\qquad(\omega_0>0).
```

Three places where this operation is the whole point:

* **Single-sideband (SSB) modulation.** If $`m(t)`$ is a message and $`\omega_c`$ the carrier, then
  $`m\cos\omega_ct-\mathcal H\{m\}\sin\omega_ct=\mathrm{Re}\bigl[(m+i\mathcal H\{m\})e^{i\omega_ct}\bigr]`$
  has only the upper sideband: the quadrature term cancels the lower one.
* **Envelope and phase of a narrow-band signal.** Pairing $`x`$ with $`\mathcal H\{x\}`$ gives the
  analytic signal $`z=x+i\mathcal H\{x\}`$, whose modulus is the envelope and whose phase derivative
  is the instantaneous frequency. This is the step at the centre of Hilbert–Huang analysis; it is
  developed in [analytic_signal.md](analytic_signal.md).
* **Kramers–Kronig relations.** The real and imaginary parts of the frequency response of a causal
  system with a square-integrable impulse response are a Hilbert pair (Section 5): absorption
  determines dispersion and vice versa. Causality alone is not enough: an ideal integrator is
  causal, but its impulse response (a unit step) is not square-integrable and its frequency
  response is singular at $`\omega=0`$, so the theorem as stated does not cover it.

This tutorial treats $`\mathcal H`$ **alone**, from first principles: definition, why it needs a
principal value, its Fourier multiplier, each algebraic property with a proof, closed-form pairs,
and the connection between the integral definition and the FFT code in `hht.hilbert`. The
implementation details of the discrete transform (DFT recipe, end effect, FIR approximations) are in
[hilbert_transform.md](hilbert_transform.md) and are not repeated here.

**Conventions.** The Fourier transform is $`\hat x(\omega)=\int x(t)e^{-i\omega t}\,dt`$ with inverse
$`x(t)=\frac1{2\pi}\int\hat x(\omega)e^{i\omega t}\,d\omega`$, and $`\mathrm{sgn}(0)=0`$.

---

## 2. Definition

### 2.1 The integral

```math
\mathcal H\{x\}(t)=\frac1\pi\,\mathrm{PV}\!\!\int_{-\infty}^{\infty}\frac{x(\tau)}{t-\tau}\,d\tau
=\Bigl(x*h\Bigr)(t),\qquad h(t)=\frac1{\pi t},
```

where $`\mathrm{PV}`$ is the Cauchy principal value,

```math
\mathrm{PV}\!\!\int_{-\infty}^{\infty}\frac{x(\tau)}{t-\tau}\,d\tau
=\lim_{\varepsilon\to0^+}\int_{|t-\tau|>\varepsilon}\frac{x(\tau)}{t-\tau}\,d\tau .
```

### 2.2 Why the principal value is needed

The kernel $`1/(t-\tau)`$ is not integrable at $`\tau=t`$: $`\int_0^{1}ds/s`$ diverges
logarithmically, so $`\int x(\tau)/(t-\tau)\,d\tau`$ does not exist as an ordinary (Lebesgue)
integral even for a smooth $`x`$ with $`x(t)\neq0`$. What saves the integral is
cancellation: the singularity is odd, so the contributions from $`\tau<t`$ and $`\tau>t`$ have opposite
sign. Putting $`\tau=t\mp s`$ and pairing them,

```math
\mathcal H\{x\}(t)=\frac1\pi\int_0^\infty\frac{x(t-s)-x(t+s)}{s}\,ds ,
```

and now the integrand is bounded near $`s=0`$ whenever $`x`$ is differentiable at $`t`$
($`x(t-s)-x(t+s)\approx-2sx'(t)`$). The principal value is exactly this symmetric removal of the
singularity. If you cut out an *asymmetric* neighbourhood $`(t-\varepsilon_1,t+\varepsilon_2)`$ the
result changes by $`\frac1\pi x(t)\ln(\varepsilon_2/\varepsilon_1)`$, which is why the symmetric
choice has to be part of the definition.

### 2.3 The Fourier multiplier $`-i\,\mathrm{sgn}(\omega)`$

**Claim.** $`\widehat{\mathcal H\{x\}}(\omega)=-i\,\mathrm{sgn}(\omega)\,\hat x(\omega)`$.

Because $`\mathcal H\{x\}=x*h`$, convolution becomes multiplication and we need $`\hat h`$. The
function $`1/(\pi t)`$ is not integrable at infinity either, so we compute the transform by a limit.
Start in the frequency domain with a regularised multiplier
$`m_\varepsilon(\omega)=-i\,\mathrm{sgn}(\omega)e^{-\varepsilon|\omega|}`$, which does decay, and find its
inverse transform:

```math
\begin{aligned}
h_\varepsilon(t)&=\frac1{2\pi}\int_{-\infty}^{\infty}(-i)\,\mathrm{sgn}(\omega)\,e^{-\varepsilon|\omega|}e^{i\omega t}\,d\omega\\
&=\frac{-i}{2\pi}\Bigl[\int_0^\infty e^{-(\varepsilon-it)\omega}d\omega-\int_0^\infty e^{-(\varepsilon+it)\omega}d\omega\Bigr]\\
&=\frac{-i}{2\pi}\Bigl[\frac1{\varepsilon-it}-\frac1{\varepsilon+it}\Bigr]
=\frac{-i}{2\pi}\cdot\frac{2it}{\varepsilon^2+t^2}
=\frac1\pi\,\frac{t}{t^2+\varepsilon^2}.
\end{aligned}
```

Now let $`\varepsilon\to0^+`$. For a test function $`\varphi`$ (smooth, decaying),

```math
\int\frac{t}{t^2+\varepsilon^2}\,\varphi(t)\,dt=\int_0^\infty\frac{t^2}{t^2+\varepsilon^2}\,\frac{\varphi(t)-\varphi(-t)}{t}\,dt
\;\longrightarrow\;\int_0^\infty\frac{\varphi(t)-\varphi(-t)}{t}\,dt=\mathrm{PV}\!\!\int\frac{\varphi(t)}{t}\,dt ,
```

by dominated convergence (the factor $`t^2/(t^2+\varepsilon^2)\le1`$ tends to 1 and
$`(\varphi(t)-\varphi(-t))/t`$ is bounded near 0). So $`h_\varepsilon\to\mathrm{PV}\,1/(\pi t)`$ and,
taking transforms, $`\hat h(\omega)=\lim m_\varepsilon(\omega)=-i\,\mathrm{sgn}(\omega)`$. $`\blacksquare`$

Two immediate readings of the multiplier. First,

```math
-i\,\mathrm{sgn}(\omega)=e^{-i\frac\pi2\mathrm{sgn}(\omega)} ,
```

so a positive frequency is multiplied by $`e^{-i\pi/2}`$ (a quarter-cycle delay) and a negative
frequency by $`e^{+i\pi/2}`$; the modulus is 1 everywhere except $`\omega=0`$. Second, applying it to
$`\cos\omega_0t=\tfrac12(e^{i\omega_0t}+e^{-i\omega_0t})`$ with $`\omega_0>0`$:

```math
\mathcal H\{\cos\omega_0t\}=\tfrac12\bigl(-i\,e^{i\omega_0t}+i\,e^{-i\omega_0t}\bigr)=\sin\omega_0t ,
```

which is the convention used throughout this package. This multiplier is exactly what `hht.hilbert`
applies to the DFT of the samples (with the DC and Nyquist bins set to zero).

---

## 3. Properties, each with a proof

All proofs use the multiplier $`m(\omega)=-i\,\mathrm{sgn}(\omega)`$ and the facts $`|m|=1`$ for
$`\omega\ne0`$, $`m(-\omega)=-m(\omega)`$, $`m(\omega)^2=-1`$ for $`\omega\ne0`$.

**P1. Linearity.** $`\mathcal H\{\alpha x+\beta y\}=\alpha\mathcal H\{x\}+\beta\mathcal H\{y\}`$.
*Proof:* the integral (or the multiplier) is linear in $`x`$.

**P2. Time shift.** $`\mathcal H\{x(\cdot-t_0)\}(t)=\mathcal H\{x\}(t-t_0)`$.
*Proof:* the shifted signal has transform $`e^{-i\omega t_0}\hat x(\omega)`$; the multiplier
commutes with this scalar, so the output has transform $`e^{-i\omega t_0}m(\omega)\hat x(\omega)`$,
the transform of $`\mathcal H\{x\}(t-t_0)`$. ($`\mathcal H`$ is a convolution, so it commutes with
every shift.)

**P3. Dilation.** For real $`a\ne0`$, with $`x_a(t)=x(at)`$,

```math
\mathcal H\{x_a\}(t)=\mathrm{sgn}(a)\,\mathcal H\{x\}(at).
```

*Proof:* $`\hat x_a(\omega)=\frac1{|a|}\hat x(\omega/a)`$. Since
$`\mathrm{sgn}(\omega)=\mathrm{sgn}(a)\,\mathrm{sgn}(\omega/a)`$,

```math
m(\omega)\hat x_a(\omega)=\mathrm{sgn}(a)\cdot\frac1{|a|}\,m(\omega/a)\,\hat x(\omega/a)
=\mathrm{sgn}(a)\cdot\widehat{\bigl(\mathcal H\{x\}\bigr)_a}(\omega),
```

which is the claim. $`\blacksquare`$ The sign is the point: a negative $`a`$ reverses time and so swaps
positive and negative frequencies, which flips the sign of the quarter-cycle shift.

**P4. Time reversal.** Taking $`a=-1`$ in P3: $`\mathcal H\{x(-t)\}=-\mathcal H\{x\}(-t)`$.

**P5. $`\mathcal H^2=-\mathcal I`$, apart from DC.** The multiplier of $`\mathcal H\mathcal H`$ is
$`m^2=-\mathrm{sgn}^2(\omega)`$, which equals $`-1`$ for $`\omega\ne0`$ and $`0`$ at $`\omega=0`$.
On $`L^2(\mathbb R)`$ a single frequency has measure zero, so $`\mathcal H\{\mathcal H\{x\}\}=-x`$.
For a signal that *does* have a DC component (a periodic signal, or any finite DFT record), the DC
bin survives with the multiplier $`0`$:

```math
\mathcal H\{\mathcal H\{x\}\}=-(x-\bar x),\qquad \bar x=\text{mean of }x .
```

With the DFT of an even-length record the Nyquist bin is also zeroed, so $`\mathcal H^2x=-(x-\bar x-x_{\mathrm{Nyq}})`$ where $`x_{\mathrm{Nyq}}`$ is the
$`(-1)^n`$ component.

**P6. Energy preservation.** $`\|\mathcal H\{x\}\|_2=\|x\|_2`$ whenever $`\hat x(0)=0`$.
*Proof:* Plancherel gives $`\|\mathcal H x\|^2=\frac1{2\pi}\int|m|^2|\hat x|^2\,d\omega`$ and $`|m|=1`$ for
$`\omega\neq0`$. For a signal with DC the DC energy is removed: $`\|\mathcal Hx\|^2=\|x\|^2-N\bar x^2`$ for a
DFT record of $`N`$ samples with no Nyquist content.

**P7. Orthogonality of $`x`$ and $`\mathcal H\{x\}`$.** For real $`x`$, $`\langle x,\mathcal H\{x\}\rangle=0`$.
*Proof:*

```math
\langle x,\mathcal Hx\rangle=\frac1{2\pi}\int\overline{\hat x(\omega)}\,(-i\,\mathrm{sgn}\,\omega)\,\hat x(\omega)\,d\omega
=\frac{-i}{2\pi}\int\mathrm{sgn}(\omega)\,|\hat x(\omega)|^2\,d\omega=0 ,
```

because $`|\hat x|^2`$ is even for real $`x`$ while $`\mathrm{sgn}`$ is odd. $`\blacksquare`$ Consequently
$`x`$ and $`\mathcal H\{x\}`$ are, in the Hilbert-space sense, perpendicular and equally long: they are the real and imaginary
parts of a vector of the analytic signal.

**P8. Anti-self-adjointness.** $`\langle\mathcal H\{x\},y\rangle=-\langle x,\mathcal H\{y\}\rangle`$ for real $`x,y`$.
*Proof:* $`\langle\mathcal Hx,y\rangle=\frac1{2\pi}\int\overline{m\hat x}\,\hat y=\frac1{2\pi}\int\bar m\,\overline{\hat x}\,\hat y`$
and $`\bar m=-m`$ since $`m`$ is purely imaginary; the right-hand side is
$`-\frac1{2\pi}\int m\,\overline{\hat x}\,\hat y=-\langle x,\mathcal Hy\rangle`$. $`\blacksquare`$ Together with P5,
$`\mathcal H^{\mathsf T}\mathcal H=-\mathcal H^2=\mathcal I`$ (on zero-mean signals), so $`\mathcal H`$ is an orthogonal map; P7 is the special case $`y=x`$.

**P9. Commutes with differentiation.** $`\mathcal H\{x'\}=\bigl(\mathcal H\{x\}\bigr)'`$.
*Proof:* the multipliers $`i\omega`$ and $`m(\omega)`$ are scalars, so $`i\omega\,m\,\hat x=m\,(i\omega\hat x)`$.
(More generally $`\mathcal H`$ commutes with every operator that is a convolution.)

**P10. Even and odd signals.** $`\mathcal H`$ maps even functions to odd and odd to even.
*Proof:* if $`x`$ is even, $`x(-t)=x(t)`$ and P4 gives $`\mathcal Hx(t)=-\mathcal Hx(-t)`$, i.e. odd; if $`x`$
is odd, $`x(-t)=-x(t)`$ and P4 with linearity gives $`\mathcal Hx(t)=\mathcal Hx(-t)`$, i.e. even.

**Measurements** (`hht.hilbert`, random sequences of $`N=4096`$ samples; for the algebraic identities the
DC and Nyquist bins were removed first, otherwise P5 and P6 fail by exactly the removed components, see
Section 7):

| property | quantity | measured |
|---|---|---|
| P1 | $`\max\lvert\mathcal H(2x+3y)-2\mathcal Hx-3\mathcal Hy\rvert`$ | $`6.2\times10^{-15}`$ |
| P2 | $`\max\lvert\mathcal H(x\text{ shifted by }37)-(\mathcal Hx)\text{ shifted}\rvert`$ | $`2.0\times10^{-15}`$ |
| P4 | $`\max\lvert\mathcal H(x(-t))+(\mathcal Hx)(-t)\rvert`$ | $`1.8\times10^{-15}`$ |
| P5 | $`\max\lvert\mathcal H(\mathcal Hx)+x\rvert`$ | $`2.7\times10^{-15}`$ |
| P6 | $`\lvert\sum(\mathcal Hx)^2/\sum x^2-1\rvert`$ | $`4.4\times10^{-16}`$ |
| P7 | $`\sum x\,\mathcal Hx/\sum x^2`$ | $`2.7\times10^{-19}`$ |
| P8 | $`\sum x\,\mathcal Hy+\sum\mathcal Hx\,y`$ (generic inputs) | $`-7.1\times10^{-14}`$ |
| P9 | $`\max\lvert\mathcal H(x')-(\mathcal Hx)'\rvert`$ (spectral derivative) | $`3.3\times10^{-15}`$ |
| P10 | even $`\to`$ odd, odd $`\to`$ even | $`1.1\times10^{-15}`$, $`1.0\times10^{-15}`$ |

and for P3 with $`x=1/(1+t^2)`$ (so $`\mathcal H\{x\}(s)=s/(1+s^2)`$, Section 4.2), window $`L=400`$:
the maximum error over $`|t|\le5`$ is $`1.28\times10^{-5}`$ for $`a=2`$ and for $`a=-2`$, and
$`5.13\times10^{-5}`$ for $`a=0.5`$ and $`a=-0.5`$. The errors for $`a`$ and $`-a`$ coincide because $`x`$ is even, so $`x(at)=x(-at)`$; the closed form with the factor
$`\mathrm{sgn}(a)`$ matches in both cases.

---

## 4. Closed-form pairs

### 4.1 Sine and cosine

Already derived in Section 2.3. Measured $`\max\lvert\mathcal H[\cos]-\sin\rvert=6.9\times10^{-14}`$ and
$`\max\lvert\mathcal H[\sin]+\cos\rvert=6.9\times10^{-14}`$ for a tone with an integer number of cycles
in the record.

### 4.2 The Lorentzian: $`\dfrac1{1+t^2}\to\dfrac{t}{1+t^2}`$

The transform of $`x=1/(1+t^2)`$ is $`\hat x(\omega)=\pi e^{-|\omega|}`$. Applying the multiplier and inverting,

```math
\frac1{2\pi}\int(-i\pi)\,\mathrm{sgn}(\omega)\,e^{-|\omega|}e^{i\omega t}\,d\omega
=\frac{-i}{2}\Bigl[\frac1{1-it}-\frac1{1+it}\Bigr]=\frac{-i}{2}\cdot\frac{2it}{1+t^2}=\frac{t}{1+t^2}.
```

(The computation is the same as in Section 2.3 with $`\varepsilon=1`$: the Lorentzian is precisely the
regularised kernel, and $`t/(1+t^2)`$ is its conjugate.) Check: the pair is even $`\to`$ odd (P10), and
$`\mathcal H\mathcal H=-\mathcal I`$ gives $`\mathcal H\{t/(1+t^2)\}=-1/(1+t^2)`$.

### 4.3 The sinc: $`\dfrac{\sin t}{t}\to\dfrac{1-\cos t}{t}`$

$`\hat x(\omega)=\pi\,\mathbf 1_{|\omega|<1}`$. Then, with $`\int_{-1}^{1}\mathrm{sgn}(\omega)e^{i\omega t}d\omega=2i\int_0^1\sin\omega t\,d\omega=2i(1-\cos t)/t`$,

```math
\mathcal H\{x\}(t)=\frac1{2\pi}(-i\pi)\cdot2i\,\frac{1-\cos t}{t}=\frac{1-\cos t}{t}.
```

### 4.4 The rectangular pulse and the logarithmic kernel

Let $`x=\mathbf 1_{(-1,1)}`$. Directly from the definition (the singularity is only reached for
$`|t|<1`$, where the principal value is genuinely needed):

```math
\mathcal H\{x\}(t)=\frac1\pi\,\mathrm{PV}\!\!\int_{-1}^{1}\frac{d\tau}{t-\tau}
=\frac1\pi\Bigl[-\ln|t-\tau|\Bigr]_{\tau=-1}^{\tau=1}
=\frac1\pi\ln\left|\frac{t+1}{t-1}\right| .
```

This is unbounded at the two edges $`t=\pm1`$ (logarithmically): the Hilbert transform does not map bounded
functions to bounded functions, and a jump in $`x`$ becomes a log-spike in $`\mathcal Hx`$. Far away,
$`\ln|(t+1)/(t-1)|\approx2/t`$, i.e. $`\mathcal Hx\approx\frac{\int x}{\pi t}`$: the pulse looks like a point
source of strength $`\int x=2`$ seen through the kernel $`1/(\pi t)`$.

### 4.5 Numerical comparison against the closed forms, and the effect of the window

`hht.hilbert` works on a finite record with the FFT, so the record is implicitly **periodic**: the tails
of $`x`$ beyond the window are replaced by wrapped copies of the record. Take $`f_s=20`$, window $`[-L,L)`$
and measure the maximum error on $`|t|\le5`$ (the pulse, whose closed form is singular at $`\pm1`$, is
measured on $`|t|\le5`$ away from the edges, $`\lvert\,\lvert t\rvert-1\rvert\ge0.5`$):

| $`L`$ | $`1/(1+t^2)`$ | $`\sin t/t`$ | rect | $`\cos3t`$ | cosine with an integer number of cycles |
|---|---|---|---|---|---|
| 25 | $`6.5\times10^{-3}`$ | $`6.1\times10^{-3}`$ | $`4.2\times10^{-3}`$ | $`1.7\times10^{-3}`$ | $`2.6\times10^{-15}`$ |
| 100 | $`4.1\times10^{-4}`$ | $`4.1\times10^{-4}`$ | $`7.5\times10^{-4}`$ | $`2.6\times10^{-4}`$ | $`1.9\times10^{-15}`$ |
| 400 | $`2.6\times10^{-5}`$ | $`2.6\times10^{-5}`$ | $`8.3\times10^{-4}`$ | $`1.5\times10^{-6}`$ | $`2.2\times10^{-15}`$ |
| 1600 | $`1.6\times10^{-6}`$ | $`1.6\times10^{-6}`$ | $`8.3\times10^{-4}`$ | $`3.6\times10^{-7}`$ | $`2.4\times10^{-15}`$ |

What the table says:

* **Lorentzian and sinc.** The error drops by a factor of 16 each time $`L`$ grows by 4, so it
  scales like $`L^{-2}`$ (the left panel of the second figure). Both signals decay like $`1/t^2`$ or faster in the envelope; a plausible reading is that the wrapped copies of the
  tail contribute nearly cancelling $`1/(\pi t)`$ terms, leaving an $`L^{-2}`$ remainder. The pair $`\sin t/t`$ is band-limited ($`|\omega|<1`$, far below the Nyquist
  $`\omega=\pi f_s=62.8`$), so no other error source exists; $`1/(1+t^2)`$ has a spectrum
  $`\pi e^{-|\omega|}`$, about $`10^{-27}`$ at Nyquist.
* **Cosine.** The behaviour depends on whether the record contains an integer number of cycles. With the
  frequency chosen so that the window holds a whole number of cycles the error is round-off
  ($`\sim2\times10^{-15}`$). For $`\cos3t`$, which does not fit, the error comes from the periodic
  extension having a jump, and it decreases irregularly with $`L`$ (not monotonically in an exact
  sense: it depends on the phase mismatch at the wrap point).
* **Rectangular pulse.** The error stops improving at $`8.3\times10^{-4}`$ for $`L\ge400`$ at
  $`f_s=20`$, because it is limited by how the sampled edges (a discontinuity) are represented, not by
  the window. Repeating with $`L=100`$ and $`f_s=10,20,40,80,160`$ gives
  $`3.9\times10^{-3},\ 7.5\times10^{-4},\ 2.6\times10^{-4},\ 2.6\times10^{-4},\ 2.6\times10^{-4}`$,
  so beyond $`f_s=40`$ only the window ($`L=100`$) remains. Close to the edge the log singularity is
  hard to reproduce: at $`d=0.05`$ from $`t=1`$ the closed form is $`1.1821`$ and the numerical value
  $`1.2680`$ (error $`8.6\times10^{-2}`$), at $`d=0.25`$ the error is $`4.1\times10^{-3}`$, at $`d=0.5`$ it is
  $`5.8\times10^{-4}`$, at $`d=1`$ it is $`2.2\times10^{-4}`$.

![closed-form pairs](figures/hilbert_basics_pairs.png)

![errors against window length, Kramers-Kronig, truncated kernel](figures/hilbert_basics_convergence.png)

---

## 5. Kramers–Kronig relations

**Statement.** Let $`x(t)`$ be real and **causal**, $`x(t)=0`$ for $`t<0`$, with transform
$`X(\omega)=R(\omega)+iI(\omega)`$ ($`R=\mathrm{Re}\,X`$, $`I=\mathrm{Im}\,X`$). Then, with
$`\mathcal H`$ now acting on functions of $`\omega`$,

```math
I=-\mathcal H\{R\},\qquad R=\mathcal H\{I\}.
```

**Proof.** Causality means $`x(t)=\mathrm{sgn}(t)\,x(t)`$ (for $`t>0`$ both sides are $`x(t)`$, for
$`t<0`$ both are $`0`$). Take transforms. The product becomes a convolution divided by $`2\pi`$, and
$`\widehat{\mathrm{sgn}}(\omega)=-2i\,\mathrm{PV}\frac1\omega`$ (Section 2.3 run backwards: transforming $`h`$ gives
$`-i\,\mathrm{sgn}`$, so by duality $`\mathrm{sgn}`$ has transform $`-2i\,\mathrm{PV}(1/\omega)`$). Thus

```math
X(\omega)=\frac1{2\pi}\Bigl(-2i\,\mathrm{PV}\frac1\omega\Bigr)*X
=-\frac{i}{\pi}\,\mathrm{PV}\!\!\int\frac{X(\nu)}{\omega-\nu}\,d\nu=-i\,\mathcal H\{X\}(\omega).
```

Write $`X=R+iI`$ and use that $`\mathcal H`$ is real-linear:
$`R+iI=-i(\mathcal HR+i\,\mathcal HI)=\mathcal HI-i\,\mathcal HR`$. Equate real and imaginary parts:
$`R=\mathcal H\{I\}`$ and $`I=-\mathcal H\{R\}`$. $`\blacksquare`$

In physics $`R`$ is related to the dispersive part and $`I`$ to the absorptive part of a response function:
a causal medium cannot choose them independently. In signal processing it is the frequency-domain twin of
the time-domain statement of Section 1: a function whose spectrum has support only on $`\omega>0`$ has
real and imaginary parts that form a Hilbert pair (the analytic signal), and a function with support
only on $`t>0`$ has a spectrum whose real and imaginary parts do.

**Example.** $`x(t)=e^{-t}u(t)`$ has $`X(\omega)=1/(1+i\omega)=(1-i\omega)/(1+\omega^2)`$, so
$`R=1/(1+\omega^2)`$, $`I=-\omega/(1+\omega^2)`$. By Section 4.2, $`\mathcal H\{R\}=\omega/(1+\omega^2)=-I`$, which is the first relation, and then
$`\mathcal H\{I\}=-\mathcal H\{\mathcal H\{R\}\}=R`$ by P5, which is the second. Numerically
(`hht.hilbert` applied along the $`\omega`$ axis, $`\omega\in(-W,W)`$ sampled at 40 points per unit,
error measured for $`|\omega|\le20`$):

| $`W`$ | $`\max\lvert I+\mathcal H\{R\}\rvert`$ | $`\max\lvert R-\mathcal H\{I\}\rvert`$ |
|---|---|---|
| 50 | $`6.7\times10^{-3}`$ | $`2.6\times10^{-2}`$ |
| 200 | $`4.1\times10^{-4}`$ | $`6.0\times10^{-3}`$ |
| 800 | $`2.6\times10^{-5}`$ | $`1.5\times10^{-3}`$ |
| 3200 | $`1.6\times10^{-6}`$ | $`3.7\times10^{-4}`$ |

The first column falls as $`W^{-2}`$ (as for the Lorentzian in Section 4.5: $`R`$ decays as $`1/\omega^2`$)
and the second as $`W^{-1}`$: $`I=-\omega/(1+\omega^2)`$ decays only as $`1/\omega`$, which is not
integrable, so truncating $`I`$ to the window costs much more. Quadrature confirms the transform itself:
$`X(2)=0.20005-0.39990i`$ against $`1/(1+2i)=0.20000-0.40000i`$ (trapezoid rule on $`[0,60]`$).

**Causality is essential.** For the non-causal $`x=e^{-|t|}`$, $`X=2/(1+\omega^2)`$ is real, $`I=0`$, but
$`\max\lvert\mathcal H\{R\}\rvert=1.000`$ on $`|\omega|\le20`$ (not $`0`$): the relation fails.

---

## 6. The Hilbert transform as a convolution: truncating the kernel

The definition $`\mathcal H\{x\}=x*h`$ with $`h(t)=1/(\pi t)`$ suggests a finite-impulse-response (FIR)
implementation: sample $`h`$, keep $`|k|\le K`$ taps, convolve. Two things must be decided: the discrete
kernel, and what truncating it costs.

**Discretisation.** With sampling step $`\Delta t`$, $`\mathcal H\{x\}(n\Delta t)\approx\sum_mx[m]\,h[n-m]`$,
where for the continuous kernel the weights $`\Delta t\cdot\frac1{\pi k\Delta t}=\frac1{\pi k}`$ for
$`k\ne0`$ and $`h[0]=0`$ (the principal value). The frequency response of this kernel is

```math
-2i\sum_{k\ge1}\frac{\sin k\omega}{\pi k}=-i\,\frac{\pi-\omega}{\pi}=-i\Bigl(1-\frac{\omega}{\pi}\Bigr),\qquad0<\omega<\pi,
```

using $`\sum_{k\ge1}\sin(k\omega)/k=(\pi-\omega)/2`$. It is correct only as $`\omega\to0`$ (heavily
oversampled signals): the gain is $`1-\omega/\pi`$ instead of $`1`$, an error that **does not shrink with more taps**.
Keeping only odd $`k`$ with weight $`2/(\pi k)`$ cancels it: $`-2i\sum_{k\ \mathrm{odd}}\frac{2\sin k\omega}{\pi k}=-i\frac4\pi\cdot\frac\pi4=-i`$ on
$`0<\omega<\pi`$ (square-wave series $`\sum_{k\,\mathrm{odd}}\sin(k\omega)/k=\pi/4`$). The odd-tap kernel is the correct
discrete Hilbert kernel; it is the one used by FIR designs (see
[hilbert_transform.md](hilbert_transform.md)).

**Experiment.** $`x=g(t)\cos2\pi t`$, $`g`$ a Gaussian of standard deviation $`8`$ s centred at $`t=100`$ s,
$`f_s=20`$, 4096 samples. By Bedrosian's theorem ([bedrosian.md](bedrosian.md); here $`\omega_0\sigma=50`$) the exact
result is $`g(t)\sin2\pi t`$; `hht.hilbert` reproduces it to $`1.2\times10^{-13}`$. The convolution is computed with
`np.convolve(x, kernel)[K:K+n]`, which returns the same length as $`x`$ and treats the outside of the record as zero:

| $`K`$ (samples each side) | naive $`1/(\pi k)`$ | odd $`2/(\pi k)`$ |
|---|---|---|
| 10 | $`7.7\times10^{-2}`$ | $`1.8\times10^{-1}`$ |
| 50 | $`6.2\times10^{-2}`$ | $`3.9\times10^{-2}`$ |
| 200 | $`1.0\times10^{-1}`$ | $`5.4\times10^{-3}`$ |
| 1000 | $`1.0\times10^{-1}`$ | $`1.0\times10^{-3}`$ |
| 4000 | $`1.0\times10^{-1}`$ | $`1.2\times10^{-13}`$ |

The naive kernel stalls at $`0.1`$: the carrier is at $`\omega=2\pi/20=0.314`$ rad/sample, and
$`1-\omega/\pi=0.9`$, a 10% amplitude error (Exercise 6 measures this for several frequencies). The odd kernel converges, and
at $`K=4000`$ (longer than the part of the record that carries the pulse) it is exact to round-off.
For a pure, non-localised cosine the odd kernel's truncation error over the middle half of the record is
$`4.1\times10^{-2},\ 1.0\times10^{-2},\ 2.1\times10^{-3}`$ at $`K=50,200,1000`$: it scales as $`1/K`$. This is the
practical meaning of the slow $`1/t`$ decay of the kernel: every sample of the output depends noticeably on
samples a long way off, and the error from cutting the kernel is only inversely proportional to the length
kept (third panel of the second figure).

---

## 7. Pitfalls

1. **Sign conventions differ between books.** Here $`\mathcal H`$ has kernel $`+1/(\pi t)`$, multiplier
   $`-i\,\mathrm{sgn}(\omega)`$ and $`\mathcal H\{\cos\}=\sin`$. Some texts, Bracewell's among them, use the opposite sign, so a formula
   quoted from such a text must be negated, and a different Fourier-transform sign convention
   ($`e^{+i\omega t}`$ in the forward transform) also flips the sign of the multiplier. Before comparing
   a closed form with code, test $`\cos\to\pm\sin`$.
2. **DC and Nyquist.** $`\mathrm{sgn}(0)=0`$, so $`\mathcal H`$ annihilates the mean, and the same holds for
   the Nyquist bin of an even-length DFT. Numbers for a random record with mean $`0.4839`$ and Nyquist
   component $`|X[N/2]|/N=0.0112`$ ($`N=4096`$): $`\max\lvert\mathcal H(\mathcal Hx)+x\rvert=0.495`$ and
   $`\sum(\mathcal Hx)^2/\sum x^2=0.8094`$ instead of $`0`$ and $`1`$, while
   $`\max\lvert\mathcal H(\mathcal Hx)+(x-\text{mean}-\text{Nyq})\rvert=2.2\times10^{-15}`$. A tone-plus-offset check:
   $`x=2+\cos+0.5\sin`$ gives $`\mathcal H(\mathcal Hx)+x=2.000000`$ at every sample, and $`\sum(\mathcal Hx)^2=10000`$ equals
   $`\sum(x-2)^2`$ not $`\sum x^2=74000`$. The orthogonality (P7) and anti-self-adjointness (P8) are
   unaffected by DC and Nyquist: measured $`-2.1\times10^{-18}`$ and $`-7.1\times10^{-14}`$ on the generic record.
   $`\mathcal H[3]=0`$ and $`\mathcal H[(-1)^n]=0`$ exactly.
3. **Slow $`1/t`$ decay means long windows.** An unbounded kernel and the periodic extension of the FFT make
   the error depend on the window length (Section 4.5: $`L^{-2}`$ for $`1/t^2`$-decaying signals, $`1/K`$ for a
   truncated kernel acting on a cosine).
4. **Non-integer number of cycles and discontinuities.** A record that does not hold a whole number of
   cycles wraps with a jump, and a genuine discontinuity makes the output log-singular at the edge (Section 4.4); expect
   Gibbs-like errors near both. The end effect of the transform is quantified in
   [hilbert_transform.md](hilbert_transform.md).
5. **$`\mathcal H`$ does not commute with multiplication by a slow factor in general.** That is exactly
   what Bedrosian's theorem repairs when the spectra do not overlap
   ([bedrosian.md](bedrosian.md)).

---

## 8. Exercises

1. Use P9 and Section 4.2 to find the Hilbert transform of $`-2t/(1+t^2)^2`$, and then $`\mathcal H`$ of
   $`(1-t^2)/(1+t^2)^2`$. Check numerically.
2. Prove $`\mathcal H\{\mathcal H\{x\}\}=-(x-\bar x)`$ for a periodic signal, and find
   $`\mathcal H(\mathcal Hx)+x`$ and the energy of $`\mathcal Hx`$ for $`x=2+\cos(2\pi\cdot120\,n/N)+0.5\sin(2\pi\cdot280\,n/N)`$, $`N=16000`$.
3. Use the dilation property to derive $`\mathcal H\{1/(a^2+t^2)\}=t/\bigl(a(a^2+t^2)\bigr)`$ for $`a>0`$ and check it for $`a=0.5,2,3`$.
4. The causal signal $`x(t)=t\,e^{-t}u(t)`$ has $`X(\omega)=1/(1+i\omega)^2`$. Verify the Kramers–Kronig relations
   for it, analytically (using Exercise 1) and numerically.
5. Show that $`\int(\sin t/t)^2dt=\int\bigl((1-\cos t)/t\bigr)^2dt=\pi`$ using P6, and measure both integrals as a function of the window.
6. Compute the frequency response of the kernel $`h[k]=1/(\pi k)`$ ($`k\ne0`$, $`h[0]=0`$) and predict the amplitude of the output for a cosine at $`\omega`$ rad/sample.
   Measure it for $`\omega\approx0.126,0.314,0.628,1.571`$ with $`K=4000`$ taps.

---

## 9. Solutions

### Exercise 1

Section 4.2 gives $`\mathcal H\{1/(1+t^2)\}=t/(1+t^2)`$. Differentiate both sides of $`\mathcal H\{x\}=\ldots`$ using P9 with $`x=1/(1+t^2)`$:

```math
x'=-\frac{2t}{(1+t^2)^2},\qquad\Bigl(\frac{t}{1+t^2}\Bigr)'=\frac{(1+t^2)-2t^2}{(1+t^2)^2}=\frac{1-t^2}{(1+t^2)^2}.
```

Hence $`\mathcal H\{-2t/(1+t^2)^2\}=(1-t^2)/(1+t^2)^2`$. Applying $`\mathcal H`$ again and using P5
(no DC here, since the functions are integrable), $`\mathcal H\{(1-t^2)/(1+t^2)^2\}=-\bigl(-2t/(1+t^2)^2\bigr)=2t/(1+t^2)^2`$.

Numerically ($`f_s=20`$, $`L=400`$, error on $`|t|\le5`$): $`5.1\times10^{-6}`$ for the first, $`3.4\times10^{-8}`$ for the second.

### Exercise 2

*Proof.* Write the periodic signal as a Fourier series $`x=\sum_kc_ke^{ik\omega_1t}`$. The multiplier of
$`\mathcal H`$ on the $`k`$th term is $`-i\,\mathrm{sgn}(k)`$, so $`\mathcal H^2`$ multiplies it by $`-\mathrm{sgn}^2(k)`$:
$`-1`$ for $`k\ne0`$ and $`0`$ for $`k=0`$. The only surviving term of $`x`$ with $`k=0`$ is $`c_0=\bar x`$, so $`\mathcal H^2x=-(x-\bar x)`$. $`\blacksquare`$

For the given $`x`$ the mean is $`2`$ and there is no Nyquist content, so $`\mathcal H(\mathcal Hx)+x=\bar x=2`$ at every sample. Measured:
minimum and maximum of $`\mathcal H(\mathcal Hx)+x`$ are both $`2.000000`$. Energy: $`\sum(\mathcal Hx)^2=10000.0`$,
$`\sum x^2=74000.0`$, $`\sum(x-2)^2=10000.0`$. By P6, $`\|\mathcal Hx\|^2=\|x-\bar x\|^2`$: with $`N=16000`$ the cosine
contributes $`N/2=8000`$ and the sine of amplitude $`0.5`$ contributes $`N/8=2000`$, total $`10000`$; the DC part adds $`4N=64000`$ to
$`\sum x^2`$, giving $`74000`$.

### Exercise 3

Let $`x(t)=1/(1+t^2)`$, so $`1/(a^2+t^2)=a^{-2}x(t/a)`$, i.e. $`x_{1/a}`$ in the notation of P3 with the factor $`a^{-2}`$.
By linearity and P3 with the dilation factor $`1/a>0`$ (so $`\mathrm{sgn}=+1`$),

```math
\mathcal H\Bigl\{\frac1{a^2+t^2}\Bigr\}=\frac1{a^2}\cdot\frac{t/a}{1+t^2/a^2}=\frac{t}{a\,(a^2+t^2)} .
```

Measured ($`L=400`$, $`|t|\le5`$): $`5.1\times10^{-5}`$ ($`a=0.5`$), $`1.3\times10^{-5}`$ ($`a=2`$), $`8.5\times10^{-6}`$ ($`a=3`$).

### Exercise 4

Analytically: $`X=(1-i\omega)^2/(1+\omega^2)^2=\bigl((1-\omega^2)-2i\omega\bigr)/(1+\omega^2)^2`$, so
$`R=(1-\omega^2)/(1+\omega^2)^2`$ and $`I=-2\omega/(1+\omega^2)^2`$. From Exercise 1 (the variable renamed $`\omega`$),
$`\mathcal H\{R\}=2\omega/(1+\omega^2)^2=-I`$, the first relation. Applying $`\mathcal H`$ to $`I=-\mathcal H\{R\}`$ and using P5
gives $`\mathcal H\{I\}=-\mathcal H\mathcal H\{R\}=R`$, the second.

Numerically ($`\omega\in(-400,400)`$, 40 points per unit, $`|\omega|\le20`$): $`\max\lvert I+\mathcal H\{R\}\rvert=1.4\times10^{-7}`$,
$`\max\lvert R-\mathcal H\{I\}\rvert=5.1\times10^{-6}`$. A quadrature check of $`X`$ itself:
$`X(2)=-0.12005-0.16000i`$ against $`1/(1+2i)^2=-0.12000-0.16000i`$.

### Exercise 5

Both transforms are bounded. $`\widehat{\sin t/t}=\pi\,\mathbf 1_{|\omega|<1}`$, so Plancherel gives
$`\int(\sin t/t)^2dt=\frac1{2\pi}\int\pi^2\mathbf 1_{|\omega|<1}d\omega=\frac{\pi^2\cdot2}{2\pi}=\pi`$. The single frequency $`\omega=0`$ carries no energy on $`L^2(\mathbb R)`$, so P6 gives $`\|\mathcal Hx\|^2=\|x\|^2=\pi`$, so
$`\int\bigl((1-\cos t)/t\bigr)^2dt=\pi`$ too.

Measured with $`f_s=20`$ (rectangle rule, window $`[-L,L)`$), against $`\pi=3.14159`$:

| $`L`$ | $`\int(\sin t/t)^2`$ | $`\int((1-\cos t)/t)^2`$ |
|---|---|---|
| 25 | 3.10183 | 3.02269 |
| 100 | 3.13164 | 3.11176 |
| 400 | 3.13909 | 3.13412 |
| 1600 | 3.14097 | 3.13972 |

(`hht.hilbert` applied to the sampled sinc with $`L=1600`$ gives $`3.13788`$ for $`\int(\mathcal Hx)^2`$.) The deficit shrinks like $`1/L`$,
because the tails of both integrands decay as $`1/t^2`$ and the omitted energy is $`\sim\int_L^\infty t^{-2}dt`$.

### Exercise 6

The response is $`\sum_kh[k]e^{-ik\omega}=-2i\sum_{k\ge1}\frac{\sin k\omega}{\pi k}`$. With
$`\sum_{k\ge1}\sin(k\omega)/k=(\pi-\omega)/2`$ for $`0<\omega<2\pi`$:

```math
H(\omega)=-i\Bigl(1-\frac\omega\pi\Bigr),\qquad0<\omega<\pi ,
```

so a cosine of amplitude 1 at $`\omega`$ becomes $`(1-\omega/\pi)\sin\omega n`$ (up to truncation).

Measured on a record of 32768 samples ($`K=4000`$, gain obtained by projection onto $`\sin\omega n`$ in the middle of the record):

| $`\omega`$ (rad/sample) | measured gain | $`1-\omega/\pi`$ |
|---|---|---|
| 0.1256 | 0.9588 | 0.9600 |
| 0.3141 | 0.8995 | 0.9000 |
| 0.6284 | 0.7998 | 0.8000 |
| 1.5708 | 0.4999 | 0.5000 |

At the lowest frequency, truncation at $`K=4000`$ still matters (the tail of the sum is of order $`1/(K\omega)`$);
elsewhere the agreement is to three or four decimals. At $`\omega=\pi/2`$ the output has half the amplitude it should have.

---

## 10. References

* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* E. C. Titchmarsh, *Introduction to the Theory of Fourier Integrals* (Oxford: Clarendon Press, 1937; 2nd ed., 1948).
* R. N. Bracewell, *The Fourier Transform and Its Applications*, 3rd ed. (McGraw-Hill, 2000).
* L. Cohen, *Time-Frequency Analysis* (Prentice Hall PTR, 1995), chapter 2.
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992). doi:10.1109/5.135376
* N. E. Huang et al., "The empirical mode decomposition and the Hilbert spectrum for nonlinear and non-stationary time series analysis," *Proc. R. Soc. Lond. A* **454**, 903–995 (1998). doi:10.1098/rspa.1998.0193
