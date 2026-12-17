# The Hilbert Transform in Practice: Discrete Implementation, End Effect and a Causal Version

*A from-scratch tutorial for the `hht` package.*
*繁體中文版：[hilbert_transform.zh-TW.md](hilbert_transform.zh-TW.md)*
*Next: [instantaneous_frequency.md](instantaneous_frequency.md). Context: [why_emd_gives_frequency.md](why_emd_gives_frequency.md).*

*See also: [hilbert_transform_basics.md](hilbert_transform_basics.md) (definition, properties and proofs) and [analytic_signal.md](analytic_signal.md) (the complex representation); this page covers the discrete implementation.*

Every number below is produced by [`demo_hilbert_if.py`](demo_hilbert_if.py)
with the code in `src/hht/analytic.py`:

```powershell
python docs/demo_hilbert_if.py     # prints the numbers, writes docs/figures/*.png
```

**What you will be able to do after reading:** say exactly what `hilbert(x)`
computes, why it turns a real signal into a rotating complex number, where the
discrete version loses information (DC, Nyquist, the record ends), when its
result is *not* what you expect (Bedrosian), and how a causal, real-time
version differs from the FFT one.

---

## 1. The problem it solves

A real signal $`x(t)`$ is a single number per instant. To speak of an
*amplitude* and a *phase* at that instant we need **two** numbers: a point
on a circle. The Hilbert transform supplies the missing second coordinate, the
**quadrature** (90°-shifted) partner $`y(t)=\mathcal H[x](t)`$, so that

```math
z(t)=x(t)+i\,y(t)=a(t)\,e^{i\theta(t)} .
```

Then $`a=|z|`$ is the instantaneous amplitude, $`\theta=\arg z`$ the instantaneous
phase, and $`\dot\theta`$ the instantaneous frequency
([next tutorial](instantaneous_frequency.md)).

Without a rule, the split $`x=a\cos\theta`$ is **not unique**: infinitely many
pairs $`(a,\theta)`$ give the same $`x`$. The Hilbert transform is one specific
rule, and the rest of this document explains what the rule is and what it costs.

---

## 2. Definition

```math
\mathcal H[x](t)=\frac1\pi\,\mathrm{P.V.}\!\!\int_{-\infty}^{\infty}\frac{x(\tau)}{t-\tau}\,d\tau
=\Bigl(x * \tfrac{1}{\pi t}\Bigr)(t).
```

It is a **convolution with $`1/(\pi t)`$**. The kernel is not integrable at
$`\tau=t`$ (it blows up like $`1/u`$), so the integral is a *principal value*: take
symmetric intervals around the singularity and let them shrink, so the positive
and negative infinities cancel.

Two consequences worth stating before any algebra:

* The kernel decays only like $`1/t`$, so **every** sample influences every
  other. The transform is *global* and *non-causal* (it uses the future).
  This is the root of the end effect (Section 6) and of the real-time
  difficulty (Section 7).
* Convolution means it is **linear and time-invariant**: shift the input, the
  output shifts the same amount.

---

## 3. In the frequency domain: a 90° phase shifter

The Fourier transform of $`\mathrm{P.V.}\,1/(\pi t)`$ is $`-i\,\mathrm{sgn}(\omega)`$,
so

```math
\widehat{\mathcal H[x]}(\omega)=-i\,\mathrm{sgn}(\omega)\,\hat x(\omega),
\qquad
-i\,\mathrm{sgn}(\omega)=\begin{cases}-i=e^{-i\pi/2}&\omega>0\\[2pt]+i=e^{+i\pi/2}&\omega<0\end{cases}
```

Magnitude 1 everywhere (except at $`\omega=0`$, where it is 0), phase $`-90^\circ`$
for positive frequencies and $`+90^\circ`$ for negative ones. A real signal is a sum of
pairs $`e^{i\omega t}+e^{-i\omega t}`$, so the transform rotates each positive
component by $`-90^\circ`$ and its mirror by $`+90^\circ`$:

```math
\mathcal H[\cos\omega t]=\sin\omega t,\qquad
\mathcal H[\sin\omega t]=-\cos\omega t .
```

(Check: $`\cos\omega t=\tfrac12(e^{i\omega t}+e^{-i\omega t})\mapsto \tfrac12(-ie^{i\omega t}+ie^{-i\omega t})=\sin\omega t`$.)

**Every frequency is shifted by the same 90°, regardless of its value.** This is
the property that makes $`z`$ useful, and it is *not* a time delay (a delay would
shift phase in proportion to frequency).

### Properties (each is tested in `tests/test_hilbert.py` or shown in the demo)

| Property | Statement | Note |
|---|---|---|
| linear, shift-invariant | $`\mathcal H[\alpha x+\beta u]=\alpha\mathcal Hx+\beta\mathcal Hu`$ | convolution |
| amplitude-flat | $`\lvert\widehat{\mathcal H}\rvert=1`$ for $`\omega\ne0`$ | energy of $`y`$ = energy of $`x`$ (minus DC) |
| $`x\perp\mathcal Hx`$ | $`\int x\,\mathcal Hx\,dt=0`$ | quadrature |
| apply twice | $`\mathcal H[\mathcal H[x]]=-x`$ | only for signals with no DC (and, discretely, no Nyquist) |
| kills DC | $`\mathcal H[\text{const}]=0`$ | the response at $`\omega=0`$ is 0 |

Exp H1 confirms the numbers: $`\max|\mathcal H[\cos]-\sin|=5\times10^{-15}`$,
$`\mathcal H[\text{const}]=0`$, $`\mathcal H[(-1)^n]=0`$. Applying the transform twice
to *zero-mean white noise* gave an error of $`4.3\times10^{-2}`$, not zero. The
reason is that the discrete noise still contains a Nyquist bin, which the
discrete transform also deletes (Section 5). The identity $`\mathcal H^2=-I`$
holds exactly only after removing both DC and the Nyquist component.

---

## 4. The analytic signal

```math
z(t)=x(t)+i\,\mathcal H[x](t).
```

Its spectrum follows from Section 3. With $`U`$ the unit step,

```math
Z(\omega)=\hat x(\omega)+i\bigl(-i\,\mathrm{sgn}\,\omega\bigr)\hat x(\omega)
=\bigl(1+\mathrm{sgn}\,\omega\bigr)\hat x(\omega)=2\,U(\omega)\,\hat x(\omega).
```

**The analytic signal is the original signal with its negative frequencies
deleted and its positive frequencies doubled.** Nothing is lost for a real
signal, because the negative half was just the complex conjugate mirror of the
positive half.

Why "analytic"? A function built only from $`e^{i\omega t}`$ with $`\omega>0`$ can be
continued to complex time $`t+i\tau`$, where each term becomes
$`e^{i\omega t}e^{-\omega\tau}`$ and *decays* for $`\tau>0`$. So $`z`$ is the boundary
value of a function that is analytic in the upper half plane. That is exactly
what ties the real part $`x`$ to the imaginary part $`\mathcal Hx`$ (they are a
Hilbert-transform pair, the same relation as Kramers–Kronig in physics).

**Why this resolves the non-uniqueness of Section 1.** Among all
$`(a,\theta)`$ with $`a\cos\theta=x`$, the analytic signal picks the one whose
complex signal $`ae^{i\theta}`$ contains **only positive frequencies**. That is a
definite, computable rule. Whether the result is *physically sensible* is a
separate question (Section 8).

---

## 5. The discrete transform used in `hht`

For $`N`$ samples, the FFT version applies the weights of $`2U(\omega)`$ to the DFT:

| DFT bin $`k`$ | weight |
|---|---|
| $`0`$ (DC) | 1 |
| $`1,\dots,N/2-1`$ (even $`N`$), or $`1,\dots,(N-1)/2`$ (odd $`N`$) | 2 |
| $`N/2`$ (Nyquist, even $`N`$ only) | 1 |
| the rest (negative frequencies) | 0 |

DC and Nyquist are their *own* conjugate mirror, so they are kept once, not
doubled. Then `analytic_signal(x) = ifft(fft(x) * weights)`; `hilbert(x)` is its
imaginary part. That is the whole implementation in `src/hht/analytic.py`.

Consequences, all measured in Exp H1:

* The imaginary part is **exactly zero for a constant** and for the Nyquist
  sequence $`(-1)^n`$. The transform cannot see DC or Nyquist, because a
  90°-shifted constant has no meaning.
* **Even and odd $`N`$ both work**, but the bookkeeping differs (no Nyquist bin
  for odd $`N`$).
* Cost $`O(N\log N)`$.
* **The sample spacing must be uniform.** The FFT has no time stamps. Data
  with gaps (good-time-interval gaps in X-ray light curves) cannot be fed in
  as-is; it must be resampled, interpolated, or cut into gap-free segments.

---

## 6. The end effect: the DFT assumes the record repeats

The FFT treats the $`N`$ samples as **one period of an infinite periodic signal**.
If the last sample does not flow smoothly into the first, the periodic
extension has a jump there, and a jump has a $`1/t`$-decaying Hilbert transform.
The error leaks into the whole record but is largest near the two ends.

Exp H2a uses a 5.25 Hz tone sampled for 10 s, i.e. 52.5 cycles, so the record
wraps from $`x[N-1]\approx-0.95`$ back to $`x[0]=1`$ (a jump of 1.95). Maximum
$`|\mathcal H[x]-\sin|`$ at a given distance from either end:

| distance from an end (samples) | 0–10 | 10–25 | 25–50 | 50–100 | 100–250 | 250–500 |
|---|---|---|---|---|---|---|
| max error | 1.404 | 0.097 | 0.031 | 0.015 | 0.0067 | 0.0021 |

It falls roughly as $`1/\text{distance}`$, as the kernel predicts. For comparison,
an **integer** number of cycles gives $`5\times10^{-15}`$ everywhere (no wrap jump).

![Edge effect and FIR accuracy](figures/hilbert_edge_and_fir.png)

What to do about it:

1. **Discard** a margin at each end (the safe default). A rule of thumb from the
   table: a few cycles, or a few percent of the record.
2. **Taper** or **extend** the record (mirror, or predict with an AR model)
   before transforming, then crop.
3. **Choose the window** to hold an integer number of cycles when you control it.
4. For IMFs, remember EMD has its *own* end effect on top of this one; they add.

---

## 7. A causal version for real-time use

The FFT transform needs the whole record, so it is **non-causal**. For a stream
you can use a finite-impulse-response (FIR) approximation of the kernel:

```math
h[n]=\begin{cases}\dfrac{2}{\pi n}& n\ \text{odd}\\[4pt] 0&n\ \text{even}\end{cases},
\qquad n=-M,\dots,M,
```

multiplied by a window (Hamming here). The output at sample $`n`$ needs $`M`$
future samples, so the **latency is $`M=(\text{taps}-1)/2`$ samples**.

Exp H2b: maximum error of an interior 100 Hz-sampled tone, by tap count and tone
frequency (Nyquist = 50 Hz):

| taps (latency) | 1 Hz | 2 Hz | 5 Hz | 10 Hz | 20 Hz | 35 Hz | 45 Hz | 48 Hz |
|---|---|---|---|---|---|---|---|---|
| 31 (15) | 0.681 | 0.406 | 0.0219 | 0.0011 | 0.0007 | 0.0033 | 0.0219 | 0.406 |
| 101 (50) | 0.156 | 0.0039 | 0.0025 | 0.0016 | 0.0010 | 0.0012 | 0.0025 | 0.0039 |
| 301 (150) | 0.0019 | 0.0023 | 0.0011 | 0.0005 | 0.0003 | 0.0004 | 0.0011 | 0.0023 |

Read it as a rule: **the FIR transformer works in the middle of the band and
fails near DC and near Nyquist**, and the band where it works grows with the tap
count. An odd-length antisymmetric FIR *must* have zero gain at both DC and
Nyquist, so the failure is structural. Pick the tap count from the *lowest*
frequency you need, and the latency follows from it.

Design implication for a streaming Rust core: either overlap-save blocks with an
FFT (latency of one block, edge handling per block) or a direct FIR (fixed
latency $`M`$). The IMF you transform must already be causal-ish, which EMD is not;
see the sliding-window discussion in the EMD tutorial.

---

## 8. Bedrosian's theorem: when $`\mathcal H[a\cos\phi]=a\sin\phi`$

We usually *want* the Hilbert transform to map $`a(t)\cos\phi(t)`$ to
$`a(t)\sin\phi(t)`$, so that $`z=a\,e^{i\phi}`$ with the amplitude and phase we
intended. This is **true only under a spectral condition** (Bedrosian; full proof and examples in [bedrosian.md](bedrosian.md)): if the
spectrum of $`a(t)`$ lies in $`|\omega|<\omega_0`$ and the spectrum of $`\cos\phi(t)`$
lies entirely in $`|\omega|>\omega_0`$, then the identity is exact. In words:
**the envelope must vary more slowly than the carrier, with no spectral overlap.**

Exp H3: $`x=(1+0.5\cos 2\pi Wt)\cos(2\pi\cdot20\,t)`$. The error
$`\max|\mathcal H[x]-a\sin|`$:

| envelope frequency $`W`$ (Hz) | 2 | 5 | 10 | 15 | 19 | 20 | 22 | 25 | 30 | 40 |
|---|---|---|---|---|---|---|---|---|---|---|
| error | $`3\!\times\!10^{-13}`$ | $`2\!\times\!10^{-13}`$ | $`2\!\times\!10^{-13}`$ | $`3\!\times\!10^{-13}`$ | $`3\!\times\!10^{-13}`$ | $`3\!\times\!10^{-13}`$ | **0.50** | **0.50** | **0.48** | **0.77** |

![Bedrosian](figures/hilbert_bedrosian.png)

It is exact up to $`W=f_0`$ and breaks the instant $`f_0-W`$ goes negative: the lower
sideband $`f_0-W`$ then folds into negative frequency and is rotated the wrong way.
The error is not small, up to the size of the signal itself.

**Why this matters for HHT.** The IMF conditions are *heuristics* that try to make
the Bedrosian condition hold approximately. Nothing guarantees it. A strongly
frequency-modulated IMF has spectral content on both sides of zero; the
instantaneous-frequency tutorial measures the resulting error floor.

---

## 9. Pitfalls checklist

* DC is deleted from $`y`$. Subtract the mean *before* the transform and don't
  expect $`\mathcal H^2=-I`$ otherwise.
* Non-uniform sampling or gaps: **invalid** input for the FFT version.
* Non-integer cycles in the record: end effect (Section 6).
* The transform does not know about noise: white noise has a Hilbert partner of
  equal power, so the analytic phase of a noisy signal is noisy where $`|z|`$ is
  small.
* Don't differentiate unwrapped phase blindly; see the next tutorial for the
  options.
* Anything you conclude from the first and last few cycles is suspect.

## 10. API in this repository

```python
from hht import analytic_signal, hilbert, instantaneous_frequency
z = analytic_signal(x)          # complex, same length
y = hilbert(x)                  # imaginary part of z
r = instantaneous_frequency(x, fs=100.0)   # .frequency, .amplitude, .phase
```

## 11. Exercises

1. Apply `hilbert` to a square wave. Where is the error against the ideal
   (known closed-form) transform largest, and why?
2. Take the Exp H2a tone with 52 and with 52.5 cycles. Plot
   $`|\mathcal H[x]-\sin|`$ along the record for both.
3. Build a 63-tap FIR transformer and measure its magnitude response by feeding
   tones at 40 frequencies. Where does it fall below 0.99?
4. Repeat Exp H3 with a *frequency-modulated* carrier. Can you find a
   Bedrosian-type threshold?
5. Prove from $`Z=2U\hat x`$ that $`\int x\,\mathcal Hx\,dt=0`$.

## 12. Solutions

All numbers below were produced by the snippets shown (NumPy, `hht`,
sampling rate 100 Hz unless stated).

### Exercise 1

**Setup.** Take $`x(t)=\mathrm{sgn}\sin\theta`$ with $`\theta=2\pi\cdot5\,t`$, 5 whole cycles on $`N=1000`$
samples (so the record wraps without a jump). Its Fourier series is
$`x=\tfrac4\pi\sum_{k\ge0}\sin((2k+1)\theta)/(2k+1)`$. Since $`\mathcal H[\sin m\theta]=-\cos m\theta`$,

```math
\mathcal H[x]=-\frac4\pi\sum_{k\ge0}\frac{\cos((2k+1)\theta)}{2k+1}
=-\frac2\pi\ln\Bigl\lvert\cot\frac\theta2\Bigr\rvert
=\frac2\pi\ln\Bigl\lvert\tan\frac\theta2\Bigr\rvert ,
```

using $`\sum_{k\ge0}\cos((2k+1)\theta)/(2k+1)=\tfrac12\ln\lvert\cot(\theta/2)\rvert`$. This has a
logarithmic singularity at every jump of $`x`$.

```python
N = 1000
t = (np.arange(N) + 0.5) / N          # half-sample offset: no sample sits on a jump
x = np.sign(np.sin(2*np.pi*5*t))
ideal = (2/np.pi) * np.log(np.abs(np.tan(np.pi*5*t)))
err = np.abs(hilbert(x) - ideal)
```

**Result.** The error is largest **right next to the jumps** and falls roughly as
the inverse of the distance to the nearest jump (jumps are 100 samples apart):

| distance from a jump (samples) | 0–2 | 2–5 | 5–10 | 10–20 | 20–50 |
|---|---|---|---|---|---|
| max error | 0.367 | 0.119 | 0.059 | 0.031 | 0.017 |

The median error over the record is 0.014. The largest value, 0.367, occurs at the
sample half a step from a jump.

**Why.** The ideal transform diverges logarithmically at a jump, but the discrete
transform sees only the DFT bins up to Nyquist. The harmonics of the square wave
decay only like $`1/m`$, so the part above Nyquist is not small: it is aliased into the
band, and the log singularity is replaced by a finite value. The mismatch is
concentrated where the singularity is, and its tail decays like $`1/\text{distance}`$ (the
same kernel behaviour as in Section 6). Interpretation note: if a sample falls
exactly on a jump, $`\mathrm{sgn}(0)=0`$ and the ideal value is infinite, so the
comparison is meaningless there; the half-sample offset avoids that case.

### Exercise 2

```python
fs, n = 100.0, 1000
t = np.arange(n) / fs
for cycles in (52, 52.5):
    f0 = cycles / 10.0
    x = np.cos(2*np.pi*f0*t)
    err = np.abs(hilbert(x) - np.sin(2*np.pi*f0*t))
    plt.semilogy(t, np.maximum(err, 1e-17), label=f"{cycles} cycles")
plt.legend(); plt.xlabel("time (s)"); plt.ylabel("|H[x] - sin|")
```

| record | $`x[0]`$ | $`x[N-1]`$ | max error | where | samples with error above $`10^{-3}`$ |
|---|---|---|---|---|---|
| 52 cycles | 1.000 | 0.947 | $`5\times10^{-14}`$ | everywhere (round-off) | 0 |
| 52.5 cycles | 1.000 | $`-0.946`$ | 1.404 | the last sample (1.14 at the start) | 428 of 1000 |

For 52 cycles the periodic extension is continuous (the last sample is one
ordinary step before $`x[0]`$), so the error is round-off over the whole record
and the curve is flat near $`10^{-14}`$. For 52.5 cycles the wrap goes from
$`-0.946`$ to $`1`$, a jump of 1.946; the error is of order 1 at both ends and decays
roughly as the inverse distance from the ends (about 0.002 in the middle of the
record, samples 250 to 750).

### Exercise 3

```python
taps, m = 63, 31
k = np.arange(-m, m + 1)
h = np.zeros(taps); odd = k % 2 != 0
h[odd] = 2 / (np.pi * k[odd]); h *= np.hamming(taps)

fs, n = 100.0, 4000
t = np.arange(n) / fs
gain = []
for f in np.linspace(0.5, 49.5, 40):           # 40 test tones
    y = np.convolve(np.cos(2*np.pi*f*t), h, mode="same")
    gain.append(np.sqrt(2*np.mean(y[200:-200]**2)))   # amplitude of the output tone
```

The measured gain is between 0.997 and 1.003 for every tone from 3.0 Hz to 47.0 Hz
(ripple of about $`\pm0.3\%`$). It falls below 0.99 at exactly four of the 40 tones:

| frequency (Hz) | 0.5 | 1.76 | 48.24 | 49.5 |
|---|---|---|---|---|
| gain | 0.328 | 0.881 | 0.881 | 0.328 |

Evaluating the exact frequency response $`\lvert\sum_n h[n]e^{-i\omega n}\rvert`$ on a dense
grid gives the band where the gain is at least 0.99: **2.6 Hz to 47.4 Hz**, i.e. about
2.6 percent of the sampling rate from either end (peak gain 1.004). The failure is
at both ends because an odd-length antisymmetric FIR has zero gain at DC and at
Nyquist (Section 7); 63 taps simply give a transition band about 2.6 Hz wide.

### Exercise 4

**Experiment.** Constant amplitude and a sinusoidally frequency-modulated carrier,
$`\phi(t)=2\pi f_0t+\beta\sin 2\pi f_mt`$ with $`f_0=20`$ Hz, 10 s, and the error
$`\max\lvert\mathcal H[\cos\phi]-\sin\phi\rvert`$:

```python
ph = 2*np.pi*f0*t + beta*np.sin(2*np.pi*fm*t)
err = np.max(np.abs(hilbert(np.cos(ph)) - np.sin(ph)))
```

Here the Bedrosian-type requirement is that $`e^{i\phi}`$ has no negative-frequency
content. The spectrum of an FM tone has sidebands $`f_0\pm nf_m`$ with weights
$`J_n(\beta)`$ (Bessel functions), which decay fast once $`n>\beta`$. A natural
threshold is therefore Carson's bandwidth rule: the lower edge $`f_0-(\beta+1)f_m`$ must stay
positive. Measured error against $`(\beta+1)f_m/f_0`$:

| $`(\beta+1)f_m/f_0`$ | 0.3 | 0.5 | 0.7 | 0.8 | 0.9 | 1.0 | 1.1 | 1.3 | 1.6 |
|---|---|---|---|---|---|---|---|---|---|
| error, $`f_m=1`$ | $`7\!\times\!10^{-12}`$ | $`8\!\times\!10^{-7}`$ | $`7\!\times\!10^{-4}`$ | $`7\!\times\!10^{-3}`$ | 0.046 | 0.19 | 0.56 | 1.79 | 2.06 |
| error, $`f_m=2`$ | $`5\!\times\!10^{-8}`$ | $`8\!\times\!10^{-5}`$ | $`4\!\times\!10^{-3}`$ | 0.019 | 0.060 | 0.16 | 0.33 | 0.97 | 2.00 |
| error, $`f_m=5`$ | $`2\!\times\!10^{-7}`$ | $`5\!\times\!10^{-4}`$ | $`9\!\times\!10^{-3}`$ | 0.023 | 0.051 | 0.096 | 0.16 | 0.37 | 0.93 |

**Answer.** Yes, but it is a soft threshold, not the cliff of the AM case. The
error is small (below about 0.02) while $`(\beta+1)f_m\lesssim0.8f_0`$, reaches the
order of 0.1 at $`(\beta+1)f_m\approx f_0`$ and saturates near 2 (the whole signal
mis-rotated) once the band is well past $`f_0`$. Equivalently: the frequency
deviation $`\beta f_m`$ plus one modulation frequency must fit below the carrier. The
reason there is no sharp edge is that the Bessel sideband weights taper
continuously instead of stopping, so some energy always lies beyond Carson's band.

### Exercise 5

Let $`x`$ be real and in $`L^2`$, $`y=\mathcal Hx`$, $`z=x+iy`$ with
$`Z=2U\hat x`$ ($`U`$ the unit step, so $`Z(\omega)=0`$ for $`\omega<0`$).

Use the bilinear (non-conjugated) Parseval relation
$`\int f(t)g(t)\,dt=\tfrac1{2\pi}\int F(\omega)G(-\omega)\,d\omega`$ with $`f=g=z`$:

```math
\int z(t)^2\,dt=\frac1{2\pi}\int Z(\omega)\,Z(-\omega)\,d\omega .
```

For every $`\omega\neq0`$ at least one of $`Z(\omega)`$, $`Z(-\omega)`$ lies on the negative
half-line and vanishes, so the integrand is zero almost everywhere and
$`\int z^2\,dt=0`$. Now $`z^2=(x^2-y^2)+2i\,xy`$ with $`x,y`$ real, so taking the
imaginary part gives

```math
\int x\,y\,dt=0 ,
```

and the real part gives $`\int x^2\,dt=\int y^2\,dt`$ as a by-product.

Alternative (same fact, directly): $`\int x\,y\,dt=\tfrac1{2\pi}\int\hat x\,\overline{\hat y}\,d\omega`$ with
$`\hat y=-i\,\mathrm{sgn}(\omega)\hat x`$, so the integrand is $`+i\,\mathrm{sgn}(\omega)\lvert\hat x\rvert^2`$; for real $`x`$
the factor $`\lvert\hat x\rvert^2`$ is even, so the integrand is odd and the integral vanishes.

Discrete check: for random data with a nonzero mean, `np.sum(x*hilbert(x))` is
$`3.6\times10^{-15}`$ ($`N=1024`$) and $`1.6\times10^{-14}`$ ($`N=1001`$), against
$`\sum x^2\approx5\times10^3`$. The energy statement holds only after removing the bins
the transform deletes: for zero-mean data $`\sum x^2-\sum y^2`$ is $`2\times10^{-13}`$ for odd
$`N=1001`$, but 1.72 for even $`N=1024`$, which is exactly the energy of the Nyquist bin.

## 13. References

* R. N. Bracewell, *The Fourier Transform and Its Applications*, 3rd ed. (McGraw-Hill, 2000). Note that Bracewell's sign convention for the Hilbert transform is the opposite of the one used here.
* D. Gabor, "Theory of communication. Part 1: The analysis of information," *J. Inst. Electr. Eng.* **93**(III-26), 429–441 (1946). doi:10.1049/ji-3-2.1946.0074
* E. Bedrosian, "A product theorem for Hilbert transforms," *Proc. IEEE* **51**(5), 868–869 (1963). doi:10.1109/PROC.1963.2308 (an earlier RAND memorandum RM-3439, 1962, covers the same result)
* Y. Xu, D. Yan, "The Bedrosian identity for the Hilbert transform of product functions," *Proc. Am. Math. Soc.* **134**(9) (2006).
* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), chapter "Discrete Hilbert Transforms".
* B. Boashash, "Estimating and interpreting the instantaneous frequency of a signal. Part 1: Fundamentals," *Proc. IEEE* **80**(4), 520–538 (1992), doi:10.1109/5.135376; "Part 2: Algorithms and applications," *ibid.* 540–568.
