"""Numerical experiments for docs/hilbert_transform_basics.md (and the zh-TW version).

Every number quoted in the tutorial is printed here. Run:

    python docs/demo_hilbert_theory.py

NumPy and matplotlib only. Figures are written to docs/figures/hilbert_basics_*.png.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

_trapezoid = getattr(np, "trapezoid", None) or np.trapz  # np.trapezoid needs NumPy >= 2.0

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from hht import hilbert  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
H = hilbert
FS = 20.0
LS = (25, 100, 400, 1600)


def grid(L, fs=FS):
    """Time grid [-L, L) with step 1/fs (2*L*fs samples)."""
    return np.arange(-L * fs, L * fs) / fs


def lorentz(t):
    return 1 / (1 + t**2)


def sinc_t(t):
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(t == 0, 1.0, np.sin(t) / t)


def sinc_h(t):
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(t == 0, 0.0, (1 - np.cos(t)) / t)


def rect(t):
    return np.where(np.abs(t) < 1, 1.0, np.where(np.abs(t) == 1, 0.5, 0.0))


def rect_h(t):
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.log(np.abs((t + 1) / (t - 1))) / np.pi


def no_nyquist(v):
    """Remove DC and Nyquist so that the discrete H satisfies H(Hx) = -x exactly."""
    V = np.fft.fft(v)
    V[0] = 0
    if v.size % 2 == 0:
        V[v.size // 2] = 0
    return np.fft.ifft(V).real


# ---------------------------------------------------------------- T1
def t1_closed_forms():
    print(f"== T1: hht.hilbert against closed forms (fs = {FS:g}); window [-L, L); max error on |t| <= 5")
    print("   (rectangular pulse: also |t -+ 1| >= 0.5, the log singularity is excluded)")
    print(f"   {'L':>5s} {'1/(1+t^2)':>11s} {'sin t/t':>11s} {'rect':>11s} {'cos 3t':>11s} {'cos fits':>11s}")
    rows = []
    for L in LS:
        t = grid(L)
        core = np.abs(t) <= 5
        e_lor = np.max(np.abs(H(lorentz(t)) - t / (1 + t**2))[core])
        e_sin = np.max(np.abs(H(sinc_t(t)) - sinc_h(t))[core])
        far = core & (np.abs(np.abs(t) - 1) >= 0.5)
        e_rect = np.max(np.abs(H(rect(t)) - rect_h(t))[far])
        e_cos = np.max(np.abs(H(np.cos(3 * t)) - np.sin(3 * t))[core])
        m = round(3 * 2 * L / (2 * np.pi))  # integer number of cycles in the window
        w = 2 * np.pi * m / (2 * L)
        e_fit = np.max(np.abs(H(np.cos(w * t)) - np.sin(w * t))[core])
        rows.append((L, e_lor, e_sin, e_rect, e_cos, e_fit))
        print(f"   {L:5d} {e_lor:11.2e} {e_sin:11.2e} {e_rect:11.2e} {e_cos:11.2e} {e_fit:11.2e}")
    t = grid(100)
    print("   rectangular pulse, L = 100: |H[x] - closed form| versus distance d from the edge t = 1 (right side)")
    for d in (0.05, 0.1, 0.25, 0.5, 1.0):
        i = int(np.argmin(np.abs(t - (1 + d))))
        print(f"      d = {d:4.2f}: closed form {rect_h(t[i]):7.4f}, numerical {H(rect(t))[i]:7.4f}, error {abs(H(rect(t))[i] - rect_h(t[i])):.2e}")
    print("   rectangular pulse, L = 100, error on |t| <= 5 (|t -+ 1| >= 0.5) versus the sampling rate")
    for fs2 in (10.0, 20.0, 40.0, 80.0, 160.0):
        t2 = grid(100, fs2)
        far2 = (np.abs(t2) <= 5) & (np.abs(np.abs(t2) - 1) >= 0.5)
        print(f"      fs = {fs2:5.0f}: {np.max(np.abs(H(rect(t2)) - rect_h(t2))[far2]):.2e}")
    # figure 1
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.4), constrained_layout=True)
    for a, (x, hx, hn, lab, xl) in zip(
        ax,
        [
            (lorentz(t), t / (1 + t**2), "t/(1+t^2)", "1/(1+t^2)", 8),
            (sinc_t(t), sinc_h(t), "(1-cos t)/t", "sin t / t", 25),
            (rect(t), rect_h(t), "log kernel", "rect (|t|<1)", 4),
        ],
    ):
        a.plot(t, x, label=f"x = {lab}")
        a.plot(t, H(x), label="hht.hilbert(x)")
        a.plot(t, hx, "k--", lw=0.8, label=f"closed form {hn}")
        a.set_xlim(-xl, xl)
        a.set_xlabel("t")
        a.legend(fontsize=7)
    ax[2].set_ylim(-1.6, 1.6)
    fig.savefig(OUT / "hilbert_basics_pairs.png", dpi=130)
    plt.close(fig)
    return rows


# ---------------------------------------------------------------- T2
def t2_properties():
    rng = np.random.default_rng(0)
    n = 4096
    raw_x = rng.standard_normal(n) + 0.5  # nonzero mean, has a Nyquist component
    raw_y = rng.standard_normal(n)
    x = no_nyquist(raw_x)
    y = no_nyquist(raw_y)
    print("== T2: algebraic properties on random sequences, N = 4096 (circular convention)")
    print("   a) generic input (mean 0.5, Nyquist component present)")
    print(f"      mean of x = {raw_x.mean():.4f}; |X[N/2]|/N = {abs(np.fft.fft(raw_x)[n // 2]) / n:.4f}")
    r = H(H(raw_x)) + raw_x
    print(f"      max|H(Hx) + x|                  = {np.max(np.abs(r)):.3e}")
    print(f"      max|H(Hx) + (x - mean - Nyq)|   = {np.max(np.abs(H(H(raw_x)) + no_nyquist(raw_x))):.3e}")
    print(f"      mean(x) (value of H(Hx)+x - Nyq part check): mean of H(Hx)+x = {r.mean():.4f}")
    print(f"      sum(Hx^2)/sum(x^2)              = {np.sum(H(raw_x)**2) / np.sum(raw_x**2):.4f}"
          f"   (1 - N mean^2 / sum x^2 would be {1 - n * raw_x.mean()**2 / np.sum(raw_x**2):.4f}; the Nyquist part also lost)")
    print(f"      sum(x Hx)/sum(x^2)              = {np.sum(raw_x * H(raw_x)) / np.sum(raw_x**2):.2e}  (orthogonality holds for any x)")
    print(f"      sum(x Hy) + sum(Hx y)           = {np.sum(raw_x * H(raw_y)) + np.sum(H(raw_x) * raw_y):.2e}  (anti-self-adjoint holds for any x, y)")
    print("   b) the same after removing DC and Nyquist")
    print(f"      linearity max|H(2x+3y) - 2Hx - 3Hy| = {np.max(np.abs(H(2*x + 3*y) - 2*H(x) - 3*H(y))):.2e}")
    print(f"      max|H(Hx) + x|                       = {np.max(np.abs(H(H(x)) + x)):.2e}")
    print(f"      |sum(Hx^2)/sum(x^2) - 1|             = {abs(np.sum(H(x)**2) / np.sum(x**2) - 1):.2e}")
    print(f"      sum(x Hx)/sum(x^2)                   = {np.sum(x * H(x)) / np.sum(x**2):.2e}")
    k = 37
    print(f"      time shift   max|H(x shifted) - (Hx) shifted| = {np.max(np.abs(H(np.roll(x, k)) - np.roll(H(x), k))):.2e}")
    rev = lambda v: np.roll(v[::-1], 1)  # v[-n mod N]
    print(f"      reversal     max|H(x(-t)) + (Hx)(-t)|         = {np.max(np.abs(H(rev(x)) + rev(H(x)))):.2e}")
    w = 2 * np.pi * np.fft.fftfreq(n)
    d = lambda v: np.fft.ifft(1j * w * np.fft.fft(v)).real
    print(f"      derivative   max|H(x') - (Hx)'|               = {np.max(np.abs(H(d(x)) - d(H(x)))):.2e}")
    xe = 0.5 * (x + rev(x))
    xo = 0.5 * (x - rev(x))
    print(f"      even -> odd  max|H(xe) + (Hxe)(-t)|           = {np.max(np.abs(H(xe) + rev(H(xe)))):.2e}")
    print(f"      odd -> even  max|H(xo) - (Hxo)(-t)|           = {np.max(np.abs(H(xo) - rev(H(xo)))):.2e}")
    # dilation on a continuous function
    t = grid(400)
    core = np.abs(t) <= 5
    print("   c) dilation H[x(at)] = sgn(a) H[x](at) for x = 1/(1+t^2), H[x](s) = s/(1+s^2), L = 400")
    for a in (2.0, 0.5, -2.0, -0.5):
        lhs = H(lorentz(a * t))
        rhs = np.sign(a) * (a * t) / (1 + (a * t) ** 2)
        print(f"      a = {a:5.1f}: max error on |t| <= 5 = {np.max(np.abs(lhs - rhs)[core]):.2e}")
    n2 = 4096
    f0 = 128 / n2
    s = np.arange(n2)
    print("   d) sign convention and special components")
    print(f"      max|H[cos] - sin| = {np.max(np.abs(H(np.cos(2*np.pi*f0*s)) - np.sin(2*np.pi*f0*s))):.2e};"
          f"  max|H[sin] + cos| = {np.max(np.abs(H(np.sin(2*np.pi*f0*s)) + np.cos(2*np.pi*f0*s))):.2e}")
    print(f"      H[constant 3]       max = {np.max(np.abs(H(np.full(n2, 3.0)))):.2e}")
    print(f"      H[(-1)^n] (Nyquist) max = {np.max(np.abs(H((-1.0) ** s))):.2e}")


# ---------------------------------------------------------------- T3
def t3_kramers_kronig():
    fs = 40.0
    print("== T3: Kramers-Kronig. x(t) = exp(-t) u(t), X(w) = 1/(1+iw), Re X = 1/(1+w^2), Im X = -w/(1+w^2)")
    print(f"   {'W':>5s} {'max|Im X + H[Re X]|':>21s} {'max|Re X - H[Im X]|':>21s}   (|w| <= 20, window |w| < W)")
    errs = []
    for W in (50, 200, 800, 3200):
        w = np.arange(-W * fs, W * fs) / fs
        re = 1 / (1 + w**2)
        im = -w / (1 + w**2)
        core = np.abs(w) <= 20
        e1 = np.max(np.abs(im + H(re))[core])
        e2 = np.max(np.abs(re - H(im))[core])
        errs.append((W, e1, e2))
        print(f"   {W:5d} {e1:21.3e} {e2:21.3e}")
    t = np.arange(0, 60, 1 / fs)
    x = np.exp(-t)
    X = lambda ww: _trapezoid(x * np.exp(-1j * ww * t), t)
    print(f"   X(2) by quadrature = {X(2.0):.5f}; 1/(1+2i) = {1 / (1 + 2j):.5f}")
    # non-causal contrast: exp(-|t|) has X = 2/(1+w^2), real, Im X = 0
    w = np.arange(-800 * fs, 800 * fs) / fs
    re = 2 / (1 + w**2)
    core = np.abs(w) <= 20
    print(f"   non-causal exp(-|t|): X = 2/(1+w^2) is real, but max|H[Re X]| on |w| <= 20 = {np.max(np.abs(H(re))[core]):.3f} (not 0)")
    return errs


# ---------------------------------------------------------------- T4
def t4_kernel():
    fs = FS
    n = 4096
    t = np.arange(n) / fs
    sig, f0 = 8.0, 1.0
    g = np.exp(-((t - 100) ** 2) / (2 * sig**2))
    x = g * np.cos(2 * np.pi * f0 * t)
    exact = g * np.sin(2 * np.pi * f0 * t)  # Bedrosian: omega0*sig = 50
    print(f"== T4: truncated kernel, x = Gaussian(sigma = 8 s) * cos(2 pi t), fs = {fs:g}, N = {n}")
    print(f"   max|hht.hilbert(x) - exact| = {np.max(np.abs(H(x) - exact)):.2e}")
    print(f"   sampled kernel  h[k] = 1/(pi k) (all k != 0): the discrete multiplier is -i (1 - |w|/pi) sgn(w) (see Exercise 6)")
    print(f"   odd kernel      h[k] = 2/(pi k) (k odd), 0 (k even): multiplier -i sgn(w) on (-pi, pi)")
    print(f"   {'K':>6s} {'naive 1/(pi k)':>16s} {'odd 2/(pi k)':>14s}   max error against the closed form; K = half-width in samples")
    res = []
    for K in (10, 50, 200, 1000, 4000):
        k = np.arange(1, K + 1)
        naive = np.zeros(2 * K + 1)
        naive[K + k] = 1 / (np.pi * k)
        naive[K - k] = -naive[K + k]
        odd = np.zeros(2 * K + 1)
        ko = k[k % 2 == 1]
        odd[K + ko] = 2 / (np.pi * ko)
        odd[K - ko] = -odd[K + ko]
        yn = np.convolve(x, naive)[K : K + n]  # same length as x, zeros outside the record
        yo = np.convolve(x, odd)[K : K + n]
        en, eo = np.max(np.abs(yn - exact)), np.max(np.abs(yo - exact))
        res.append((K, en, eo))
        print(f"   {K:6d} {en:16.3e} {eo:14.3e}")
    # a non-localised signal: pure cosine, odd kernel, error on the middle half
    xc = np.cos(2 * np.pi * f0 * t)
    print("   pure cosine (not localised), odd kernel, max error over the middle half of the record")
    for K in (50, 200, 1000):
        k = np.arange(1, K + 1, 2)
        odd = np.zeros(2 * K + 1)
        odd[K + k] = 2 / (np.pi * k)
        odd[K - k] = -odd[K + k]
        yc = np.convolve(xc, odd)[K : K + n]
        mid = slice(n // 4, 3 * n // 4)
        print(f"      K = {K:5d}: {np.max(np.abs(yc - np.sin(2*np.pi*f0*t))[mid]):.3e}")
    # figure 2
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.5), constrained_layout=True)
    Ls = np.array([25, 50, 100, 200, 400, 800, 1600])
    curves = {"1/(1+t^2)": [], "sin t / t": [], "cos 3t": []}
    for L in Ls:
        tt = grid(L)
        c = np.abs(tt) <= 5
        curves["1/(1+t^2)"].append(np.max(np.abs(H(lorentz(tt)) - tt / (1 + tt**2))[c]))
        curves["sin t / t"].append(np.max(np.abs(H(sinc_t(tt)) - sinc_h(tt))[c]))
        curves["cos 3t"].append(np.max(np.abs(H(np.cos(3 * tt)) - np.sin(3 * tt))[c]))
    for lab, v in curves.items():
        ax[0].loglog(Ls, v, "o-", label=lab)
    ax[0].set_xlabel("window half-length L"); ax[0].set_ylabel("max error, |t|<=5")
    ax[0].set_title("closed forms vs window length", fontsize=9); ax[0].legend(fontsize=8)
    w = np.arange(-200 * 40, 200 * 40) / 40.0
    re = 1 / (1 + w**2)
    ax[1].plot(w, -H(re), label="-H[Re X] (numerical)")
    ax[1].plot(w, -w / (1 + w**2), "k--", lw=0.8, label="Im X = -w/(1+w^2)")
    ax[1].set_xlim(-12, 12); ax[1].set_xlabel("w"); ax[1].legend(fontsize=8)
    ax[1].set_title("Kramers-Kronig for exp(-t)u(t)", fontsize=9)
    Ks = np.array([r[0] for r in res])
    ax[2].loglog(Ks, [r[1] for r in res], "o-", label="naive 1/(pi k)")
    ax[2].loglog(Ks, [r[2] for r in res], "s-", label="odd 2/(pi k)")
    ax[2].set_xlabel("kernel half-width K (samples)"); ax[2].set_ylabel("max error")
    ax[2].set_title("truncated kernel", fontsize=9); ax[2].legend(fontsize=8)
    fig.savefig(OUT / "hilbert_basics_convergence.png", dpi=130)
    plt.close(fig)
    return res


# ---------------------------------------------------------------- E (exercises)
def exercises():
    fs = FS
    t = grid(400)
    core = np.abs(t) <= 5
    print("== E1: derivative property. H[-2t/(1+t^2)^2] should equal (1-t^2)/(1+t^2)^2, L = 400")
    x = -2 * t / (1 + t**2) ** 2
    print(f"   max error on |t| <= 5 = {np.max(np.abs(H(x) - (1 - t**2) / (1 + t**2) ** 2)[core]):.2e}")
    print("   and H applied to (1-t^2)/(1+t^2)^2 should give 2t/(1+t^2)^2")
    print(f"   max error on |t| <= 5 = {np.max(np.abs(H((1 - t**2) / (1 + t**2) ** 2) - 2 * t / (1 + t**2) ** 2)[core]):.2e}")

    print("== E2: H(Hx) + x for x = 2 + cos(2 pi 120 s/N) + 0.5 sin(2 pi 280 s/N), N = 16000 samples (no Nyquist content)")
    n = t.size
    xx = 2 + np.cos(2 * np.pi * 120 * np.arange(n) / n) + 0.5 * np.sin(2 * np.pi * 280 * np.arange(n) / n)
    r = H(H(xx)) + xx
    print(f"   H(Hx) + x: min {r.min():.6f}, max {r.max():.6f} (the DC value is 2)")
    print(f"   sum(Hx^2) = {np.sum(H(xx)**2):.4f}, sum(x^2) = {np.sum(xx**2):.4f}, sum((x - 2)^2) = {np.sum((xx - 2)**2):.4f}")

    print("== E3: dilation to a general Lorentzian: H[1/(a^2+t^2)] = t/(a (a^2+t^2)), L = 400")
    for a in (0.5, 2.0, 3.0):
        e = np.max(np.abs(H(1 / (a**2 + t**2)) - t / (a * (a**2 + t**2)))[core])
        print(f"   a = {a:3.1f}: max error on |t| <= 5 = {e:.2e}")

    print("== E4: Kramers-Kronig for x(t) = t exp(-t) u(t): X = 1/(1+iw)^2, Re X = (1-w^2)/(1+w^2)^2, Im X = -2w/(1+w^2)^2")
    fs4 = 40.0
    w = np.arange(-400 * fs4, 400 * fs4) / fs4
    re = (1 - w**2) / (1 + w**2) ** 2
    im = -2 * w / (1 + w**2) ** 2
    c = np.abs(w) <= 20
    print(f"   max|Im X + H[Re X]| = {np.max(np.abs(im + H(re))[c]):.2e}; max|Re X - H[Im X]| = {np.max(np.abs(re - H(im))[c]):.2e} (|w| <= 20, window |w| < 400)")
    tt = np.arange(0, 80, 1 / fs4)
    xt = tt * np.exp(-tt)
    Xq = _trapezoid(xt * np.exp(-2j * tt), tt)
    print(f"   X(2) by quadrature = {Xq:.5f}; 1/(1+2i)^2 = {1 / (1 + 2j) ** 2:.5f}")

    print("== E5: energy of the pair sin t / t, (1 - cos t)/t: both integrals equal pi")
    for L in LS:
        tg = grid(L)
        a = np.sum(sinc_t(tg) ** 2) / FS
        b = np.sum(sinc_h(tg) ** 2) / FS
        print(f"   L = {L:5d}: int (sin t/t)^2 = {a:.5f}, int ((1-cos t)/t)^2 = {b:.5f}, pi = {np.pi:.5f}")
    tg = grid(1600)
    print(f"   int (H[x])^2 by hht.hilbert, L = 1600: {np.sum(H(sinc_t(tg))**2) / FS:.5f}")

    print("== E6: naive sampled kernel 1/(pi k): multiplier -i (1 - |w|/pi) sgn(w), w in rad/sample")
    n = 32768
    s = np.arange(n)
    K = 4000
    k = np.arange(1, K + 1)
    naive = np.zeros(2 * K + 1)
    naive[K + k] = 1 / (np.pi * k)
    naive[K - k] = -naive[K + k]
    for f in (0.02, 0.05, 0.1, 0.25):
        w0 = 2 * np.pi * f
        m = max(1, round(f * n)) 
        w0 = 2 * np.pi * m / n
        xc = np.cos(w0 * s)
        y = np.convolve(xc, naive)[K : K + n]
        mid = slice(K, n - K)
        gain = np.sum(y[mid] * np.sin(w0 * s[mid])) / np.sum(np.sin(w0 * s[mid]) ** 2)
        print(f"   w = {w0:.4f} rad/sample: measured gain {gain:.4f}, predicted 1 - w/pi = {1 - w0 / np.pi:.4f}")


if __name__ == "__main__":
    t1_closed_forms()
    t2_properties()
    t3_kramers_kronig()
    t4_kernel()
    exercises()
    print("figures ->", OUT)
