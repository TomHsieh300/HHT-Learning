"""Numerical experiments for docs/nuttall.md and docs/nuttall.zh-TW.md.

Run:  python docs/demo_nuttall.py

Quantity studied.  For a real signal x = a cos(phi) with quadrature function
q = a sin(phi) and complex companion u = x + i q = a exp(i phi):

    E = integral (H[x] - q)^2 dt          (energy of the quadrature error)
    E_neg = integral |u_-|^2 dt            (energy of the negative-frequency part of u)

Derived identity (docs/nuttall.md, section 3):  H[x] - q = -2 Im u_-  and  E = 2 E_neg.
On a DFT grid the DC bin (and the Nyquist bin) is shared equally between u_+ and u_-.
"""

from __future__ import annotations

import math
import pathlib
import sys

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from hht import analytic_signal, hilbert  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)


def bessel_j(n: int, x: float, m: int = 20000) -> float:
    """J_n(x) = (1/pi) * integral_0^pi cos(n tau - x sin tau) d tau (trapezoid, periodic)."""
    tau = np.linspace(0.0, np.pi, m + 1)
    f = np.cos(n * tau - x * np.sin(tau))
    return float((f[:-1].sum() + f[1:].sum()) * 0.5 * (np.pi / m) / np.pi)


def neg_part(u: np.ndarray) -> np.ndarray:
    """u_-: strictly negative-frequency part of a complex signal (DFT bins above Nyquist)."""
    n = u.size
    U = np.fft.fft(u)
    W = np.zeros(n)
    W[np.arange(n) > n // 2] = 1.0
    return np.fft.ifft(U * W)


def special_part(q: np.ndarray) -> np.ndarray:
    """Part of q living in the DC and Nyquist DFT bins (zero measure in the continuous theory)."""
    n = q.size
    Q = np.fft.fft(q)
    W = np.zeros(n)
    W[0] = 1.0
    if n % 2 == 0:
        W[n // 2] = 1.0
    return np.fft.ifft(Q * W).real


def measures(x: np.ndarray, q: np.ndarray, fs: float):
    """Return (E_time, 2*E_neg + E_special, pointwise identity residual, E/||x||^2).

    E_time = sum (H[x]-q)^2 / fs.  E_neg is the energy of the strictly negative-frequency part of
    u = x + i q; E_special is the energy of q in the DC and Nyquist bins.  On a DFT grid the exact
    statement is  H[x] - q = -2 Im u_- - q_special  and  E = 2 E_neg + E_special.
    """
    u = x + 1j * q
    um = neg_part(u)
    qs = special_part(q)
    err = hilbert(x) - q
    e_time = float(np.sum(err**2) / fs)
    e_neg = float(np.sum(np.abs(um) ** 2) / fs)
    e_sp = float(np.sum(qs**2) / fs)
    resid = float(np.max(np.abs(err + 2 * um.imag + qs)))
    ex = float(np.sum(x**2) / fs)
    return e_time, 2 * e_neg + e_sp, resid, e_time / ex


# =============================================================== N1
def n1_identity():
    fs, T = 200.0, 10.0
    t = np.arange(0, T, 1 / fs)
    rng = np.random.default_rng(1)
    sig = {}
    a = 1 + 0.5 * np.cos(2 * np.pi * 2 * t)
    phi = 2 * np.pi * 20 * t
    sig["AM (W=2, f0=20)"] = (a, phi)
    phf = 2 * np.pi * 20 * t + 3.0 * np.sin(2 * np.pi * 1 * t)
    sig["FM (beta=3)"] = (np.ones_like(t), phf)
    sig["AM-FM"] = (a, phf)
    sig["chirp 5 -> 35 Hz"] = (np.ones_like(t), 2 * np.pi * (5 * t + 1.5 * t**2))
    sig["Gaussian pulse (w0 s=2.5)"] = (np.exp(-((t - 5) ** 2) / (2 * 0.05**2)), 2 * np.pi * 8 * (t - 5))
    # Bedrosian condition fails badly: 3 Hz carrier, envelope = 1 + band-limited noise up to 10 Hz
    n = t.size
    Wf = np.fft.rfft(rng.standard_normal(n))
    fr = np.fft.rfftfreq(n, 1 / fs)
    Wf[fr > 10] = 0
    env = np.fft.irfft(Wf, n)
    env = 1 + 0.5 * env / np.std(env)
    sig["wide-band envelope on 3 Hz carrier"] = (env, 2 * np.pi * 3 * t)
    sig["AM, W=25 > f0=20"] = (1 + 0.5 * np.cos(2 * np.pi * 25 * t), 2 * np.pi * 20 * t)
    print("== N1: E = int (H[x]-q)^2 dt versus 2 x (negative-frequency energy of u = a e^{i phi}), fs=200 Hz, T=10 s")
    print(f"   {'signal':36s} {'E':>11s} {'2E_neg+E_sp':>12s} {'max|H[x]-q+2Im u_-|':>20s} {'E/||x||^2':>11s}")
    rows = {}
    for name, (a_, ph_) in sig.items():
        x = a_ * np.cos(ph_)
        q = a_ * np.sin(ph_)
        e, e2, res, rel = measures(x, q, fs)
        rows[name] = (e, e2, res, rel)
        print(f"   {name:36s} {e:11.4e} {e2:12.4e} {res:20.2e} {rel:11.3e}")
    # figure: relative error energy per signal
    names = list(rows)
    fig, ax = plt.subplots(figsize=(9, 4), constrained_layout=True)
    pos = np.arange(len(names))
    rel = [max(rows[k][3], 1e-28) for k in names]
    ax.barh(pos, rel, color="C0")
    ax.set_xscale("log")
    ax.set_yticks(pos)
    ax.set_yticklabels(names, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(1e-28, 1)
    ax.set_xlabel("E / ||x||^2   (values near 1e-26 are round-off)")
    ax.set_title("Quadrature-error energy relative to signal energy")
    fig.savefig(OUT / "nuttall_cases.png", dpi=130)
    plt.close(fig)
    return rows


# =============================================================== N2
def n2_gaussian():
    fs, T = 100.0, 400.0
    t = np.arange(-T / 2, T / 2, 1 / fs)
    f0 = 5.0
    w0 = 2 * np.pi * f0
    print("== N2: Gaussian envelope, carrier 5 Hz.  Closed form E = s sqrt(pi) erfc(w0 s);  W = 1/(2 pi s) so w0 s = f0/W")
    print(f"   {'W/f0':>6s} {'w0*s':>6s} {'E measured':>12s} {'E formula':>12s} {'E/formula':>10s}"
          f" {'E/||x||^2':>11s} {'2erfc/(1+e^-k^2)':>17s}")
    ks, rels, bnd = [], [], []
    for k in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5]:
        s = k / w0
        a = np.exp(-(t**2) / (2 * s**2))
        x = a * np.cos(w0 * t)
        q = a * np.sin(w0 * t)
        e, e2, res, rel = measures(x, q, fs)
        form = s * math.sqrt(math.pi) * math.erfc(k)
        b = 2 * math.erfc(k) / (1 + math.exp(-k * k))
        ks.append(k); rels.append(rel); bnd.append(b)
        print(f"   {1 / k:6.3f} {k:6.1f} {e:12.4e} {form:12.4e} {e / form:10.4f} {rel:11.4e} {b:17.4e}")
    return ks, rels, bnd


# =============================================================== N3
def n3_cosine_am():
    fs, T, f0, m = 100.0, 10.0, 20.0, 0.5
    t = np.arange(0, T, 1 / fs)
    print("== N3: x=(1+m cos 2 pi W t) cos 2 pi f0 t, f0=20, m=0.5; E/||x||^2 vs m^2/(1+m^2/2) for W>f0")
    print(f"   {'W (Hz)':>7s} {'W/f0':>6s} {'E/||x||^2':>12s} {'predicted':>11s}")
    Ws, vals = [], []
    for W in [2, 5, 10, 15, 19, 20, 21, 22, 25, 28]:
        a = 1 + m * np.cos(2 * np.pi * W * t)
        ph = 2 * np.pi * f0 * t
        x = a * np.cos(ph)
        e, e2, res, rel = measures(x, a * np.sin(ph), fs)
        pred = m**2 / (1 + m**2 / 2) if W > f0 else 0.0
        Ws.append(W); vals.append(rel)
        print(f"   {W:7.0f} {W / f0:6.2f} {rel:12.3e} {pred:11.4f}")
    return Ws, vals


# =============================================================== N4
def n4_fm():
    fs, T = 200.0, 20.0
    t = np.arange(0, T, 1 / fs)
    w0 = 2 * np.pi
    print("== N4: FM tone x=cos(w0 t + eps sin w0 t): E/||x||^2 = 4 sum_{n>=2} J_n(eps)^2 / (1 + J_2(2 eps)) (leading ~ eps^4/16)")
    print(f"   {'eps':>5s} {'measured':>12s} {'series':>13s} {'4 J_2^2':>12s} {'eps^4/16':>12s}")
    es, ms, ss = [], [], []
    for eps in [0.1, 0.2, 0.4, 0.8, 1.5, 3.0]:
        ph = w0 * t + eps * np.sin(w0 * t)
        x = np.cos(ph)
        e, e2, res, rel = measures(x, np.sin(ph), fs)
        ser = 4 * sum(bessel_j(n, eps) ** 2 for n in range(2, 60)) / (1 + bessel_j(2, 2 * eps))
        j2 = 4 * bessel_j(2, eps) ** 2
        es.append(eps); ms.append(rel); ss.append(ser)
        print(f"   {eps:5.1f} {rel:12.4e} {ser:13.4e} {j2:12.4e} {eps**4 / 16:12.4e}")
    print(f"   log-log slope of measured E/||x||^2 between eps=0.1 and 0.2: "
          f"{math.log(ms[1] / ms[0]) / math.log(2):.3f}")
    return es, ms, ss


# =============================================================== N5
def n5_pitfalls():
    fs, T = 100.0, 10.0
    t = np.arange(0, T, 1 / fs)
    print("== N5: pitfalls")
    # (a) sign-changing amplitude
    a = 1 + 1.5 * np.cos(2 * np.pi * 2 * t)
    ph = 2 * np.pi * 20 * t
    x = a * np.cos(ph)
    e, e2, res, rel = measures(x, a * np.sin(ph), fs)
    z = analytic_signal(x)
    print(f"   (a) a = 1 + 1.5 cos(2 pi 2 t) changes sign on {np.mean(a < 0):.1%} of samples: "
          f"E/||x||^2 = {rel:.2e}, max||z|-a| = {np.max(np.abs(np.abs(z) - a)):.3f}, max||z|-|a|| = {np.max(np.abs(np.abs(z) - np.abs(a))):.2e}")
    # (b) same x, different (a, phi) split
    f1 = 5.0
    x1 = np.cos(2 * np.pi * f1 * t)
    e, e2, res, rel = measures(x1, np.sin(2 * np.pi * f1 * t), fs)
    print(f"   (b) x = cos(2 pi 5 t), split A: a=1, phi=2 pi 5 t       -> E/||x||^2 = {rel:.2e}")
    a2 = 1.5
    q2 = np.sign(np.sin(2 * np.pi * f1 * t)) * np.sqrt(a2**2 - x1**2)
    e, e2, res, rel = measures(x1, q2, fs)
    print(f"       split B: a=1.5, phi=arccos(x/1.5) (same x, q=a sin phi) -> E/||x||^2 = {rel:.3f}, "
          f"2E_neg/||x||^2 = {e2 / (np.sum(x1**2) / fs):.3f}, identity residual {res:.1e}")
    # (c) DC offset in the quadrature function
    a3 = 1 + 0.5 * np.cos(2 * np.pi * 2 * t)
    ph3 = 2 * np.pi * 20 * t + 0.7
    x3 = a3 * np.cos(ph3)
    e, e2, res, rel = measures(x3, a3 * np.sin(ph3), fs)
    print(f"   (c) constant phase offset 0.7 rad: E/||x||^2 = {rel:.2e} (no effect: u_- still empty)")
    # (d) same x with the opposite phase sign: u = e^(-i w t) is entirely negative frequency
    e, e2, res, rel = measures(x1, np.sin(-2 * np.pi * f1 * t), fs)
    print(f"   (d) same x, phi = -2 pi 5 t (q = -sin): E/||x||^2 = {rel:.4f} (u has only negative frequencies)")


def figures(ks, rels, bnd, Ws, vals, es, ms, ss):
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), constrained_layout=True)
    ax[0].semilogy([1 / k for k in ks], rels, "o-", label="measured E/||x||^2")
    ax[0].semilogy([1 / k for k in ks], bnd, "r--", label="2 erfc(f0/W)/(1+exp(-(f0/W)^2))")
    ax[0].set_xlabel("W / f0   (envelope bandwidth over carrier)")
    ax[0].set_title("Gaussian envelope")
    ax[0].legend()
    ax[1].plot([w / 20 for w in Ws], vals, "o-")
    ax[1].set_xlabel("W / f0")
    ax[1].set_ylabel("E/||x||^2")
    ax[1].set_title("cosine envelope: a step at W = f0")
    fig.savefig(OUT / "nuttall_scaling.png", dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4), constrained_layout=True)
    ax.loglog(es, ms, "o-", label="measured")
    ax.loglog(es, ss, "r--", label="4 sum_{n>=2} J_n^2 / (1 + J_2(2 eps))")
    ee = np.array(es)
    ax.loglog(ee, ee**4 / 16, "k:", label="eps^4 / 16")
    ax.set_xlabel("eps (FM depth)")
    ax.set_ylabel("E/||x||^2")
    ax.legend()
    ax.set_title("FM tone: error energy grows like eps^4")
    fig.savefig(OUT / "nuttall_fm.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    n1_identity()
    ks, rels, bnd = n2_gaussian()
    Ws, vals = n3_cosine_am()
    es, ms, ss = n4_fm()
    n5_pitfalls()
    figures(ks, rels, bnd, Ws, vals, es, ms, ss)
    print("figures ->", OUT)
