"""Numerical experiments for docs/bedrosian.md and docs/bedrosian.zh-TW.md.

Run:  python docs/demo_bedrosian.py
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

from hht import analytic_signal, hilbert, instantaneous_frequency  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)


def bessel_j(n: int, x: float, m: int = 20000) -> float:
    """J_n(x) = (1/pi) * integral_0^pi cos(n tau - x sin tau) d tau (trapezoid, periodic)."""
    tau = np.linspace(0.0, np.pi, m + 1)
    f = np.cos(n * tau - x * np.sin(tau))
    return float((f[:-1].sum() + f[1:].sum()) * 0.5 * (np.pi / m) / np.pi)


# =============================================================== B1
def b1_cosine_envelope():
    fs, T, f0, m = 100.0, 10.0, 20.0, 0.5
    t = np.arange(0, T, 1 / fs)
    Ws = [2, 5, 10, 15, 19, 20, 21, 22, 25, 28]
    print("== B1: x=(1+m cos 2 pi W t) cos 2 pi f0 t, f0=20, m=0.5; error = max|H[x] - a sin|")
    print("   (W>30 is omitted: f0+W would exceed the Nyquist frequency 50 and alias)")
    print(f"   {'W (Hz)':>7s} {'measured':>10s} {'predicted':>10s}")
    rows = []
    for W in Ws:
        a = 1 + m * np.cos(2 * np.pi * W * t)
        x = a * np.cos(2 * np.pi * f0 * t)
        err = np.max(np.abs(hilbert(x) - a * np.sin(2 * np.pi * f0 * t)))
        pred = m if W > f0 else 0.0
        rows.append((W, err, pred))
        print(f"   {W:7.0f} {err:10.3e} {pred:10.3e}")

    # spectra figure
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), constrained_layout=True, sharey=True)
    fr = np.fft.rfftfreq(t.size, 1 / fs)
    for a_, W, ttl in [(ax[0], 10, "W = 10 Hz < f0: no overlap -> exact"),
                       (ax[1], 28, "W = 28 Hz > f0: lower sideband crosses 0 -> error")]:
        env = 1 + m * np.cos(2 * np.pi * W * t)
        x = env * np.cos(2 * np.pi * f0 * t)
        X = np.abs(np.fft.rfft(x)) / t.size * 2
        a_.vlines(fr, 0, X, lw=1)
        a_.set_xlim(-2, 50)
        a_.axvline(0, color="r", lw=1)
        a_.set_title(ttl, fontsize=9)
        a_.set_xlabel("frequency (Hz)  [spectrum of x]")
        for sb in (f0 - W, f0, f0 + W):
            a_.annotate(f"{abs(sb):g}", (abs(sb), 0.02), ha="center", fontsize=8, color="C3" if sb < 0 else "k")
    ax[0].set_ylabel("|X(f)|")
    fig.savefig(OUT / "bedrosian_spectra.png", dpi=130)
    plt.close(fig)
    return rows


# =============================================================== B2
def b2_product_form():
    rng = np.random.default_rng(2)
    fs, n = 200.0, 4000
    t = np.arange(n) / fs
    f0 = 30.0
    g = np.cos(2 * np.pi * f0 * t)
    white = rng.standard_normal(n)
    Wf = np.fft.rfft(white)
    fr = np.fft.rfftfreq(n, 1 / fs)
    print("== B2: product form H[f g] = f H[g], f = band-limited noise (cutoff B), g = cos 2 pi 30 t")
    print(f"   {'B (Hz)':>7s} {'rms err / rms(f g)':>20s}")
    for B in [5, 15, 25, 29, 31, 40]:
        F = Wf.copy(); F[fr > B] = 0
        f = np.fft.irfft(F, n)
        f /= np.std(f)
        lhs = hilbert(f * g)
        rhs = f * np.sin(2 * np.pi * f0 * t)
        e = np.sqrt(np.mean((lhs - rhs) ** 2)) / np.sqrt(np.mean((f * g) ** 2))
        print(f"   {B:7.0f} {e:20.3e}")


# =============================================================== B3
def b3_gaussian_envelope():
    fs, T = 200.0, 40.0
    t = np.arange(-T / 2, T / 2, 1 / fs)
    f0 = 5.0
    w0 = 2 * np.pi * f0
    print("== B3: Gaussian envelope a=exp(-t^2/(2 s^2)), carrier 5 Hz; error vs bound erfc(w0 s / sqrt 2)")
    print(f"   {'w0*s':>6s} {'measured':>11s} {'bound erfc':>11s} {'ratio':>7s}")
    xs, meas, bnd = [], [], []
    for k in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5]:
        s = k / w0
        a = np.exp(-(t**2) / (2 * s**2))
        x = a * np.cos(w0 * t)
        err = np.max(np.abs(hilbert(x) - a * np.sin(w0 * t)))
        b = math.erfc(k / math.sqrt(2))
        xs.append(k); meas.append(err); bnd.append(b)
        print(f"   {k:6.1f} {err:11.3e} {b:11.3e} {err / b:7.3f}")
    fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    ax.semilogy(xs, meas, "o-", label="measured max |H[x] - a sin|")
    ax.semilogy(xs, bnd, "r--", label="bound erfc(w0 s / sqrt 2)")
    ax.set_xlabel("w0 * s  (carrier angular frequency x envelope width)")
    ax.set_ylabel("error")
    ax.legend()
    ax.set_title("Gaussian envelope: error decays like the spectral tail above w0")
    fig.savefig(OUT / "bedrosian_gaussian.png", dpi=130)
    plt.close(fig)


# =============================================================== B4
def b4_fm_exact_series():
    fs, T = 200.0, 20.0
    t = np.arange(0, T, 1 / fs)  # f0 = 1 Hz -> integer cycles
    w0 = 2 * np.pi * 1.0
    print("== B4: x=cos(w0 t + eps sin w0 t); error(t) = -2 sum_{n<=-2} J_n(eps) sin((1+n) w0 t)")
    print(f"   {'eps':>5s} {'measured max':>13s} {'series max':>11s} {'2 J2(eps)':>10s}"
          f" {'IF err meas (Hz)':>17s} {'IF err pred (Hz)':>17s}")
    store = {}
    for eps in [0.1, 0.2, 0.4, 0.8, 1.5]:
        phi = w0 * t + eps * np.sin(w0 * t)
        x = np.cos(phi)
        err = hilbert(x) - np.sin(phi)
        series = np.zeros_like(t)
        for n in range(-2, -40, -1):
            series += -2 * bessel_j(n, eps) * np.sin((1 + n) * w0 * t)
        core = slice(400, -400)
        # predicted IF error: delta_theta = err*cos(phi); f_err = d/dt(delta_theta)/(2 pi)
        dth = err * np.cos(phi)
        f_pred = np.gradient(dth, 1 / fs) / (2 * np.pi)
        f_meas = instantaneous_frequency(x, fs).frequency - (1 + eps * np.cos(w0 * t))
        print(f"   {eps:5.1f} {np.max(np.abs(err[core])):13.5f} {np.max(np.abs(series[core])):11.5f}"
              f" {2 * abs(bessel_j(2, eps)):10.5f} {np.max(np.abs(f_meas[core])):17.4f}"
              f" {np.max(np.abs(f_pred[core])):17.4f}")
        store[eps] = (t, err, series)
    print(f"   max |measured error - series| (eps=0.8) = "
          f"{np.max(np.abs(store[0.8][1] - store[0.8][2])[400:-400]):.2e}")
    fig, ax = plt.subplots(figsize=(9, 3.8), constrained_layout=True)
    t_, err, series = store[0.8]
    ax.plot(t_, err, lw=2, color="0.7", label="measured  H[x] - sin(phi)")
    ax.plot(t_, series, "r--", lw=1, label="series  -2 sum J_n sin((1+n) w0 t)")
    ax.set_xlim(4, 9)
    ax.set_xlabel("time (s)")
    ax.set_title("FM tone, eps = 0.8: the Bedrosian error is exactly the folded sidebands")
    ax.legend()
    fig.savefig(OUT / "bedrosian_fm.png", dpi=130)
    plt.close(fig)


# =============================================================== B5
def b5_analyticity_proof_check():
    """Numerical check of the analytic-signal proof: u = a e^{i phi} has no negative
    frequencies exactly when the spectral condition holds."""
    fs, T, f0 = 100.0, 10.0, 20.0
    t = np.arange(0, T, 1 / fs)
    print("== B5: u = a e^{i 2 pi f0 t}, a = 1 + 0.5 cos(2 pi W t): energy at negative frequency")
    for W in [10, 19, 20, 25]:
        u = (1 + 0.5 * np.cos(2 * np.pi * W * t)) * np.exp(2j * np.pi * f0 * t)
        U = np.fft.fft(u)
        fr = np.fft.fftfreq(t.size, 1 / fs)
        neg = np.sum(np.abs(U[fr < -1e-9]) ** 2) / np.sum(np.abs(U) ** 2)
        print(f"   W={W:3d}: fraction of |U|^2 at negative frequency = {neg:.3e}")


if __name__ == "__main__":
    b1_cosine_envelope()
    b2_product_form()
    b3_gaussian_envelope()
    b4_fm_exact_series()
    b5_analyticity_proof_check()
    print("figures ->", OUT)
