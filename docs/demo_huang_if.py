"""Numerical experiments for docs/huang_instantaneous_frequency.md (and .zh-TW.md).

Implements, with small NumPy functions, the instantaneous-frequency methods
described in N. E. Huang et al., "On instantaneous frequency", Adv. Adapt. Data
Anal. 1(2), 177-229 (2009):

    empirical AM/FM decomposition (repeated spline normalisation),
    normalized Hilbert transform (NHT), direct quadrature (DQ),
    generalized zero-crossing (GZC), Teager energy operator (TEO),

and compares them with hht.instantaneous_frequency (the plain analytic-signal
method, called "HT" below).  Nothing in src/ is modified.

Run:  python docs/demo_huang_if.py
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from hht import analytic_signal, emd, find_extrema, instantaneous_frequency, natural_cubic_spline  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------- helpers
def median3(v: np.ndarray) -> np.ndarray:
    """Three-point running median (end points kept)."""
    w = np.stack([v[:-2], v[1:-1], v[2:]])
    out = v.copy()
    out[1:-1] = np.median(w, axis=0)
    return out


def trim(v: np.ndarray, k: int) -> np.ndarray:
    return v[k:-k] if k > 0 else v


# ------------------------------------------------- empirical AM/FM (Sec. 3.1)
def spline_envelope(y: np.ndarray) -> np.ndarray:
    """Cubic-spline envelope through the local maxima of |y|.

    The two end knots take the larger of the end sample and the nearest maximum
    (an implementation choice; the paper does not specify end handling).
    """
    t = np.arange(y.size, dtype=float)
    a = np.abs(y)
    mx, _ = find_extrema(a)
    if mx.size < 2:
        return np.full(y.size, a.max())
    knots = np.concatenate(([0], mx, [y.size - 1])).astype(float)
    v0 = max(a[0], a[mx[0]])  # end knot: the end sample itself or the nearest maximum, whichever is larger
    v1 = max(a[-1], a[mx[-1]])
    vals = np.concatenate(([v0], a[mx], [v1]))
    return natural_cubic_spline(knots, vals, t)


def upsample(x: np.ndarray, up: int) -> np.ndarray:
    """Cubic-spline upsampling by an integer factor (the paper's suggestion for sparse data)."""
    if up == 1:
        return x
    return natural_cubic_spline(np.arange(x.size, dtype=float), x, np.arange((x.size - 1) * up + 1) / up)


def empirical_am_fm(x: np.ndarray, tol: float = 1e-6, max_iter: int = 50):
    """Repeated normalisation y_n = y_{n-1} / e_n until max|y_n| <= 1 + tol.

    Returns (F, A, n_iter): F is the unit-amplitude carrier, A = x / F is built
    as the product of the envelopes e_1 e_2 ... e_n (paper Eq. 32).
    """
    y = np.asarray(x, dtype=float).copy()
    A = np.ones_like(y)
    floor = 1e-6 * np.abs(y).max()
    n = 0
    while n < max_iter:
        e = np.maximum(spline_envelope(y), floor)
        y = y / e
        A = A * e
        n += 1
        if np.abs(y).max() <= 1.0 + tol:
            break
    return y, A, n


# ---------------------------------------------------- NHT (Sec. 3.3)
def nht(x: np.ndarray, fs: float, up: int = 1):
    """Normalized Hilbert transform: analytic signal of the empirical carrier F.

    up > 1 normalises a cubic-spline upsampled copy and returns the results on
    the original grid.
    """
    F, A, n = empirical_am_fm(upsample(x, up))
    z = analytic_signal(F)
    f = np.gradient(np.unwrap(np.angle(z))) * fs * up / (2 * np.pi)
    return f[::up], A[::up], z[::up], n


# ---------------------------------------------------- DQ (Sec. 3.2)
def segment_sign(F: np.ndarray) -> np.ndarray:
    """sign of sin(phi) for F = cos(phi): +1 after a maximum of F (F falling) until
    the next minimum, -1 after a minimum until the next maximum."""
    mx, mn = find_extrema(F)
    s = np.empty(F.size)
    d = np.diff(F)
    first = np.sort(np.concatenate((mx, mn)))
    start = 0 if first.size == 0 else first[0]
    s[: start + 1] = 1.0 if (d[0] < 0) else -1.0
    cur = s[0]
    marks = {int(i): (1.0 if i in set(mx.tolist()) else -1.0) for i in first}
    for i in range(start + 1, F.size):
        if (i - 1) in marks:
            cur = marks[i - 1]
        s[i] = cur
    return s


def direct_quadrature(x: np.ndarray, fs: float, median: bool = True, use_arccos: bool = False, up: int = 1):
    """Direct quadrature: sin(phi) = sqrt(1 - F^2), phase by four-quadrant arctan,
    unwrap, differentiate, optional three-point median filter (applied on the
    original grid).  up > 1 works on a cubic-spline upsampled copy."""
    F, A, n = empirical_am_fm(upsample(x, up))
    Fc = np.clip(F, -1.0, 1.0)
    q = np.sqrt(1.0 - Fc**2)
    if use_arccos:
        phase = np.unwrap(np.arccos(Fc))  # lies in [0, pi]: no quadrant information
    else:
        phase = np.unwrap(np.arctan2(segment_sign(F) * q, Fc))
    f = (np.gradient(phase) * fs * up / (2 * np.pi))[::up]
    if median:
        f = median3(f)
    return f, A[::up], F[::up], (segment_sign(F) * q)[::up], n


# ---------------------------------------------------- TEO (Sec. 3.4)
def teager_if(x: np.ndarray, fs: float):
    """Continuous-form energy operator psi(x) = x'^2 - x x'' with central differences.

    omega = sqrt(psi(x') / psi(x)),  a = psi(x) / sqrt(psi(x')).
    Samples where the ratio is not positive are returned as 0.
    """
    dt = 1.0 / fs
    d1 = np.gradient(x, dt)

    def psi(u):
        du = np.gradient(u, dt)
        ddu = np.gradient(du, dt)
        return du**2 - u * ddu

    px, pdx = psi(x), psi(d1)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where((px > 0) & (pdx >= 0), pdx / px, 0.0)
        w = np.sqrt(ratio)
        a = np.where((px > 0) & (pdx > 0), px / np.sqrt(pdx), 0.0)
    return w / (2 * np.pi), a


# ---------------------------------------------------- GZC (Sec. 3.5)
def _crossings(x: np.ndarray):
    """Sub-sample zero-crossing positions (index units) split into up and down."""
    s = np.sign(x)
    # treat exact zeros as positive to avoid double counting
    s[s == 0] = 1
    idx = np.nonzero(s[:-1] != s[1:])[0]
    pos = idx + x[idx] / (x[idx] - x[idx + 1])
    up = pos[x[idx + 1] > 0]
    down = pos[x[idx + 1] < 0]
    return up, down


def _vertex(x: np.ndarray, i: np.ndarray) -> np.ndarray:
    """Parabolic refinement of extremum positions at integer indices i."""
    a, b, c = x[i - 1], x[i], x[i + 1]
    den = a - 2 * b + c
    off = np.where(den != 0, 0.5 * (a - c) / den, 0.0)
    return i + off


def gzc(x: np.ndarray, fs: float) -> np.ndarray:
    """Generalized zero-crossing mean frequency.

    Critical points: up crossings (u), down crossings (d), maxima (M), minima (m).
      full periods  T4: u->u, d->d, M->M, m->m   (4 classes, weight 1)
      half periods  T2: zero-crossing -> next zero-crossing of opposite kind (u<->d),
                        extremum -> next extremum of opposite kind (M<->m)   (2 classes, weight 2)
      quarter period T1: consecutive critical points of mixed kind
                        (zero-crossing <-> extremum)                       (1 class, weight 4)
    Each class value is converted to a full period and held constant on its
    interval; the frequency is the weighted mean 1/12 * (4/T1' + 2 sum 1/T2j' + sum 1/T4j'),
    renormalised by the weight actually available at each sample.
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    up, down = _crossings(x)
    mx, mn = find_extrema(x)
    M = _vertex(x, mx) if mx.size else np.empty(0)
    m = _vertex(x, mn) if mn.size else np.empty(0)
    t = np.arange(n, dtype=float)
    num = np.zeros(n)
    den = np.zeros(n)

    def hold(p0, p1, mult, weight):
        # p0[i] -> p1[i] intervals, multiplied by mult to give a full period
        for a, b in zip(p0, p1):
            if b <= a:
                continue
            sel = (t >= a) & (t < b)
            num[sel] += weight / (mult * (b - a))
            den[sel] += weight

    def consecutive(p):
        return p[:-1], p[1:]

    for p in (up, down, M, m):  # four full-period classes
        if p.size > 1:
            hold(*consecutive(p), 1.0, 1.0)
    # two half-period classes
    zc = np.sort(np.concatenate((up, down)))
    ex = np.sort(np.concatenate((M, m)))
    for p in (zc, ex):
        if p.size > 1:
            hold(*consecutive(p), 2.0, 2.0)
    # one quarter-period class
    crit = np.concatenate((zc, ex))
    kind = np.concatenate((np.zeros(zc.size), np.ones(ex.size)))
    order = np.argsort(crit)
    crit, kind = crit[order], kind[order]
    for i in range(crit.size - 1):
        if kind[i] != kind[i + 1]:
            hold(crit[i : i + 1], crit[i + 1 : i + 2], 4.0, 4.0)
    out = np.full(n, np.nan)
    ok = den > 0
    out[ok] = num[ok] / den[ok] * fs
    return out


# ---------------------------------------------------- error indices
def nht_error_index(z: np.ndarray) -> np.ndarray:
    """Paper Eq. (36): E(t) = (|z(t)| - 1)^2 for the analytic signal of the carrier."""
    return (np.abs(z) - 1.0) ** 2


def nuttall_energy(x: np.ndarray, xq: np.ndarray, fs: float) -> float:
    """Time-domain side of Nuttall's identity: integral (H[x] - x_q)^2 dt."""
    h = analytic_signal(x).imag
    return float(np.sum((h - xq) ** 2) / fs)


# ---------------------------------------------------- reporting
METHODS = ("HT", "NHT", "DQ", "GZC", "TEO", "NHT8", "DQ8")


def all_methods(x: np.ndarray, fs: float):
    out = {}
    out["HT"] = instantaneous_frequency(x, fs).frequency
    out["NHT"] = nht(x, fs)[0]
    out["DQ"] = direct_quadrature(x, fs)[0]
    out["GZC"] = gzc(x, fs)
    out["TEO"] = teager_if(x, fs)[0]
    out["NHT8"] = nht(x, fs, up=8)[0]
    out["DQ8"] = direct_quadrature(x, fs, up=8)[0]
    return out


def errors(f: np.ndarray, truth: np.ndarray, k: int):
    e = trim(f - truth, k)
    e = e[np.isfinite(e)]
    return float(np.sqrt(np.mean(e**2))), float(np.max(np.abs(e)))


def table(title: str, x, truth, fs: float, k: int):
    res = all_methods(x, fs)
    print(f"== {title}")
    print(f"   {'method':6s} {'rms err (Hz)':>13s} {'max err (Hz)':>13s} {'neg. samples':>13s}")
    rows = {}
    for name in METHODS:
        r, mx_ = errors(res[name], truth, k)
        neg = float(np.mean(trim(res[name], k) < 0))
        rows[name] = (r, mx_, neg)
        print(f"   {name:6s} {r:13.4f} {mx_:13.4f} {neg:13.3%}")
    return res, rows


def main() -> None:
    fs = 200.0
    T = 10.0
    t = np.arange(0, T, 1 / fs)
    k = int(0.5 * fs)  # trim 0.5 s at each end for the interior statistics
    f0, fa, fm = 10.3, 1.1, 0.7

    # ---------------------------------------------------------- H1 test signals
    print("== H1: synthetic test signals (fs = 200 Hz, T = 10 s, interior = drop 0.5 s each end)")
    sigs = {}
    # AM
    a = 1 + 0.5 * np.cos(2 * np.pi * fa * t)
    sigs["AM"] = (a * np.cos(2 * np.pi * f0 * t), np.full_like(t, f0))
    # FM
    beta = 3.0
    ph = 2 * np.pi * f0 * t + beta * np.sin(2 * np.pi * fm * t)
    tf = f0 + beta * fm * np.cos(2 * np.pi * fm * t)
    sigs["FM"] = (np.cos(ph), tf)
    # AM-FM
    sigs["AM-FM"] = (a * np.cos(ph), tf)
    # intrawave modulation (nonlinear waveform): cos(phi + 0.5 sin phi), phi = 2 pi 5 t
    phi5 = 2 * np.pi * 5.0 * t
    sigs["intrawave"] = (np.cos(phi5 + 0.5 * np.sin(phi5)), 5.0 * (1 + 0.5 * np.cos(phi5)))

    summary = {}
    results = {}
    for name, (x, tr) in sigs.items():
        results[name], summary[name] = table(name, x, tr, fs, k)

    # noisy AM-FM
    rng = np.random.default_rng(0)
    for sig in (0.01, 0.05):
        x, tr = sigs["AM-FM"]
        xn = x + sig * rng.standard_normal(x.size)
        nm = f"AM-FM + white noise, sigma = {sig}"
        results[nm], summary[nm] = table(nm, xn, tr, fs, k)

    # ---------------------------------------------------------- H2 normalisation
    print("== H2: empirical AM/FM normalisation: max|y_n| after n passes, and passes needed for max|y| <= 1 + 1e-6")
    print(f"   {'signal':10s} {'max|y1|':>9s} {'max|y2|':>9s} {'max|y3|':>9s} {'max|y4|':>9s} {'passes':>7s} {'AM err rms':>11s}")
    h2 = {"tone": (np.cos(2 * np.pi * f0 * t), np.ones_like(t)), "AM": (sigs["AM"][0], a),
          "AM-FM": (sigs["AM-FM"][0], a), "intrawave": (sigs["intrawave"][0], np.ones_like(t))}
    for name, (x, true_a) in h2.items():
        F, A, n_it = empirical_am_fm(x)
        ys = []
        y = x.copy()
        for _ in range(4):
            y = y / np.maximum(spline_envelope(y), 1e-12)
            ys.append(np.abs(y).max())
        rmsA = float(np.sqrt(np.mean(trim(A - true_a, k) ** 2)))
        print(f"   {name:10s} {ys[0]:9.4f} {ys[1]:9.4f} {ys[2]:9.4f} {ys[3]:9.4f} {n_it:7d} {rmsA:11.4f}")
    # envelope: spline (empirical) vs |analytic| for the AM-FM signal
    x = sigs["AM-FM"][0]
    F, A, n_it = empirical_am_fm(x)
    za = np.abs(analytic_signal(x))
    print(f"   AM-FM envelope error vs true a(t), interior rms: empirical {np.sqrt(np.mean(trim(A-a,k)**2)):.4f}, "
          f"|analytic| {np.sqrt(np.mean(trim(za-a,k)**2)):.4f}")
    print(f"   roughness (rms of 2nd difference): empirical {np.sqrt(np.mean(np.diff(trim(A,k),2)**2)):.2e}, "
          f"|analytic| {np.sqrt(np.mean(np.diff(trim(za,k),2)**2)):.2e}, true {np.sqrt(np.mean(np.diff(trim(a,k),2)**2)):.2e}")

    xi = sigs["intrawave"][0]
    Fi, Ai, _ = empirical_am_fm(xi)
    zi = np.abs(analytic_signal(xi))
    print(f"   intrawave signal (true amplitude 1): empirical A: rms dev {np.sqrt(np.mean(trim(Ai-1,k)**2)):.4f}, "
          f"|analytic|: rms dev {np.sqrt(np.mean(trim(zi-1,k)**2)):.4f}, peak-to-peak {np.ptp(trim(zi,k)):.4f}")

    # ---------------------------------------------------------- H3 Nuttall / NHT error index
    nut_chk = []
    print("== H3: error indices (interior)")
    print(f"   {'signal':10s} {'mean E_NHT':>11s} {'max E_NHT':>10s} {'Nuttall E/energy (DQ quad.)':>28s} {'true quad. E/energy':>20s}")
    for name in ("AM", "FM", "AM-FM", "intrawave"):
        x, tr = sigs[name]
        f_, A_, z_, n_ = nht(x, fs)
        E = trim(nht_error_index(z_), k)
        f_d, A_d, F_d, q_d, _ = direct_quadrature(x, fs)
        e_dq = nuttall_energy(x, A_d * q_d, fs) / (np.sum(x**2) / fs)
        # true quadrature from true amplitude/phase where known
        if name == "AM":
            xq = a * np.sin(2 * np.pi * f0 * t)
        elif name == "FM":
            xq = np.sin(ph)
        elif name == "AM-FM":
            xq = a * np.sin(ph)
        else:
            xq = np.sin(phi5 + 0.5 * np.sin(phi5))
        e_true = nuttall_energy(x, xq, fs) / (np.sum(x**2) / fs)
        Z = np.fft.fft(x + 1j * xq)
        negE = 2 * np.sum(np.abs(Z[np.fft.fftfreq(x.size) < 0]) ** 2) / x.size / fs / (np.sum(x**2) / fs)
        nut_chk.append((name, e_true, negE))
        print(f"   {name:10s} {E.mean():11.2e} {E.max():10.2e} {e_dq:28.3e} {e_true:20.3e}")

    print("   Nuttall identity, E = 2 x energy of the negative-frequency part of x + i x_q (both normalised by the energy of x):")
    for nm_, e1, e2 in nut_chk:
        print(f"      {nm_:10s} E/energy = {e1:.4e}, 2 x neg-freq energy = {e2:.4e}")

    # ---------------------------------------------------------- H4 two-component sum
    print("== H4: two-component sum x = cos(2 pi 4 t) + 0.5 cos(2 pi 16.3 t) (fs = 200 Hz)")
    x2 = np.cos(2 * np.pi * 4 * t) + 0.5 * np.cos(2 * np.pi * 16.3 * t)
    res2, _ = table("two-component, methods applied to the raw sum (truth taken as 4 Hz, the larger component)",
                    x2, np.full_like(t, 4.0), fs, k)
    # mean of HT IF vs amplitude weighted mean
    print(f"   HT mean IF on the raw sum: {np.mean(trim(res2['HT'], k)):.3f} Hz")
    dec = emd(x2, max_imfs=2)
    print(f"   EMD IMFs: {dec.imfs.shape[0]}, sifts {dec.n_sifts}")
    for i, f_true in enumerate((16.3, 4.0)):
        xi = dec.imfs[i]
        resi = all_methods(xi, fs)
        print(f"   IMF{i + 1} (truth {f_true} Hz)")
        for name in METHODS:
            r, mx_ = errors(resi[name], np.full_like(t, f_true), k)
            print(f"      {name:4s} rms {r:.4f}  max {mx_:.4f}")

    # ---------------------------------------------------------- H5 beating pair (Eq. 43-44)
    print("== H5: beating pair cos(2 pi 9 t) + cos(2 pi 11 t) = 2 cos(2 pi 10 t) cos(2 pi 1 t)")
    tb = np.arange(0, 10, 1 / fs)
    xb = np.cos(2 * np.pi * 9 * tb) + np.cos(2 * np.pi * 11 * tb)
    Fb, Ab, nb = empirical_am_fm(xb)
    print(f"   normalisation iterations: {nb}")
    fb = np.gradient(np.unwrap(np.angle(analytic_signal(Fb)))) * fs / (2 * np.pi)
    kk = int(0.5 * fs)
    fb_i = trim(fb, kk)
    print(f"   carrier F: IF mean {fb_i.mean():.4f} Hz, median {np.median(fb_i):.4f} Hz, std {fb_i.std():.4f} Hz")
    print(f"   samples of F's IF farther than 1 Hz from 10 Hz: {int(np.sum(np.abs(fb_i - 10) > 1))} of {fb_i.size}")
    env_true = np.abs(2 * np.cos(2 * np.pi * 1 * tb))
    print(f"   empirical AM vs |2 cos(2 pi t)| interior rms err {np.sqrt(np.mean(trim(Ab - env_true, kk) ** 2)):.4f}")
    # envelope frequency: count maxima of A
    mxA, _ = find_extrema(Ab)
    pk = tb[mxA]
    print(f"   maxima of the empirical AM: {mxA.size}, mean spacing {np.mean(np.diff(pk)):.4f} s -> {1/np.mean(np.diff(pk)):.3f} Hz (rectified cosine peaks twice per period of 1 s -> expect 2 Hz)")
    fh = instantaneous_frequency(xb, fs).frequency
    print(f"   plain HT on the raw sum: IF min {trim(fh,kk).min():.2f}, max {trim(fh,kk).max():.2f} Hz, negative fraction {np.mean(trim(fh,kk)<0):.3%}")

    # ---------------------------------------------------------- H6 Eq. (21)-(23)
    print("== H6: x = a + cos(alpha t): analytic-signal IF vs the closed form")
    al = 2 * np.pi * 1.0
    fs6 = 200.0
    t6 = np.arange(0, 20, 1 / fs6)  # whole number of periods -> no leakage
    for a6 in (0.0, 0.3, 0.5, 0.9, 1.5):
        x6 = a6 + np.cos(al * t6)
        # FFT analytic signal of a signal with DC: H[const] = 0, z = a + e^{i alpha t}
        r6 = instantaneous_frequency(x6, fs6)
        w_cos = al * (1 + a6 * np.cos(al * t6)) / (1 + 2 * a6 * np.cos(al * t6) + a6**2)
        w_sin = al * (1 + a6 * np.sin(al * t6)) / (1 + 2 * a6 * np.cos(al * t6) + a6**2)
        i = slice(100, -100)
        e_cos = np.max(np.abs(r6.frequency[i] * 2 * np.pi - w_cos[i]))
        e_sin = np.max(np.abs(r6.frequency[i] * 2 * np.pi - w_sin[i]))
        print(f"   a={a6:3.1f}: IF(rad/s) min {r6.frequency[i].min()*2*np.pi:8.4f} max {r6.frequency[i].max()*2*np.pi:8.4f}"
              f" mean {np.mean(r6.frequency[i])*2*np.pi:7.4f}, negative {np.mean(r6.frequency[i] < 0):6.2%}"
              f" | max|measured - alpha(1+a cos)/(..)| = {e_cos:.2e} | with sin in numerator = {e_sin:.2e}")

    print("   closed-form extremes of alpha(1 + a cos)/(1 + 2 a cos + a^2): alpha/(1+a) at cos = +1 and alpha/(1-a) at cos = -1")
    for a6 in (0.3, 0.5, 0.9, 1.5):
        frac = 1.0 - np.arccos(-1.0 / a6) / np.pi if a6 > 1 else 0.0
        print(f"   a={a6:3.1f}: alpha/(1+a) = {al/(1+a6):8.4f}, alpha/(1-a) = {al/(1-a6):9.4f}, predicted negative fraction {frac:6.2%}")

    # ---------------------------------------------------------- H7 Duffing chirp (Eq. 42)
    print("== H7: damped chirp Duffing model, paper Eq. (42), t = 0..1024, fs = 1")
    td = np.arange(0, 1025, 1.0)
    inner = np.pi / 64 * (td**2 / 512 + 32)
    inner2 = np.pi / 32 * (td**2 / 512 + 32)
    xd = np.exp(-td / 256) * np.cos(inner + 0.3 * np.sin(inner2))
    dphi = np.pi / 64 * (2 * td / 512) + 0.3 * np.cos(inner2) * np.pi / 32 * (2 * td / 512)
    fd_true = dphi / (2 * np.pi)
    ad_true = np.exp(-td / 256)
    kd = 50
    res_d, sum_d = table("Duffing (interior = drop 50 samples each end)", xd, fd_true, 1.0, kd)
    res_all = {n: errors(res_d[n], fd_true, 0) for n in METHODS}
    print("   whole range (no trimming): " + ", ".join(f"{n} rms {res_all[n][0]:.4f}" for n in METHODS))
    # amplitude comparisons
    Ft, At, nit = empirical_am_fm(xd)
    ht_amp = np.abs(analytic_signal(xd))
    teo_a = teager_if(xd, 1.0)[1]
    print(f"   iterations to normalise: {nit}")
    for nm, av in (("empirical (spline)", At), ("|analytic|", ht_amp), ("TEO", teo_a)):
        print(f"   amplitude {nm:20s}: interior rms err {np.sqrt(np.mean(trim(av-ad_true,kd)**2)):.4f}, max {np.max(np.abs(trim(av-ad_true,kd))):.4f}")
    # ratio and truth-quadrature check
    f_dq, A_dq, F_dq, q_dq, _ = direct_quadrature(xd, 1.0)
    q_true = np.sin(inner + 0.3 * np.sin(inner2))
    print(f"   DQ quadrature A*q vs truth A_true*sin(phi): interior rms {np.sqrt(np.mean(trim(A_dq*q_dq-ad_true*q_true,kd)**2)):.4f};")
    z_ht = analytic_signal(xd)
    print(f"   |analytic signal| / A_true: min {np.min(trim(np.abs(z_ht)/ad_true,kd)):.3f}, max {np.max(trim(np.abs(z_ht)/ad_true,kd)):.3f}  (whole range max {np.max(np.abs(z_ht)/ad_true):.3f})")
    # DQ with arccos vs arctan
    f_ac = direct_quadrature(xd, 1.0, use_arccos=True)[0]
    f_dq1 = direct_quadrature(xd, 1.0, median=False)[0]
    print("   arccos vs arctangent DQ: "
          f"arccos rms {errors(f_ac, fd_true, kd)[0]:.4f}, negative fraction {np.mean(trim(f_ac,kd)<0):.3%}; "
          f"arctan (no median) rms {errors(f_dq1, fd_true, kd)[0]:.4f}; arctan + median3 rms {errors(f_dq, fd_true, kd)[0]:.4f}")
    # GZC vs mean of truth
    g = gzc(xd, 1.0)
    # truth smoothed over about a cycle: compare with mean(truth) in sliding windows of 3 local periods
    print(f"   GZC: mean {np.nanmean(trim(g,kd)):.4f} Hz vs mean of true IF {np.mean(trim(fd_true,kd)):.4f} Hz")
    # std of intrawave modulation: detrended by 21-sample moving average
    def detr_std(v):
        vv = trim(v, kd)
        ker = np.ones(31) / 31
        tr_ = np.convolve(vv, ker, mode="same")
        return float(np.std((vv - tr_)[20:-20]))

    print("   intrawave detail (std of IF minus its 31-sample moving average, interior): "
          f"truth {detr_std(fd_true):.4f}, DQ {detr_std(f_dq):.4f}, NHT {detr_std(res_d['NHT']):.4f}, "
          f"GZC {detr_std(np.nan_to_num(g)):.4f}, HT {detr_std(res_d['HT']):.4f}, TEO {detr_std(res_d['TEO']):.4f}")
    mid = slice(850, 951)
    print("   window t=850..950 (rms error, Hz): " + ", ".join(f"{n} {np.sqrt(np.mean((res_d[n][mid]-fd_true[mid])**2)):.4f}" for n in METHODS))
    print(f"   HT negative samples over the whole range: {np.mean(res_d['HT'] < 0):.3%}; TEO zero samples: {np.mean(res_d['TEO'] == 0):.3%}")
    E_d = trim(nht_error_index(analytic_signal(Ft)), kd)
    print(f"   NHT error index: mean {E_d.mean():.3e}, max {E_d.max():.3e}")

    # ---------------------------------------------------------- H8 pure-tone sanity and TEO details
    print("== H8: pure tone cos(2 pi 10.3 t): sanity check of each method (interior)")
    xt = np.cos(2 * np.pi * 10.3 * t)
    rt = all_methods(xt, fs)
    for n in METHODS:
        r, m_ = errors(rt[n], np.full_like(t, 10.3), k)
        print(f"   {n:4s} rms {r:.2e} max {m_:.2e}")

    # ---------------------------------------------------------- exercise data
    print("== E2: arccos versus arctangent on the AM-FM test signal (fs = 200)")
    x, tr = sigs["AM-FM"]
    fa_ = direct_quadrature(x, fs, use_arccos=True)[0]
    fb_ = direct_quadrature(x, fs, median=False)[0]
    fc_ = direct_quadrature(x, fs)[0]
    print(f"   arccos:  rms {errors(fa_, tr, k)[0]:.4f}, negative samples {np.mean(trim(fa_,k)<0):.2%}")
    print(f"   arctan:  rms {errors(fb_, tr, k)[0]:.4f}; with median3: rms {errors(fc_, tr, k)[0]:.4f}")
    print("   DQ rms error versus samples per cycle (pure FM, fs varied, carrier 10.3 Hz):")
    for fs_ in (400.0, 200.0, 100.0, 60.0, 40.0):
        tt = np.arange(0, 10, 1 / fs_)
        phs = 2 * np.pi * f0 * tt + beta * np.sin(2 * np.pi * fm * tt)
        trs = f0 + beta * fm * np.cos(2 * np.pi * fm * tt)
        xs = np.cos(phs)
        kk2 = int(0.5 * fs_)
        ra = errors(direct_quadrature(xs, fs_, median=False)[0], trs, kk2)[0]
        rb = errors(direct_quadrature(xs, fs_)[0], trs, kk2)[0]
        rn = errors(nht(xs, fs_)[0], trs, kk2)[0]
        r8 = errors(direct_quadrature(xs, fs_, up=8)[0], trs, kk2)[0]
        print(f"      fs {fs_:5.0f} ({fs_/f0:5.1f} samples/cycle): DQ raw {ra:.4f}  DQ+median {rb:.4f}  DQ+median, 8x spline upsampling {r8:.4f}  NHT {rn:.4f}")

    print("== E3: TEO on tones and on an exponentially decaying tone")
    for fs_ in (200.0, 50.0, 20.0):
        tt = np.arange(0, 10, 1 / fs_)
        xs = np.cos(2 * np.pi * 3.0 * tt)
        w, aa = teager_if(xs, fs_)
        kk2 = int(0.5 * fs_)
        pred = np.sin(2 * np.pi * 3.0 / fs_) * fs_ / (2 * np.pi)
        print(f"   tone 3 Hz fs={fs_:5.0f}: IF mean {np.mean(trim(w,kk2)):.5f} Hz (prediction sin(w dt)/(2 pi dt) = {pred:.5f}), amplitude mean {np.mean(trim(aa,kk2)):.5f}")
    tt = np.arange(0, 10, 1 / fs)
    xs = np.exp(-0.5 * tt) * np.cos(2 * np.pi * 3.0 * tt)
    w, aa = teager_if(xs, fs)
    print(f"   decaying tone exp(-0.5t)cos(2 pi 3t): IF mean {np.mean(trim(w,k)):.4f} Hz (truth 3), amplitude rel. err mean {np.mean(trim(aa/np.exp(-0.5*tt)-1,k)):.4f}")
    print(f"   continuous-time value for the damped tone: sqrt(omega^2 + gamma^2)/(2 pi) = {np.sqrt((2*np.pi*3.0)**2 + 0.5**2)/(2*np.pi):.5f} Hz; "
          f"discretisation bias of a 3 Hz tone at fs=200: {np.sin(2*np.pi*3.0/200)*200/(2*np.pi) - 3.0:+.5f} Hz")
    for fs_ in (200.0, 2000.0):
        tt2 = np.arange(0, 10, 1 / fs_)
        xs2 = (1 + 0.5 * np.cos(2 * np.pi * 1 * tt2)) * np.cos(2 * np.pi * 10 * tt2)
        w2, _ = teager_if(xs2, fs_)
        kk2 = int(0.5 * fs_)
        print(f"   AM 1 Hz m=0.5 on 10 Hz, fs={fs_:5.0f}: TEO IF min {trim(w2,kk2).min():.4f} max {trim(w2,kk2).max():.4f} mean {trim(w2,kk2).mean():.4f} Hz, rms error {np.sqrt(np.mean((trim(w2,kk2)-10)**2)):.4f}")
    xs = (1 + 0.5 * np.cos(2 * np.pi * 1 * tt)) * np.cos(2 * np.pi * 10 * tt)
    w, aa = teager_if(xs, fs)
    print(f"   AM 1 Hz m=0.5 on 10 Hz: IF min {trim(w,k).min():.3f} max {trim(w,k).max():.3f} Hz (truth 10); rms {np.sqrt(np.mean((trim(w,k)-10)**2)):.4f}")
    xs = (1 + 0.5 * np.cos(2 * np.pi * 1 * tt)) * np.cos(2 * np.pi * 10 * tt)
    print(f"   analytic-signal IF on the same AM signal: rms {np.sqrt(np.mean((trim(instantaneous_frequency(xs, fs).frequency,k)-10)**2)):.2e}")

    print("== E4: GZC versus DQ on the intrawave signal cos(phi + 0.5 sin phi), phi = 2 pi 5 t")
    x, tr = sigs["intrawave"]
    g = gzc(x, fs)
    fq = direct_quadrature(x, fs)[0]
    print(f"   true IF range {tr.min():.3f}..{tr.max():.3f} (mean {tr.mean():.4f}); GZC range {np.nanmin(trim(g,k)):.3f}..{np.nanmax(trim(g,k)):.3f} (mean {np.nanmean(trim(g,k)):.4f}); "
          f"DQ range {trim(fq,k).min():.3f}..{trim(fq,k).max():.3f} (mean {trim(fq,k).mean():.4f})")
    print(f"   std about mean: truth {trim(tr,k).std():.4f}, GZC {np.nanstd(trim(g,k)):.4f}, DQ {trim(fq,k).std():.4f}")

    # ---------------------------------------------------------- figures
    # Fig 1: normalisation on AM-FM
    x = sigs["AM-FM"][0]
    F1, A1, n1 = empirical_am_fm(x)
    y1 = x / spline_envelope(x)
    fig, ax = plt.subplots(3, 1, figsize=(9, 7), constrained_layout=True, sharex=True)
    sl = (t > 2) & (t < 5)
    ax[0].plot(t[sl], x[sl], lw=0.8, label="x(t)")
    ax[0].plot(t[sl], spline_envelope(x)[sl], "r", label="spline envelope e1 (through maxima of |x|)")
    ax[0].plot(t[sl], a[sl], "k--", lw=0.8, label="true a(t)")
    ax[0].legend(fontsize=8, loc="upper right")
    ax[1].plot(t[sl], y1[sl], lw=0.8, label="y1 = x/e1")
    ax[1].axhline(1, color="gray", lw=0.5)
    ax[1].axhline(-1, color="gray", lw=0.5)
    ax[1].legend(fontsize=8, loc="upper right")
    ax[2].plot(t[sl], F1[sl], lw=0.8, label=f"F after {n1} iterations (max|F| = {np.abs(F1).max():.6f})")
    ax[2].plot(t[sl], A1[sl], "r", lw=0.8, label="A = x/F (empirical AM)")
    ax[2].legend(fontsize=8, loc="upper right")
    ax[2].set_xlabel("t (s)")
    fig.savefig(OUT / "huangif_normalization.png", dpi=110)
    plt.close(fig)

    # Fig 2: Duffing IF comparison
    fig, ax = plt.subplots(2, 1, figsize=(9, 7), constrained_layout=True)
    colors = {"HT": "tab:red", "NHT": "tab:cyan", "DQ": "tab:purple", "GZC": "tab:olive", "TEO": "tab:green",
              "NHT8": "tab:blue", "DQ8": "tab:orange"}
    for a_, sl_ in ((ax[0], slice(0, 1025)), (ax[1], slice(850, 951))):
        a_.plot(td[sl_], fd_true[sl_], "k", lw=2, label="truth")
        for n in ("HT", "NHT", "DQ", "GZC", "TEO"):
            v = res_d[n].copy()
            a_.plot(td[sl_], v[sl_], color=colors[n], lw=0.9, label=n)
        a_.set_ylabel("frequency (Hz)")
    ax[0].set_ylim(-0.08, 0.2)
    ax[1].set_ylim(-0.08, 0.1)
    ax[0].set_title("Duffing chirp model, paper Eq. (42): full record")
    ax[1].set_title("zoom t = 850..950")
    ax[1].set_xlabel("t")
    ax[0].legend(fontsize=8, ncol=6, loc="upper left")
    fig.savefig(OUT / "huangif_duffing.png", dpi=110)
    plt.close(fig)

    # Fig 3: beating pair
    fig, ax = plt.subplots(2, 1, figsize=(9, 5.5), constrained_layout=True)
    sl = (tb > 2) & (tb < 5)
    ax[0].plot(tb[sl], xb[sl], lw=0.8, label="cos 9 + cos 11 (Hz)")
    ax[0].plot(tb[sl], Ab[sl], "r", lw=1, label="empirical AM")
    ax[0].legend(fontsize=8, loc="upper right")
    ax[1].plot(tb[sl], fb[sl], lw=0.9, label="IF of the empirical carrier F (NHT)")
    ax[1].plot(tb[sl], fh[sl], lw=0.9, color="tab:red", label="IF of the raw sum (HT)")
    ax[1].set_ylim(-5, 25)
    ax[1].set_xlabel("t (s)")
    ax[1].legend(fontsize=8, loc="upper right")
    fig.savefig(OUT / "huangif_beating.png", dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    main()
