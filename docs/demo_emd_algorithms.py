"""Numerical experiments for docs/emd_algorithms.md and docs/emd_algorithms.zh-TW.md.

Run:  python docs/demo_emd_algorithms.py        (a few seconds)

Every number quoted in the tutorials is printed here. Figures go to docs/figures/
with the prefix ``emdalg_``.
"""

from __future__ import annotations

import pathlib
import sys
import time

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from hht import EMDOptions, analytic_signal, emd, find_extrema  # noqa: E402
from hht.decomposition import _envelope, _sift  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

FS = 100.0
T = np.arange(0, 10, 1 / FS)
HI = np.sin(2 * np.pi * 8.0 * T)
LO = 1.5 * np.sin(2 * np.pi * 1.3 * T + 0.4)
TREND = 0.01 * T
X3 = HI + LO + TREND  # three-scale test signal (E1, E2, E3, E5, E6)
CORE = slice(100, -100)  # drop 1 s at each end

# harder signal (E2, E4a, E6, X6): linear chirp 5 -> 15 Hz + 0.9 Hz tone + white noise
_rng = np.random.default_rng(5)
CHIRP = np.sin(2 * np.pi * (5.0 * T + 0.5 * T**2))
H = CHIRP + 0.8 * np.sin(2 * np.pi * 0.9 * T + 1.0) + 0.15 * _rng.standard_normal(T.size)


def rms(a):
    return float(np.sqrt(np.mean(np.asarray(a) ** 2)))


def zero_crossings(h):
    return int(np.sum(h[:-1] * h[1:] < 0))


def n_extrema(h):
    mx, mn = find_extrema(h)
    return int(mx.size + mn.size)


def sigma_of(h, t=T, interpolation="cubic"):
    """Rilling's evaluation function sigma = |m| / a for the current iterate h."""
    mx, mn = find_extrema(h)
    opts = EMDOptions(interpolation=interpolation)
    up = _envelope(t, h, mx, opts)
    lo = _envelope(t, h, mn, opts)
    m, a = 0.5 * (up + lo), 0.5 * (up - lo)
    with np.errstate(divide="ignore", invalid="ignore"):
        sg = np.where(a > 0, np.abs(m) / a, np.inf)
    return sg, m, up, lo


def orthogonality(x, res):
    """Huang's index IO = (||x||^2 - sum ||c_k||^2) / ||x||^2 over IMFs + residue, and
    the largest normalised inner product between any two components."""
    comps = list(res.imfs) + [res.residue]
    ex = float(np.sum(x * x))
    io = (ex - sum(float(np.sum(c * c)) for c in comps)) / ex
    worst = 0.0
    for i in range(len(comps)):
        for j in range(i + 1, len(comps)):
            d = np.linalg.norm(comps[i]) * np.linalg.norm(comps[j])
            if d > 0:
                worst = max(worst, abs(float(comps[i] @ comps[j])) / d)
    return io, worst


def imf_condition_count(res):
    """How many IMFs satisfy |#extrema - #zero crossings| <= 1."""
    return sum(abs(n_extrema(c) - zero_crossings(c)) <= 1 for c in res.imfs)


# ------------------------------------------------------------------ E1
def e1_sifting_trace():
    print("== E1: the first IMF of X3 = 8 Hz tone + 1.3 Hz tone (amp 1.5) + trend, sift by sift")
    print("   (fs = 100 Hz, 10 s; theta1 = 0.05, theta2 = 0.5, alpha = 0.05)")
    print(f"   {'sift':>4s} {'#extr':>6s} {'#zc':>5s} {'SD':>10s} {'frac sigma<0.05':>16s} {'max sigma':>10s} {'rms(h - HI) core':>17s}")
    h = X3.copy()
    first_sd = first_ril = None
    hs, ms, ups, los, sigs = [], [], [], [], []
    for k in range(1, 9):
        sigma, m, up, lo = sigma_of(h)
        sd = float(np.sum(m * m) / np.sum(h * h))
        frac = float(np.mean(sigma < 0.05))
        mx = float(np.max(sigma))
        if first_sd is None and sd < 0.05:
            first_sd = k
        if first_ril is None and frac >= 0.95 and mx < 0.5:
            first_ril = k
        hs.append(h.copy()); ms.append(m); ups.append(up); los.append(lo); sigs.append(sigma)
        h = h - m
        print(f"   {k:4d} {n_extrema(h):6d} {zero_crossings(h):5d} {sd:10.2e} {frac:16.3f} {mx:10.3g} {rms((h - HI)[CORE]):17.4f}")
    print(f"   SD < 0.05 is first met at sift {first_sd}; the Rilling criterion is first met at sift {first_ril}")
    r_sd = emd(X3, T, max_imfs=1)
    r_ri = emd(X3, T, max_imfs=1, stopping="rilling")
    print(f"   emd(max_imfs=1): n_sifts = {r_sd.n_sifts[0]} (sd), {r_ri.n_sifts[0]} (rilling)")

    fig, ax = plt.subplots(3, 1, figsize=(9, 7.5), constrained_layout=True)
    sl = slice(0, 400)
    ax[0].plot(T[sl], hs[0][sl], "k", lw=1.0, label="x (sift 1 input)")
    ax[0].plot(T[sl], ups[0][sl], "C3", lw=1.0, label="upper envelope")
    ax[0].plot(T[sl], los[0][sl], "C0", lw=1.0, label="lower envelope")
    ax[0].plot(T[sl], ms[0][sl], "C2", lw=1.6, label="mean m")
    ax[0].set_title("sift 1: envelopes through mirrored extrema, and their mean")
    ax[0].legend(ncol=4, fontsize=8, loc="upper right")
    for k in (0, 1, 2):
        ax[1].plot(T, sigs[k], lw=1.0, label=f"sift {k + 1}")
    ax[1].axhline(0.05, color="0.4", ls="--", lw=0.8)
    ax[1].axhline(0.5, color="0.4", ls=":", lw=0.8)
    ax[1].set_yscale("log"); ax[1].set_ylim(1e-6, 30)
    ax[1].set_ylabel("sigma(t) = |m| / a"); ax[1].legend(fontsize=8)
    ax[1].set_title("evaluation function (dashed: theta1 = 0.05, dotted: theta2 = 0.5)")
    ax[2].plot(T, HI, color="0.7", lw=3, label="true 8 Hz tone")
    ax[2].plot(T, h, "C1", lw=0.9, label="h after 8 sifts")
    ax[2].set_xlim(0, 1.5)
    ax[2].set_xlabel("time (s)"); ax[2].legend(fontsize=8, loc="upper right")
    ax[2].set_title("h after 8 sifts against the true tone, first 1.5 s (note the end samples)")
    fig.savefig(OUT / "emdalg_sifting.png", dpi=130)
    plt.close(fig)


# ------------------------------------------------------------------ E2
CRITERIA = [
    ("sd 0.3", dict(sd_threshold=0.3)),
    ("sd 0.2", dict(sd_threshold=0.2)),
    ("sd 0.05 (default)", dict()),
    ("sd 0.01", dict(sd_threshold=0.01)),
    ("sd 0.001", dict(sd_threshold=0.001)),
    ("rilling 0.05 / 0.5 / 0.05", dict(stopping="rilling")),
    ("rilling 0.2 / 0.5 / 0.05", dict(stopping="rilling", theta1=0.2)),
    ("rilling 0.01 / 0.1 / 0.05", dict(stopping="rilling", theta1=0.01, theta2=0.1)),
]


def e2_criteria():
    print("== E2a: stopping criteria on X3 (full decomposition)")
    print("   hi err = rms(IMF1 - 8 Hz tone) on the core; lo err = rms(IMF2 - 1.3 Hz tone); IO is signed")
    print(f"   {'criterion':28s} {'#IMF':>4s} {'sifts per IMF':>16s} {'IO':>10s} {'max |cos|':>10s} {'hi err':>8s} {'lo err':>8s}")
    for name, kw in CRITERIA:
        r = emd(X3, T, **kw)
        io, worst = orthogonality(X3, r)
        hi_err = rms((r.imfs[0] - HI)[CORE])
        lo_err = rms((r.imfs[1] - LO)[CORE]) if r.imfs.shape[0] > 1 else float("nan")
        print(f"   {name:28s} {r.imfs.shape[0]:4d} {str(r.n_sifts):>16s} {io:10.2e} {worst:10.2e} {hi_err:8.4f} {lo_err:8.4f}")
    print("== E2b: the same criteria on H = chirp 5->15 Hz + 0.8 sin(2 pi 0.9 t + 1) + 0.15 white noise (seed 5)")
    print(f"   {'criterion':28s} {'#IMF':>4s} {'sifts per IMF':>34s} {'total':>6s} {'IO':>10s} {'max |cos|':>10s} {'ext/zc ok':>10s}")
    for name, kw in CRITERIA:
        r = emd(H, T, **kw)
        io, worst = orthogonality(H, r)
        print(f"   {name:28s} {r.imfs.shape[0]:4d} {str(r.n_sifts):>34s} {sum(r.n_sifts):6d} {io:10.2e} {worst:10.2e} {imf_condition_count(r):>6d}/{r.imfs.shape[0]}")


# ------------------------------------------------------------------ E3
AM_DEPTH = 0.5
AM_FM = 2.0
AM = (1 + AM_DEPTH * np.cos(2 * np.pi * AM_FM * T)) * np.cos(2 * np.pi * 10.0 * T)
X_AM = AM + 2.0 * np.cos(2 * np.pi * 1.2 * T)


def mod_depth(imf):
    """(max - min) / (max + min) of the amplitude |z| on the core."""
    a = np.abs(analytic_signal(imf))[CORE]
    return float((a.max() - a.min()) / (a.max() + a.min()))


def e3_threshold_sensitivity():
    print("== E3: sensitivity to the threshold; X_AM = (1 + 0.5 cos(2 pi 2 t)) cos(2 pi 10 t) + 2 cos(2 pi 1.2 t)")
    print(f"   true modulation depth of the 10 Hz tone = {AM_DEPTH}")
    print(f"   {'criterion':22s} {'sifts IMF1':>10s} {'#IMF':>5s} {'depth(IMF1)':>12s} {'rms(IMF1 - AM) core':>20s} {'IO':>10s}")
    sds = [0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 0.003, 0.001, 1e-4, 1e-5]
    depth_sd, sifts_sd = [], []
    for th in sds:
        r = emd(X_AM, T, sd_threshold=th)
        io, _ = orthogonality(X_AM, r)
        d = mod_depth(r.imfs[0])
        depth_sd.append(d); sifts_sd.append(r.n_sifts[0])
        print(f"   sd {th:<18g} {r.n_sifts[0]:10d} {r.imfs.shape[0]:5d} {d:12.3f} {rms((r.imfs[0] - AM)[CORE]):20.4f} {io:10.2e}")
    rows = [
        ("rilling 0.05/0.5/0.05", dict()),
        ("rilling 0.2/0.5/0.05", dict(theta1=0.2)),
        ("rilling 0.01/0.1/0.05", dict(theta1=0.01, theta2=0.1)),
        ("rilling 0.001/0.01/0.05", dict(theta1=0.001, theta2=0.01)),
    ]
    for name, kw in rows:
        r = emd(X_AM, T, stopping="rilling", **kw)
        io, _ = orthogonality(X_AM, r)
        print(f"   {name:22s} {r.n_sifts[0]:10d} {r.imfs.shape[0]:5d} {mod_depth(r.imfs[0]):12.3f} {rms((r.imfs[0] - AM)[CORE]):20.4f} {io:10.2e}")
    # over-sifting: force many sifts
    print("   forcing a fixed number of sifts of IMF1 (sd_threshold = 0 so that only max_sifts stops it):")
    print(f"   {'max_sifts':>9s} {'depth(IMF1)':>12s} {'rms(IMF1 - AM) core':>20s} {'#IMF':>5s}")
    depth_k, ks = [], [1, 2, 3, 5, 10, 20, 50, 100, 200, 500]
    for k in ks:
        r = emd(X_AM, T, sd_threshold=0.0, max_sifts=k)
        d = mod_depth(r.imfs[0])
        depth_k.append(d)
        print(f"   {k:9d} {d:12.3f} {rms((r.imfs[0] - AM)[CORE]):20.4f} {r.imfs.shape[0]:5d}")

    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), constrained_layout=True)
    ax[0].semilogx(ks, depth_k, "o-")
    ax[0].axhline(AM_DEPTH, color="0.5", ls="--", lw=0.8)
    ax[0].set_xlabel("number of sifts forced on IMF1"); ax[0].set_ylabel("modulation depth of IMF1")
    ax[0].set_title("over-sifting flattens genuine AM")
    print("   sifts needed for IMF1 of H (noisy chirp) as the SD threshold tightens:")
    sifts_h = []
    for th in sds:
        sifts_h.append(emd(H, T, max_imfs=1, sd_threshold=th).n_sifts[0])
    print("   " + "  ".join(f"{th:g}:{k}" for th, k in zip(sds, sifts_h)))
    rilling_h = emd(H, T, max_imfs=1, stopping="rilling").n_sifts[0]
    print(f"   rilling 0.05/0.5/0.05 on H: {rilling_h} sifts for IMF1")
    ax[1].semilogx(sds, sifts_h, "o-", label="SD criterion")
    ax[1].axhline(rilling_h, color="C3", ls="--", lw=1.0, label="Rilling defaults")
    ax[1].set_xlabel("SD threshold"); ax[1].set_ylabel("sifts used for IMF1 of H")
    ax[1].set_title("cost of a tighter SD threshold (noisy chirp H)")
    ax[1].legend(fontsize=8)
    fig.savefig(OUT / "emdalg_threshold.png", dpi=130)
    plt.close(fig)


def e3b_capped_runs():
    print("== E3b: what is going on when a run ends at max_sifts = 100? (state of the last tested iterate)")
    print(f"   {'run':44s} {'sifts':>5s} {'amp<=0':>7s} {'frac sigma<theta1':>18s} {'median sigma':>13s} {'max sigma':>10s} {'ext-zc':>7s}")
    cases = [
        ("X_AM, rilling 0.001/0.01/0.05, IMF1", X_AM, dict(stopping="rilling", theta1=0.001, theta2=0.01), 1),
        ("H, rilling 0.01/0.1/0.05, IMF5", H, dict(stopping="rilling", theta1=0.01, theta2=0.1), 5),
        ("H, rilling 0.01/0.1/0.05, IMF7", H, dict(stopping="rilling", theta1=0.01, theta2=0.1), 7),
    ]
    lin = dict(stopping="rilling", interpolation="linear")
    k_lin = emd(H, T, **lin).n_sifts.index(100) + 1
    cases.append((f"H, rilling defaults + linear, IMF{k_lin}", H, lin, k_lin))
    for name, x, kw, k in cases:
        r = emd(x, T, **kw)
        n = r.n_sifts[k - 1]
        start = x - r.imfs[: k - 1].sum(axis=0) if k > 1 else x
        th1 = kw.get("theta1", 0.05)
        opts = EMDOptions(stopping=kw.get("stopping", "sd"), theta1=th1, theta2=kw.get("theta2", 0.5), interpolation=kw.get("interpolation", "cubic"))
        h, _ = _sift(T, start, 0.05, n - 1, opts)
        sg, _, _, _ = sigma_of(h, T, kw.get("interpolation", "cubic"))
        fin = sg[np.isfinite(sg)]
        print(f"   {name:44s} {n:5d} {int(np.sum(~np.isfinite(sg))):7d} {np.mean(sg < th1):18.3f} {np.median(fin):13.2e} {np.max(fin):10.2e} {n_extrema(h) - zero_crossings(h):7d}")
    r = emd(H, T, stopping="rilling", interpolation="linear")
    e = np.array([float(c @ c) for c in r.imfs])
    print(f"   linear + rilling on H: {r.imfs.shape[0]} IMFs, {sum(r.n_sifts)} sifts in total; energy sum of IMF1-8 = {e[:8].sum():.1f}, of IMF9 onwards = {e[8:].sum():.1f} (sum of x^2 = {float(H @ H):.1f})")
    print(f"   IMFs of that run that stopped at the 100-sift cap: {sum(k >= 100 for k in r.n_sifts)}")
    for name, kw in (("rilling 0.01/0.1/0.05", dict(stopping='rilling', theta1=0.01, theta2=0.1)),):
        r = emd(H, T, **kw)
        print(f"   {name} on H: {sum(k >= 100 for k in r.n_sifts)} of {r.imfs.shape[0]} IMFs stopped at the cap (sifts {r.n_sifts})")


# ------------------------------------------------------------------ E4
def e4_interpolation_and_sampling():
    print("== E4a: interpolation on X3 (default sd 0.05, mirror boundary)")
    print(f"   {'interpolation':14s} {'#IMF':>4s} {'sifts per IMF':>26s} {'IO':>10s} {'hi err':>8s} {'lo err':>8s}")
    for interp in ("cubic", "linear"):
        r = emd(X3, T, interpolation=interp)
        io, _ = orthogonality(X3, r)
        lo_err = rms((r.imfs[1] - LO)[CORE]) if r.imfs.shape[0] > 1 else float("nan")
        print(f"   {interp:14s} {r.imfs.shape[0]:4d} {str(r.n_sifts):>26s} {io:10.2e} {rms((r.imfs[0] - HI)[CORE]):8.4f} {lo_err:8.4f}")
    print("== E4a': the same on H (sd 0.05 and rilling default); sifts per IMF shows the first six IMFs only when there are more")
    print(f"   {'interpolation':14s} {'criterion':9s} {'#IMF':>4s} {'sifts per IMF':>34s} {'total':>6s} {'IO':>10s}")
    for interp in ("cubic", "linear"):
        for crit in ("sd", "rilling"):
            r = emd(H, T, interpolation=interp, stopping=crit)
            io, _ = orthogonality(H, r)
            head = str(r.n_sifts[:6]) if r.imfs.shape[0] > 6 else str(r.n_sifts)
            print(f"   {interp:14s} {crit:9s} {r.imfs.shape[0]:4d} {head:>34s} {sum(r.n_sifts):6d} {io:10.2e}")

    print("== E4b: a pure tone sampled at f cycles/sample (n = 1000, amplitude 1, phase 0.3)")
    print("   e(f) = ||x - IMF1|| / ||x|| over the core (middle 90%), as in the paper's eq. (1)")
    print("   (first ten rows: periods that are not whole numbers of samples; last four: whole numbers 10, 8, 5, 4)")
    print(f"   {'f':>6s} {'samples/period':>15s} {'#IMF':>5s} {'e(f)':>10s} {'e(f)/f^2':>9s}")
    n = 1000
    k = np.arange(n)
    core = slice(50, -50)
    for f in (0.013, 0.027, 0.053, 0.101, 0.157, 0.211, 0.263, 0.317, 0.371, 0.431, 0.1, 0.125, 0.2, 0.25):
        x = np.cos(2 * np.pi * f * k + 0.3)
        r = emd(x)
        if r.imfs.shape[0] == 0:
            e = float("nan")
        else:
            e = float(np.linalg.norm((x - r.imfs[0])[core]) / np.linalg.norm(x[core]))
        print(f"   {f:6.3f} {1 / f:15.2f} {r.imfs.shape[0]:5d} {e:10.3e} {e / f**2:9.3f}")


# ------------------------------------------------------------------ E5
def e5_boundary():
    print("== E5: boundary treatment: 8 Hz tone + 1.5 sin(2 pi f_lo t) at 40 random phases, n = 600 samples (6 s)")
    print("   error of IMF1 against the true 8 Hz tone, rms over the first / last m samples and the core")
    n = 600
    t = np.arange(n) / FS
    example = None
    for f_lo in (1.3, 0.35):
        rng = np.random.default_rng(7)
        stats = {b: {"first10": [], "first50": [], "last10": [], "last50": [], "core": []} for b in ("mirror", "none")}
        for trial in range(40):
            p1, p2 = rng.uniform(0, 2 * np.pi, 2)
            hi = np.sin(2 * np.pi * 8.0 * t + p1)
            x = hi + 1.5 * np.sin(2 * np.pi * f_lo * t + p2)
            got = {}
            for b in ("mirror", "none"):
                got[b] = emd(x, t, boundary=b, max_imfs=1).imfs[0]
                e = got[b] - hi
                stats[b]["first10"].append(rms(e[:10])); stats[b]["first50"].append(rms(e[:50]))
                stats[b]["last10"].append(rms(e[-10:])); stats[b]["last50"].append(rms(e[-50:]))
                stats[b]["core"].append(rms(e[100:-100]))
            if trial == 0 and f_lo == 1.3:
                example = (t, hi, got)
        for label, fn in (("median", np.median), ("worst", np.max)):
            print(f"   f_lo = {f_lo} Hz, {label} over 40 phases")
            print(f"   {'boundary':8s} {'first 10':>9s} {'first 50':>9s} {'last 10':>9s} {'last 50':>9s} {'core':>9s}")
            for b in ("mirror", "none"):
                s = stats[b]
                print(f"   {b:8s} {fn(s['first10']):9.4f} {fn(s['first50']):9.4f} {fn(s['last10']):9.4f} {fn(s['last50']):9.4f} {fn(s['core']):9.4f}")
        wins = sum(a < b for a, b in zip(stats["mirror"]["first50"], stats["none"]["first50"]))
        wins_l = sum(a < b for a, b in zip(stats["mirror"]["last50"], stats["none"]["last50"]))
        print(f"   mirror beats none on the first 50 samples in {wins}/40 phases, on the last 50 in {wins_l}/40")

    t, hi, got = example
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), constrained_layout=True, sharey=True)
    for a, sl, title in ((ax[0], slice(0, 60), "start of the record"), (ax[1], slice(540, 600), "end of the record")):
        a.plot(t[sl], hi[sl], color="0.7", lw=3, label="true 8 Hz tone")
        a.plot(t[sl], got["mirror"][sl], "C0", lw=1.2, label="IMF1, mirror")
        a.plot(t[sl], got["none"][sl], "C3", lw=1.2, label="IMF1, none")
        a.set_title(title); a.set_xlabel("time (s)")
    ax[0].legend(fontsize=8)
    fig.savefig(OUT / "emdalg_boundary.png", dpi=130)
    plt.close(fig)


def e5b_boundary_noise():
    print("== E5b: boundary treatment with noise: as E5 with f_lo = 1.3 Hz, n = 500 samples, plus white noise (std 0.1), 60 phases")
    n = 500
    t = np.arange(n) / FS
    rng = np.random.default_rng(3)
    stats = {b: {"first40": [], "last40": [], "core": [], "peak": []} for b in ("mirror", "none")}
    for _ in range(60):
        p1, p2 = rng.uniform(0, 2 * np.pi, 2)
        hi = np.sin(2 * np.pi * 8.0 * t + p1)
        x = hi + 1.5 * np.sin(2 * np.pi * 1.3 * t + p2) + 0.1 * rng.standard_normal(n)
        for b in stats:
            e = emd(x, t, boundary=b, max_imfs=1).imfs[0] - hi
            stats[b]["first40"].append(rms(e[:40])); stats[b]["last40"].append(rms(e[-40:]))
            stats[b]["core"].append(rms(e[80:-80])); stats[b]["peak"].append(float(np.max(np.abs(e))))
    print(f"   {'boundary':8s} {'first 40 (median)':>18s} {'last 40 (median)':>17s} {'core (median)':>14s} {'worst peak |error|':>19s}")
    for b, s_ in stats.items():
        print(f"   {b:8s} {np.median(s_['first40']):18.4f} {np.median(s_['last40']):17.4f} {np.median(s_['core']):14.4f} {np.max(s_['peak']):19.2f}")


# ------------------------------------------------------------------ E6
def e6_runtime():
    print("== E6: runtime (minimum of 9 runs, full decomposition, milliseconds; machine dependent)")
    print("   H (n = 1000, noisy, many sifts):")
    cfgs = [
        ("sd 0.05, mirror, cubic (default)", dict()),
        ("sd 0.001", dict(sd_threshold=0.001)),
        ("rilling 0.05/0.5/0.05", dict(stopping="rilling")),
        ("boundary none", dict(boundary="none")),
        ("linear interpolation", dict(interpolation="linear")),
    ]
    print(f"   {'configuration':34s} {'time (ms)':>9s} {'total sifts':>12s} {'ms per sift':>12s}")
    for name, kw in cfgs:
        ts = []
        for _ in range(9):
            t0 = time.perf_counter(); r = emd(H, T, **kw); ts.append(time.perf_counter() - t0)
        print(f"   {name:34s} {1e3 * min(ts):9.1f} {sum(r.n_sifts):12d} {1e3 * min(ts) / sum(r.n_sifts):12.2f}")
    print("   cost of ONE sift (emd with max_imfs=1, max_sifts=1) against the record length n (white noise, seed 1):")
    print(f"   {'n':>6s} {'time (ms)':>9s} {'ratio to previous n':>20s} {'ms per 1000 samples':>20s}")
    ns, tms = [], []
    rng = np.random.default_rng(1)
    for n in (1000, 2000, 4000, 8000, 16000, 32000):
        x = rng.standard_normal(n)
        ts = []
        for _ in range(15):
            t0 = time.perf_counter(); emd(x, max_imfs=1, max_sifts=1); ts.append(time.perf_counter() - t0)
        ns.append(n); tms.append(min(ts))
        ratio = f"x{tms[-1] / tms[-2]:.2f}" if len(tms) > 1 else "-"
        print(f"   {n:6d} {1e3 * min(ts):9.2f} {ratio:>20s} {1e3 * min(ts) / (n / 1000):20.3f}")
    slope = np.polyfit(np.log(ns), np.log(tms), 1)[0]
    print(f"   log-log slope of the time of one sift against n: {slope:.2f}")
    print("   number of sifts and IMFs of the full default decomposition (white noise, seed 1):")
    print(f"   {'n':>6s} {'#IMF':>5s} {'total sifts':>12s}")
    rng = np.random.default_rng(1)
    for n in (1000, 2000, 4000, 8000, 16000, 32000):
        x = rng.standard_normal(n)
        r = emd(x)
        print(f"   {n:6d} {r.imfs.shape[0]:5d} {sum(r.n_sifts):12d}")


# ------------------------------------------------------------------ E7
def e7_decomposition_stop():
    print("== E7: how the decomposition ends")
    print("   (a) extrema count of the successive residues of X3:")
    r = emd(X3, T)
    res = X3.copy()
    print(f"       x: {n_extrema(res)} extrema")
    for k, imf in enumerate(r.imfs, 1):
        res = res - imf
        print(f"       after IMF {k}: {n_extrema(res)} extrema")
    print("   (b) number of IMFs for white noise against log2(n)  (seed 2, default settings):")
    print(f"       {'n':>6s} {'log2 n':>7s} {'#IMF':>5s} {'extrema of the residue':>24s}")
    rng = np.random.default_rng(2)
    for n in (256, 512, 1024, 2048, 4096):
        x = rng.standard_normal(n)
        r = emd(x)
        print(f"       {n:6d} {np.log2(n):7.2f} {r.imfs.shape[0]:5d} {n_extrema(r.residue):24d}")


# ------------------------------------------------------------------ Exercises
def exercises():
    print("== X1: SD can pass while sigma is locally large")
    n = 1000
    tt = np.arange(n) / FS
    # a strong 10 Hz oscillation on the whole record, plus a short segment where the
    # oscillation is weak and sits on an offset: the global SD is small, sigma is not.
    base = np.cos(2 * np.pi * 10.0 * tt)
    weak = (tt > 4.0) & (tt < 5.0)
    h = np.where(weak, 0.2 * base + 0.04, base)
    sigma, m, up, lo = sigma_of(h, tt)
    sd = float(np.sum(m * m) / np.sum(h * h))
    frac = float(np.mean(sigma < 0.05))
    print(f"   SD = {sd:.4f}  (< 0.05: {sd < 0.05});  fraction sigma<0.05 = {frac:.3f};  max sigma = {np.max(sigma):.3g}")
    print(f"   Rilling (0.05/0.5/0.05) satisfied: {bool(frac >= 0.95 and np.all(sigma < 0.5))}")

    print("== X2: constant offset c on a tone of amplitude A: SD = c^2 / (A^2/2 + c^2), sigma = c/A")
    tt = np.arange(2000) / FS
    A = 1.0
    print(f"   {'c/A':>6s} {'SD measured':>12s} {'SD formula':>11s} {'sigma (median)':>15s}")
    for c in (0.02, 0.05, 0.1, 0.162, 0.2, 0.3, 0.5):
        h = A * np.cos(2 * np.pi * 5.0 * tt + 0.3) + c
        mx, mn = find_extrema(h)
        mm = 0.5 * (_envelope(tt, h, mx) + _envelope(tt, h, mn))
        sd = float(np.sum(mm * mm) / np.sum(h * h))
        sg, _, _, _ = sigma_of(h, tt)
        print(f"   {c:6.3f} {sd:12.5f} {c * c / (A * A / 2 + c * c):11.5f} {np.median(sg):15.4f}")
    cs = np.sqrt(0.05 * 0.5 / 0.95)
    print(f"   SD < 0.05 allows c/A up to sqrt(0.025/0.95) = {cs:.4f}; sigma < 0.05 allows c/A up to 0.05")

    print("== X3: extrema of a sampled tone")
    k = np.arange(1000)
    print(f"   {'f':>6s} {'samples/period':>15s} {'#extrema':>9s} {'expected 2 f n':>15s}")
    for f in (0.05, 0.2, 0.4, 0.45, 0.49):
        x = np.cos(2 * np.pi * f * k + 0.3)
        print(f"   {f:6.2f} {1 / f:15.2f} {n_extrema(x):9d} {2 * f * k.size:15.1f}")

    print("   sampled peak values of cos(2 pi f k + 0.3) (max over maxima / min over minima) for whole-number periods:")
    for f in (0.25, 0.2):
        x = np.cos(2 * np.pi * f * k + 0.3)
        mx, mn = find_extrema(x)
        print(f"   f = {f}: maxima in [{x[mx].min():.4f}, {x[mx].max():.4f}], minima in [{x[mn].min():.4f}, {x[mn].max():.4f}]")
    print("== X4: linear versus cubic envelopes on X3: see E4a")

    print("== X5: runtime exponent: see E6")

    print("== X6: the extreme values of alpha on H (IMF1 only; theta1 = 0.05, theta2 = 0.5)")
    print(f"   {'alpha':>6s} {'sifts':>6s}")
    for a in (0.0, 0.05, 0.5, 1.0):
        r = emd(H, T, max_imfs=1, stopping="rilling", alpha=a)
        print(f"   {a:6.2f} {r.n_sifts[0]:6d}")
    for th1, th2, al in ((0.5, 0.5, 0.0), (0.05, 0.05, 0.0), (0.05, 0.5, 1.0)):
        r = emd(H, T, max_imfs=1, stopping="rilling", theta1=th1, theta2=th2, alpha=al)
        print(f"   theta1 = {th1}, theta2 = {th2}, alpha = {al}: sifts = {r.n_sifts[0]}")


if __name__ == "__main__":
    e1_sifting_trace()
    e2_criteria()
    e3_threshold_sensitivity()
    e3b_capped_runs()
    e4_interpolation_and_sampling()
    e5_boundary()
    e5b_boundary_noise()
    e6_runtime()
    e7_decomposition_stop()
    exercises()
