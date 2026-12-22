"""Numerical experiments for docs/real_mhz_qpo.md and docs/real_mhz_qpo.zh-TW.md: the mHz QPO of 4U 1636-53 in XMM-Newton data.

Run:  python docs/demo_real_qpo.py        (about 8 minutes on 22 cores with the compiled core)
"""

from __future__ import annotations

import os
import pathlib
import sys

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "docs")]

import _mhz_qpo as q  # noqa: E402

OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
BEFORE = ("Obs1", "Obs2", "Obs3", "Obs4")
LATE = ("Obs1 late", "Obs4 late")
SMOKE = "HHT_SMOKE" in os.environ  # tests/test_demos.py sets it: few repeats, to see that the script runs
PHASE = (np.arange(2 * q.PHASE_BINS) + 0.5) / q.PHASE_BINS


def number(n):
    """n repeats or records, or a fiftieth of that (at least 2) in the smoke test."""
    return max(2, n // 50) if SMOKE else n


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def inner(t):
    """The samples at least half a window from both ends, where the periodogram has a window centred on them."""
    return (t > t[0] + q.WINDOW / 2) & (t < t[-1] - q.WINDOW / 2)


def spread(values):
    return f"{np.mean(values):.2f} (max {np.max(values):.2f})"


def poisson(rate, n, size, rng):
    """n records of Poisson counts around a rate (a number or one value per sample), in counts/s."""
    return [rng.poisson(np.broadcast_to(rate, size) * q.DT) / q.DT for _ in range(n)]


def inject(frequency, level, profile, n, rng):
    """n Poisson light curves with a QPO of the given frequency track, folded profile (3 harmonics) and random phase."""
    h = np.fft.rfft(profile - profile.mean())[1:4] / q.PHASE_BINS
    phase = 2 * np.pi * np.cumsum(frequency) * q.DT
    k = np.arange(1, 4)[:, None]
    out = []
    for _ in range(n):
        p = phase + rng.uniform(0, 2 * np.pi)
        out += poisson(level + (2 * np.abs(h)[:, None] * np.cos(k * p + np.angle(h)[:, None])).sum(0), 1, p.size, rng)
    return out


# ------------------------------------------------------------------ R1
def r1_light_curves():
    print("== R1: the light curves")
    with np.load(q.DATA) as z:
        for obs in ("obs1", "obs2", "obs3", "obs4"):
            t, x = q.load(obs)
            burst = t[x > 1.4 * np.median(x)][0]
            first, last = z[f"{obs}_delay"]
            print(f"   {obs}: start MJD(TDB) {float(z[obs + '_start']):.5f}, {t[-1]:.0f} s, burst at {burst:.0f} s, "
                  f"barycentric delay {first:+.1f} s, changing by {last - first:+.1f} s")
    for name in q.SEGMENTS:
        t, x = q.segment(name)
        print(f"   {name}: {x.size} samples, {x.size * q.DT:.0f} s, mean {x.mean():.1f} counts/s, "
              f"Poisson standard deviation of a bin {np.sqrt(x.mean() / q.DT):.1f} counts/s")


# ------------------------------------------------------------------ R2
def r2_periodogram():
    print("== R2: dynamic Lomb-Scargle periodogram, 1130 s windows every 100 s, highest peak in 4-14 mHz")
    for name in q.SEGMENTS:
        t, x = q.segment(name)
        f, power = q.track(t, x)
        print(f"   {name}: frequency in the first / last 1000 s {1e3 * f[t < t[0] + 1000].mean():.1f} / {1e3 * f[t > t[-1] - 1000].mean():.1f} mHz, "
              f"median {1e3 * np.median(f):.2f}, highest {1e3 * f.max():.1f}, power median {np.median(power):.0f}, highest {power.max():.0f}")
    for obs in q.QUIET:
        power = np.concatenate([q.track(np.arange(x.size) * q.DT, x)[1] for x in q.quiet_records(obs, 10**6)])
        print(f"   {obs} after the burst: power median {np.median(power):.0f}, highest {power.max():.0f} ({power.size} windows)")
    fig, ax = plt.subplots(4, 1, figsize=(11, 11), constrained_layout=True)
    for a, obs in zip(ax, ("obs1", "obs2", "obs3", "obs4")):
        t, x = q.load(obs)
        centres, power = q.dynamic_power(t, x)
        im = a.pcolormesh(centres / 1e3, 1e3 * q.FREQUENCIES, power.T, shading="nearest", vmin=0, vmax=60)
        a.axvline(t[x > 1.4 * np.median(x)][0] / 1e3, color="w", ls="--", lw=1)
        for start, stop in [v[1:] for v in q.SEGMENTS.values() if v[0] == obs]:
            a.plot([start / 1e3, stop / 1e3], [2, 2], "w", lw=4)
        a.set(xlim=(centres[0] / 1e3, centres[-1] / 1e3), ylim=(1, 20), ylabel="frequency (mHz)", title=f"Obs{obs[3]}")
        fig.colorbar(im, ax=a, label="Lomb-Scargle power")
    ax[-1].set_xlabel("time from the first photon (ks)")
    fig.savefig(OUT / "real_qpo_dynamic.png", dpi=110)
    plt.close(fig)


# ------------------------------------------------------------------ R3
def report(name, t, x, r):
    f = q.track(t, x)[0]
    limit = q.lower_limit(r)
    keep = r.amplitude > limit
    profile, error = q.fold(x, r.phase, keep)
    k = keep & inner(t)
    which = {int(a): int(b) for a, b in zip(*np.unique(r.component, return_counts=True))}
    print(f"   {name}: component {which}, amplitude {r.amplitude.mean():.2f}, scatter {r.amplitude_scatter.mean():.2f}, 3 sigma lower limit {limit:.2f}, "
          f"time above it {np.mean(keep):.0%}, median frequency {1e3 * np.median(r.frequency[keep]):.2f} mHz (periodogram {1e3 * np.median(f):.2f}), "
          f"rms difference {1e3 * rms((r.frequency - f)[k]):.2f} mHz, repeat scatter {1e3 * r.frequency_scatter[k].mean():.2f} mHz; "
          f"profile {profile.min():.1f} to {profile.max():.1f}, peak to peak {np.ptp(profile):.1f}, error of a bin {error.mean():.1f}")
    return dict(t=t, x=x, f=f, r=r, keep=keep, limit=limit, profile=profile, error=error)


def analyse(names, setting, repeats, tag, pool):
    out = {}
    for i, name in enumerate(names):
        t, x = q.segment(name)
        r = q.repeat([x], np.median(q.track(t, x)[0]), setting, repeats, tag + i, pool)[0]
        out[name] = report(name, t, x, r)
    return out


def r3_ceemd(pool):
    print("== R3: CEEMD with 10 fixed sifts, 1000 repeats")
    main = analyse(BEFORE, q.PAPER, number(1000), 30, pool)
    print("   with the default stopping rule, 100 repeats")
    analyse(BEFORE, q.DEFAULT, number(100), 35, pool)
    fig, ax = plt.subplots(2, 4, figsize=(16, 7), constrained_layout=True)
    for j, (name, m) in enumerate(main.items()):
        k = m["keep"]
        im = ax[0, j].scatter(m["t"][k] / 1e3, 1e3 * m["r"].frequency[k], c=m["r"].amplitude[k], s=2)
        ax[0, j].plot(m["t"] / 1e3, 1e3 * m["f"], "r", lw=1)
        ax[0, j].set(ylim=(0, 20), title=f"{name}: amplitude > {m['limit']:.1f} counts/s", xlabel="time (ks)", ylabel="frequency (mHz)")
        fig.colorbar(im, ax=ax[0, j], label="counts/s")
        ax[1, j].errorbar(PHASE, np.tile(m["profile"], 2), np.tile(m["error"], 2), fmt="o-", ms=3, lw=0.7)
        ax[1, j].set(xlabel="phase (cycles)", ylabel="counts/s")
    fig.savefig(OUT / "real_qpo_hht.png", dpi=110)
    plt.close(fig)
    return main


# ------------------------------------------------------------------ R4
def r4_noise(main, pool):
    print("== R4: the same analysis without a QPO (20 repeats per record)")
    rng = np.random.default_rng(4)
    for i, (name, m) in enumerate(main.items()):
        x, reference = m["x"], np.median(m["f"])
        for j, (kind, records) in enumerate((("Poisson", poisson(x.mean(), number(20), x.size, rng)), ("after the burst", q.quiet_records(name.lower(), x.size)))):
            rows = q.repeat(records, reference, q.PAPER, number(20), 40 + 2 * i + j, pool)
            own = np.mean([np.mean(r.amplitude > q.lower_limit(r)) for r in rows])
            passed = np.mean([np.mean(r.amplitude > m["limit"]) for r in rows])
            swing = [np.ptp(q.fold(y, r.phase, r.amplitude > 0)[0]) for r, y in zip(rows, records)]
            print(f"   {name}, {kind}, {len(records)} records: amplitude {spread([r.amplitude.mean() for r in rows])} counts/s, "
                  f"time above its own limit {own:.0%}, above the limit of the QPO {passed:.0%}, folded peak to peak {spread(swing)}")


# ------------------------------------------------------------------ R5
def r5_injection(main, pool):
    print("== R5: injected QPOs with the measured frequency track and profile (20 records, 20 repeats)")
    rng = np.random.default_rng(5)
    for i, (name, m) in enumerate(main.items()):
        records = inject(m["f"], m["x"].mean(), m["profile"], number(20), rng)
        rows = q.repeat(records, np.median(m["f"]), q.PAPER, number(20), 50 + i, pool)
        out = []
        for r, y in zip(rows, records):
            keep = r.amplitude > q.lower_limit(r)
            k = keep & inner(m["t"])
            e, s = (r.frequency - m["f"])[k], r.frequency_scatter[k]
            out.append((1e3 * e.mean(), 1e3 * rms(e), np.mean(abs(e) < s), np.mean(abs(e) < 3 * s), np.ptp(q.fold(y, r.phase, keep)[0])))
        bias, error, one, three, swing = np.mean(out, 0)
        print(f"   {name}: bias {bias:+.2f} mHz, rms error {error:.2f} mHz, truth within 1 / 3 scatters {one:.0%} / {three:.0%}, "
              f"folded peak to peak {swing:.1f} (injected {np.ptp(m['profile']):.1f})")


# ------------------------------------------------------------------ R6
def r6_bin_start(main, pool):
    print("== R6: the same photons, bins starting 0, 1/6, ... 5/6 of a bin later (60 repeats each)")
    for i, (name, m) in enumerate(main.items()):
        data = [q.segment(name, s) for s in range(q.SHIFTS)]
        n = min(x.size for _, x in data)
        records = [x[:n] for _, x in data]
        rows = q.repeat(records, np.median(m["f"]), q.PAPER, number(60), 60 + i, pool)
        limits = np.array([q.lower_limit(r) for r in rows])
        f = np.array([r.frequency for r in rows])
        keep = np.all([r.amplitude > v for r, v in zip(rows, limits)], axis=0) & inner(m["t"][:n])
        swing = [np.ptp(q.fold(x, r.phase, r.amplitude > v)[0]) for x, r, v in zip(records, rows, limits)]
        medians = 1e3 * np.median(f[:, keep], axis=1)
        reference = m["f"][:n]
        print(f"   {name}: 3 sigma lower limits {np.round(limits, 1).tolist()}, median frequency {medians.min():.2f} to {medians.max():.2f} mHz, "
              f"spread of the frequency of a sample {1e3 * np.sqrt(np.mean(f.var(0, ddof=1)[keep])):.2f} mHz (repeat scatter {1e3 * np.mean([r.frequency_scatter[keep].mean() for r in rows]):.2f}), "
              f"peak to peak {min(swing):.1f} to {max(swing):.1f}, rms difference from the periodogram: one start {1e3 * rms((f - reference)[:, keep]):.2f}, mean of six {1e3 * rms((f.mean(0) - reference)[keep]):.2f} mHz")


# ------------------------------------------------------------------ R7
def r7_late(main, pool):
    print("== R7: the QPO that comes back. Which setting? (injections, 20 records, 20 repeats)")
    rng = np.random.default_rng(7)
    for i, name in enumerate(LATE):
        t, x = q.segment(name)
        f = q.track(t, x)[0]
        records = inject(f, x.mean(), main[name.split()[0]]["profile"], number(20), rng)
        for j, (label, setting) in enumerate((("10 sifts, noise 0.2", q.PAPER), ("default rule, noise 0.2", q.DEFAULT), ("default rule, noise 1.0", q.WIDE))):
            rows = q.repeat(records, np.median(f), setting, number(20), 70 + 3 * i + j, pool)
            e = 1e3 * np.array([(r.frequency - f)[inner(t)] for r in rows])
            print(f"   {name}, {label}: bias {e.mean():+.2f} mHz, rms error {rms(e):.2f} mHz")
    print("   default rule, noise 1.0, 1000 repeats, before the burst and late")
    names = [n for late in LATE for n in (late.split()[0], late)]
    out = analyse(names, q.WIDE, number(1000), 80, pool)
    for i, name in enumerate(names):
        x, r = out[name]["x"], out[name]["r"]
        noise = np.concatenate([v.amplitude for v in q.repeat(poisson(x.mean(), number(20), x.size, rng), np.median(out[name]["f"]), q.WIDE, number(20), 90 + i, pool)])
        level = np.percentile(noise, 95)
        print(f"   {name}: Poisson amplitude mean {noise.mean():.2f}, 95% level {level:.2f} counts/s, the QPO is above it {np.mean(r.amplitude > level):.0%} of the time")
    fig, ax = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for a, late in zip(ax, LATE):
        for name, mark in ((late.split()[0], "o-"), (late, "s-")):
            p = out[name]["profile"]
            a.errorbar(PHASE, np.tile(p - p.mean(), 2), np.tile(out[name]["error"], 2), fmt=mark, ms=3, lw=0.7, label="after the quiet interval" if name == late else "before the burst")
        a.set(title=late.split()[0], xlabel="phase (cycles)", ylabel="counts/s, mean removed")
        a.legend()
    fig.savefig(OUT / "real_qpo_late.png", dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    r1_light_curves()
    r2_periodogram()
    with q.workers() as pool:
        results = r3_ceemd(pool)
        r4_noise(results, pool)
        r5_injection(results, pool)
        r6_bin_start(results, pool)
        r7_late(results, pool)
    print("figures ->", OUT)
