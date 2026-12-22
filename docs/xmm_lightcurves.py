"""Makes docs/data/4u1636_lightcurves.npz from the XMM-Newton event files (docs/data/README.md says where they are).

    pip install astropy
    python docs/xmm_lightcurves.py DIRECTORY_WITH_THE_FOUR_FTZ_FILES [OUT.npz]

EPIC-pn timing mode, single and double events (PATTERN <= 4), 0.8-11 keV, the ten neighbouring columns with the most
counts. Every arrival time is corrected to the solar-system barycentre, then binned to 4/3 s, six times: the bins
start 0, 1/6, ... 5/6 of a bin after the first photon.

The delay is that of the Earth's centre. XMM-Newton is at most about 0.4 light seconds from it, 0.3% of a QPO cycle; the
SAS task barycen uses the orbit file and does not have this error.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

DT = 4 / 3  # s
SHIFTS = 6
FILES = {
    "obs1": "P0500350301PNS003TIEVLI0000.FTZ",
    "obs2": "P0500350401PNS003TIEVLI0000.FTZ",
    "obs3": "P0606070101PNS001TIEVLI0000.FTZ",
    "obs4": "P0606070301PNS001TIEVLI0000.FTZ",
}


def barycentric_delay(seconds, mjdref, ra, dec):
    """Seconds to add to a TT time at the Earth's centre: light travel time to the barycentre, plus TDB - TT."""
    from astropy import units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False  # the Earth's centre needs no Earth orientation
    centre = EarthLocation.from_geocentric(0, 0, 0, unit=u.m)
    t = Time(mjdref, np.asarray(seconds) / 86400, format="mjd", scale="tt", location=centre)
    travel = t.light_travel_time(SkyCoord(ra, dec, unit="deg"), "barycentric").sec
    return travel + ((t.tdb.jd1 - t.tt.jd1) + (t.tdb.jd2 - t.tt.jd2)) * 86400


def read_events(path):
    """Sorted arrival times (TT seconds from MJDREF) of the selected events, MJDREF, and the source position."""
    from astropy.io import fits

    with fits.open(path) as h:
        d, mjdref = h["EVENTS"].data, h["EVENTS"].header["MJDREF"]
        ra, dec = h[0].header["RA_OBJ"], h[0].header["DEC_OBJ"]
        time, column, energy, pattern = (np.array(d[k]) for k in ("TIME", "RAWX", "PI", "PATTERN"))
    good = (pattern <= 4) & (energy >= 800) & (energy <= 11000)
    per_column = np.bincount(column[good], minlength=65)
    first = int(np.argmax(np.convolve(per_column, np.ones(10, int), "valid")))
    return np.sort(time[good & (column >= first) & (column <= first + 9)]), mjdref, ra, dec


def bin_counts(times):
    """Counts per bin of DT, one row for each start of the bins (0, 1/6, ... of a bin after the first photon)."""
    n = int((times[-1] - times[0]) // DT) - 1
    return np.array([np.histogram(times, bins=times[0] + DT * (np.arange(n + 1) + s / SHIFTS))[0] for s in range(SHIFTS)])


def light_curve(path):
    """(counts, start as MJD in TDB, delay at the start in s, delay at the end in s) of one event file."""
    times, mjdref, ra, dec = read_events(path)
    grid = np.arange(times[0] - 60, times[-1] + 120, 60.0)  # the delay is smooth: one value a minute is enough
    delay = np.interp(times, grid, barycentric_delay(grid, mjdref, ra, dec))
    corrected = times + delay
    return bin_counts(corrected), mjdref + corrected[0] / 86400, delay[0], delay[-1]


def main(directory, out):
    data = {}
    for obs, name in FILES.items():
        path = next(pathlib.Path(directory).rglob(name))
        counts, start, first, last = light_curve(path)
        print(f"{obs}: {counts.shape[1]} bins, start MJD(TDB) {start:.5f}, delay {first:.2f} s to {last:.2f} s")
        data |= {obs: counts.astype(np.uint16), f"{obs}_start": start, f"{obs}_delay": np.array([first, last])}
    np.savez_compressed(out, **data)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else pathlib.Path(__file__).parent / "data" / "4u1636_lightcurves.npz")
