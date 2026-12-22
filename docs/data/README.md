# XMM-Newton light curves of 4U 1636-53

`4u1636_lightcurves.npz` holds the four light curves used in [real_mhz_qpo.md](../real_mhz_qpo.md) (繁體中文: [real_mhz_qpo.zh-TW.md](../real_mhz_qpo.zh-TW.md)).

| key | content |
|---|---|
| `obs1` ... `obs4` | counts per bin of 4/3 s, shape (6, bins): the same photons in bins that start 0, 1/6, ... 5/6 of a bin after the first photon |
| `obs1_start` ... | start of the first bin (row 0), MJD in TDB at the solar-system barycentre |
| `obs1_delay` ... | the barycentric correction at the start and at the end of the observation, in seconds |

They are made by [`xmm_lightcurves.py`](../xmm_lightcurves.py) from the public EPIC-pn timing-mode event files of the HEASARC archive
(no login). The event files are not in the repository: they add up to 1.7 GB, and GitHub refuses files above 100 MB.

| | observation | event file under `https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/` | size | SHA-256 |
|---|---|---|---|---|
| Obs1 | 0500350301 | `0500350301/PPS/P0500350301PNS003TIEVLI0000.FTZ` | 354.5 MB | `80a4fb65d701656e3ab348bb7955ef9c36f92e4150371a50a32765bb6fb2b1b1` |
| Obs2 | 0500350401 | `0500350401/PPS/P0500350401PNS003TIEVLI0000.FTZ` | 551.3 MB | `4f3f95d69aebde9088fad86205d2a1abd3f9e2509b635d63c8d05f9630fd27cf` |
| Obs3 | 0606070101 | `0606070101/PPS/P0606070101PNS001TIEVLI0000.FTZ` | 307.3 MB | `02e121f1b169b923d1c1325337a36e6c59d7e772a574574043ee1e5b06f9aa85` |
| Obs4 | 0606070301 | `0606070301/PPS/P0606070301PNS001TIEVLI0000.FTZ` | 480.9 MB | `5e543fc4357c804773b455ac9323df42a1083ad4c04ca9d36c66535362031543` |

To make the light curves again, download the four files into one directory and run

```powershell
pip install astropy
python docs/xmm_lightcurves.py DIRECTORY
```

The archive reprocesses its data from time to time; a file with another checksum gives slightly different counts.

Based on observations obtained with XMM-Newton, an ESA science mission with instruments and contributions directly
funded by ESA Member States and NASA.
