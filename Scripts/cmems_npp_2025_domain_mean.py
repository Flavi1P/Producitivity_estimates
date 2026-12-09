"""
Domain-mean monthly CbPM NPP for one year (2024 or 2025) from the CMEMS 3D
BGC weekly files.

Same processing as the 2015-2023 chain (cmems_3d_cbpm.py ->
cmems_npp_timeseries.py), applied to the 2025 weekly files:
  weekly -> monthly mean (by timestamp month), bbp -> Cphyto, chl/Cphyto onto
  0..199 m, mid-month clear-sky daily PAR, cbpm_argo per 0.25 deg cell, then
  spatial mean / std / p10 / p90 of npp_int over the study domain.

Input:  Data/Raw/2025_NA/2025_NA/cmems_obs-mob_glo_bgc-chl-poc_my_0.25deg_P7D-m_*.nc
        (2025-02-05..2025-10-29; lon -42.875..-12.125, lat 55.125..64.875)
Output: Output/cmems_npp_timeseries_domain_mean_2025.csv
        (same columns as Output/cmems_npp_timeseries_domain_mean.csv)

Caveat: the 2025 extract stops at -12.125 E, so the domain's eastern
2 degrees (-12..-10) are absent for 2025.

Run (repo root, cmts_learn_olci env — h5py, see cmems_3d_cbpm_float_matchup):
    python Scripts/cmems_npp_2025_domain_mean.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "Scripts"))
from cbpm_py.cbpm_argo import cbpm_argo  # noqa: E402
from cmems_3d_cbpm import (  # noqa: E402
    bbp_to_cphyto, daily_par_from_noon, interp_profile_to_1m)
from cmems_3d_cbpm_float_matchup import MODEL_GLOB  # noqa: E402

DATA_DIRS = {2024: REPO_ROOT / "Data" / "Raw" / "2024",
             2025: REPO_ROOT / "Data" / "Raw" / "2025_NA" / "2025_NA"}
LON_MIN, LON_MAX = -40.0, -10.0
LAT_MIN, LAT_MAX = 58.0, 65.0


def load_domain(files):
    """Read chl/bbp/PAR (time, depth<=200, lat, lon) inside the domain box
    with h5py, slicing on read (the 2024 files are global). Fill 99999 -> NaN."""
    out = {k: [] for k in ("time", "chl", "bbp", "PAR")}
    for f in files:
        with h5py.File(f, "r") as h:
            depth = h["depth"][:].astype(np.float32)
            lat, lon = h["latitude"][:], h["longitude"][:]
            iz = np.where(depth <= 200)[0]
            ia = np.where((lat >= LAT_MIN) & (lat <= LAT_MAX))[0]
            ib = np.where((lon >= LON_MIN) & (lon <= LON_MAX))[0]
            zs = slice(iz[0], iz[-1] + 1)
            as_ = slice(ia[0], ia[-1] + 1)
            bs = slice(ib[0], ib[-1] + 1)
            out["time"].append(h["time"][:].astype(float))   # h since 1950
            for k in ("chl", "bbp", "PAR"):
                a = h[k][:, zs, as_, bs].astype(np.float32)
                a[a >= 9.9e4] = np.nan
                out[k].append(a)
    t = pd.Timestamp("1950-01-01") + pd.to_timedelta(
        np.concatenate(out["time"]), unit="h")
    return (pd.DatetimeIndex(t), depth[zs], lat[as_], lon[bs],
            *(np.concatenate(out[k]) for k in ("chl", "bbp", "PAR")))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", type=int, default=2025, choices=sorted(DATA_DIRS))
    year = ap.parse_args(argv).year
    out_csv = REPO_ROOT / "Output" / f"cmems_npp_timeseries_domain_mean_{year}.csv"

    files = sorted(DATA_DIRS[year].glob(MODEL_GLOB))
    print(f"{year}: {len(files)} weekly files")
    times, depth, lats, lons, chl, bbp, par = load_domain(files)
    yr = times.year == year          # guard against spill-over weeks
    times, chl, bbp, par = times[yr], chl[yr], bbp[yr], par[yr]

    months = times.to_period("M")
    cache: dict = {}
    rows = []
    for m in months.unique():
        sel = months == m
        with np.errstate(invalid="ignore"):
            chl_m = np.nanmean(chl[sel], axis=0)        # (z, lat, lon)
            cph_m = bbp_to_cphyto(np.nanmean(bbp[sel], axis=0))
            par_m = np.nanmean(par[sel][:, 0], axis=0)  # surface
        t = m.to_timestamp()
        vals = []
        for a, lat in enumerate(lats):
            for b in range(len(lons)):
                irr = daily_par_from_noon(float(par_m[a, b]), float(lat), t, cache)
                if not np.isfinite(irr):
                    continue
                chl_z = interp_profile_to_1m(chl_m[:, a, b], depth)
                cph_z = interp_profile_to_1m(cph_m[:, a, b], depth)
                if not (np.isfinite(chl_z[0]) and np.isfinite(cph_z[0])):
                    continue
                pp_z, *_ = cbpm_argo(chl_z.copy(), cph_z.copy(), irr,
                                     int(t.year), int(t.month), int(t.day),
                                     float(lat))
                vals.append(float(np.nansum(pp_z)))
        v = np.asarray(vals)
        row = dict(date=t.date(), n_cells=v.size)
        if v.size:
            row.update(npp_int_mean=round(float(v.mean()), 3),
                       npp_int_std=round(float(v.std()), 3),
                       npp_int_p10=round(float(np.percentile(v, 10)), 3),
                       npp_int_p90=round(float(np.percentile(v, 90)), 3))
        rows.append(row)
        print(f"{m}: {v.size} cells, mean {row.get('npp_int_mean')}")

    cols = ["date", "npp_int_mean", "npp_int_std", "npp_int_p10",
            "npp_int_p90", "n_cells"]
    pd.DataFrame(rows).reindex(columns=cols).to_csv(out_csv, index=False)
    print(f"Wrote {out_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
