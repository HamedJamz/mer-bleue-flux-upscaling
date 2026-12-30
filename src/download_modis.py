"""
Step 0b - Download the MODIS subsets around the Mer Bleue tower from the ORNL DAAC
TESViS Global Subsets Tool REST API (https://modis.ornl.gov/data/modis_webservice.html).

  MOD13Q1 v061 (250 m, 16-day): NDVI, EVI, NIR and MIR (band 7) reflectance, pixel reliability
  MCD12Q1 v061 (500 m, yearly): LC_Type1 (IGBP)

A 10 km x 10 km window (5 km each side, in rows and columns of the sinusoidal grid) for
2000-2020. On the ground this window is a parallelogram: it covers every pixel centre within
3.4 km of the tower, but only 80 % of those within 5 km. A complete 5 km disc needs KM = 7. The API returns at most 10 dates per
request, so the dates are fetched in chunks. Output: the two JSON files read by preprocess.py.

Usage:
  python src/download_modis.py OUT_DIR
"""

import json
import os
import sys
import time

import requests

API = "https://modis.ornl.gov/rst/api/v1"
LAT, LON, KM = 45.4094, -75.5186, 5
FIRST, LAST = "A2000001", "A2020366"
MOD13Q1_BANDS = ["250m_16_days_NDVI", "250m_16_days_EVI", "250m_16_days_NIR_reflectance",
                 "250m_16_days_MIR_reflectance", "250m_16_days_pixel_reliability"]


def get(url, params, tries=6):
    for t in range(tries):
        try:
            r = requests.get(url, params=params, headers={"Accept": "application/json"}, timeout=120)
            if r.ok:
                return r.json()
        except requests.RequestException:
            pass
        time.sleep(3 * (t + 1))
    raise RuntimeError(f"failed: {url} {params}")


def subset(product, band):
    dates = get(f"{API}/{product}/dates", {"latitude": LAT, "longitude": LON})["dates"]
    dates = [d["modis_date"] for d in dates if FIRST <= d["modis_date"] <= LAST]
    out = {"meta": None, "subset": [], "errors": []}
    for i in range(0, len(dates), 10):
        chunk = dates[i:i + 10]
        r = get(f"{API}/{product}/subset", {"latitude": LAT, "longitude": LON, "band": band,
                                           "startDate": chunk[0], "endDate": chunk[-1],
                                           "kmAboveBelow": KM, "kmLeftRight": KM})
        if out["meta"] is None:
            out["meta"] = {k: v for k, v in r.items() if k != "subset"}
        out["subset"] += [{"d": s["calendar_date"], "m": s["modis_date"], "v": s["data"]} for s in r["subset"]]
        print(f"{product} {band}: {min(i + 10, len(dates))}/{len(dates)} dates", flush=True)
    return out


def main(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "mer_modis_MCD12Q1__LC_Type1.json"), "w") as f:
        json.dump(subset("MCD12Q1", "LC_Type1"), f)
    pack = {f"MOD13Q1|{b}": subset("MOD13Q1", b) for b in MOD13Q1_BANDS}
    with open(os.path.join(out_dir, "mer_modis_MOD13Q1_pack.json"), "w") as f:
        json.dump(pack, f)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
