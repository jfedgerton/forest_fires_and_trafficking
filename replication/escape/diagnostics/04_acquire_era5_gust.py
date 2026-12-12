"""
04_acquire_era5_gust.py
=======================
Downloads ERA5 DAILY MAXIMUM 10 m wind gust over Brazil, 2012-2024, for the
wind second-instrument test (approaches log, 2026-12-12).

WHY. The first wind test used quarterly averages of daily-MEAN wind from the
archived pre-2026 panel (ends 2020). Fire escape is driven by a few gusty days
while a fire is burning, which a quarterly mean of daily means washes out. The
proper test needs daily gust maxima, later matched to MCD64A1 burn dates.

SOURCE. CDS dataset "derived-era5-single-levels-daily-statistics", variable
"10m_wind_gust_since_previous_post_processing", daily_statistic
"daily_maximum", 1-hourly frequency, UTC, 0.25 deg, Brazil bounding box (same
box as code/01_acquire_era5.py). One request per year (~40 MB each).

QUEUE. Same resumable pattern as code/01_acquire_era5.py: at most two requests
in flight, request ids stored in a state file, re-run until it prints ALL DONE.

CREDENTIALS. CDS_API_KEY in the environment, else the "key:" line of
~/.cdsapirc. Never commit a key.

Outputs: $GUST_OUT (default era5_gust/) / fg10_dmax_<year>.nc
Seed: 123 (no randomness used)
"""

import json
import logging
import os
import sys
import time

import numpy as np

np.random.seed(123)

OUT = os.environ.get("GUST_OUT", "era5_gust")
os.makedirs(OUT, exist_ok=True)
STATE = os.path.join(OUT, "gust_requests.json")
LOGF = os.path.join(OUT, "04_acquire_era5_gust.log")
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                    handlers=[logging.FileHandler(LOGF), logging.StreamHandler(sys.stdout)])
log = logging.getLogger(__name__)

from ecmwf.datastores import Client   # noqa: E402

DATASET = "derived-era5-single-levels-daily-statistics"
VARIABLE = "10m_wind_gust_since_previous_post_processing"
AREA = [5.5, -74, -34, -32]           # Brazil bounding box, as in 01_acquire_era5.py
YEARS = list(range(2012, 2025))
MAX_INFLIGHT = 2
ALL_MONTHS = [f"{m:02d}" for m in range(1, 13)]
ALL_DAYS = [f"{d:02d}" for d in range(1, 32)]
MIN_BYTES = 5_000_000                 # a full year is ~40 MB; anything tiny is a failed file

# Test mode: one month only, to validate the request before queueing 13 years.
TEST = os.environ.get("GUST_TEST") == "1"

API_KEY = os.environ.get("CDS_API_KEY")
if not API_KEY:
    rc = os.path.expanduser("~/.cdsapirc")
    if os.path.exists(rc):
        for line in open(rc):
            if line.strip().startswith("key:"):
                API_KEY = line.split(":", 1)[1].strip()
if not API_KEY:
    sys.exit("No CDS key: set CDS_API_KEY or put a 'key:' line in ~/.cdsapirc")


def req(year, months):
    return {"product_type": "reanalysis", "variable": [VARIABLE],
            "year": str(year), "month": months, "day": ALL_DAYS,
            "daily_statistic": "daily_maximum", "time_zone": "utc+00:00",
            "frequency": "1_hourly", "area": AREA}


def good(path, min_bytes):
    if not os.path.exists(path) or os.path.getsize(path) < min_bytes:
        return False
    try:
        import xarray as xr
        with xr.open_dataset(path) as ds:
            if len(ds.data_vars) == 0:
                return False
            v = ds[list(ds.data_vars)[0]]
            # Plausibility: gusts in m/s, non-negative, below 80 m/s
            vmin, vmax = float(v.min()), float(v.max())
            if vmin < 0 or vmax > 80:
                log.error("%s implausible gust range %.2f-%.2f", path, vmin, vmax)
                return False
        return True
    except Exception as e:
        log.error("%s unreadable: %s", path, str(e)[:80])
        return False


targets = []
if TEST:
    targets.append(("fg10_dmax_2016_09", os.path.join(OUT, "fg10_dmax_2016_09_TEST.nc"),
                    req(2016, ["09"]), 100_000))
else:
    for y in YEARS:
        targets.append((f"fg10_dmax_{y}", os.path.join(OUT, f"fg10_dmax_{y}.nc"),
                        req(y, ALL_MONTHS), MIN_BYTES))

client = Client(url="https://cds.climate.copernicus.eu/api", key=API_KEY)
state = json.load(open(STATE)) if os.path.exists(STATE) else {}

inflight = 0
for key, path, _, minb in targets:
    rid = state.get(key)
    if not rid:
        continue
    try:
        remote = client.get_remote(rid)
        status = remote.status
    except Exception as e:
        log.error("%s: poll failed (%s) - clearing so it resubmits", key, str(e)[:80])
        state.pop(key, None)
        continue
    if status == "successful":
        remote.download(path)
        log.info("%s DOWNLOADED (%.1f MB)", key, os.path.getsize(path) / 1e6)
        state.pop(key, None)
    elif status in ("failed", "rejected"):
        log.info("%s %s - will resubmit on a later run", key, status)
        state.pop(key, None)
    else:
        log.info("%s in flight: %s", key, status)
        inflight += 1

for key, path, request, minb in targets:
    if inflight >= MAX_INFLIGHT:
        break
    if key in state or good(path, minb):
        continue
    try:
        remote = client.submit(DATASET, request)
        state[key] = remote.request_id
        log.info("submitted %s -> %s", key, remote.request_id)
        inflight += 1
        time.sleep(5)
    except Exception as e:
        log.error("submit %s failed: %s", key, str(e)[:200])

json.dump(state, open(STATE, "w"))
remaining = [k for k, p, _, mb in targets if not good(p, mb)]
if remaining:
    log.info("remaining: %d (%s)", len(remaining), ", ".join(remaining))
    log.info("re-run this script until it prints ALL DONE")
else:
    log.info("ALL DONE")
    print("ALL DONE")
