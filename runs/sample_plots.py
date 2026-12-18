"""Render craterstats plots (PNG) for a few representative circles of a finished run.

Circles are picked at evenly spaced quantiles of the fitted age (one fit chosen
with --method/--dmin), skipping polar circles and fits with few craters, so the
sample spans young to old terrain. Plots go to figures/fit_samples/<run>/.

Usage:
    python runs/sample_plots.py RUN_NAME --fit-args "-p type=c-fit,range=[1,10],resurf=1" [--n 10]
"""
import argparse
import re
import shlex
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def select_circles(agg_csv, n=10, method=None, dmin=None, min_n=10, max_abs_lat=80):
    """Return rows of `agg_csv` at n evenly spaced age quantiles (one fit per circle)."""
    df = pd.read_csv(agg_csv)
    if method is None:  # default: the first fit listed for the run
        method, dmin = df.Method.iloc[0], df.d_min.iloc[0]
    df = df[(df.Method == method) & np.isclose(df.d_min, dmin if dmin is not None else df.d_min)]
    df = df[(df.N >= min_n) & (df.centroid_lat.abs() < max_abs_lat)].sort_values("Age").reset_index(drop=True)
    idx = np.unique(np.round(np.linspace(0.03, 0.97, n) * (len(df) - 1)).astype(int))
    return df.iloc[idx]


def craterstats_png(scc, out_prefix, fit_args, chronology="marsneukumivanov", title=None, formats="png"):
    lat, lon = re.search(r"lat([-+0-9.]+)_lon([-+0-9.]+?)\.scc$", str(scc)).groups()
    title = title or f"{float(lat):.1f}N, {float(lon):.1f}E"
    cmd = (["craterstats", "-o", str(out_prefix) + ".fit", "-title", title, "-pr", "cumul",
            "-cs", chronology, "-p", f"source={scc},psym=sq"]
           + shlex.split(fit_args) + ["-f"] + formats.split())
    return subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="run name, e.g. resurf_dense (reads runs/<run>/agg.csv, tiles_<run>/)")
    ap.add_argument("--fit-args", required=True, help="the craterstats -p fit arguments used for the run")
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--agg", help="override aggregated table path")
    ap.add_argument("--tiles", help="override .scc directory")
    ap.add_argument("--out", help="override output directory")
    a = ap.parse_args()

    agg = Path(a.agg or ROOT / "runs" / a.run / "agg.csv")
    tiles = Path(a.tiles or ROOT / f"tiles_{a.run}")
    out = Path(a.out or ROOT / "figures" / "fit_samples" / a.run)
    out.mkdir(parents=True, exist_ok=True)

    sel = select_circles(agg)
    jobs = []
    with ThreadPoolExecutor(max_workers=10) as ex:
        for _, r in sel.iterrows():
            name = f"age{r.Age:04.2f}Ga_{r.tile_id}"
            scc = tiles / f"circle_{r.tile_id}.scc"
            jobs.append((name, ex.submit(craterstats_png, scc, out / name, a.fit_args)))
    for name, j in jobs:
        res = j.result()
        print(("ok   " if res.returncode == 0 else "FAIL ") + name + ("" if res.returncode == 0 else res.stderr[-300:]))


if __name__ == "__main__":
    main()
