"""Crater model ages per geologic unit of the Tanaka et al. (2014) global map (SIM 3292).

Instead of circles, count craters inside the mapped unit outlines and fit them with craterstats:
  * per unit  (all polygons of one unit merged, 44 units)
  * per polygon (each of the 1,311 map polygons)
Crater selection: crater centre inside the polygon (not buffered: the outlines are 1:20M, have up to
175k vertices and many holes, and for areas this large the rim-overlap correction is small).
Area: the map's spherical polygon area (SphArea_km). Three buffered=0 Poisson fits per count, each as
its own craterstats call (an empty range fails the whole call):
  all = 1-362 km, small = 1-3 km, large = 5-362 km.
The map's assigned epoch is turned into an age range with the Michael (2013) epoch densities under
the Neukum-Ivanov chronology (computed by craterstats).

    .venv/bin/python experiments/unit_ages.py            # build counts, fit, write CSVs + figures
Counts are written as .diam files (area + diameters).
Outputs in experiments/unit_ages/: unit_ages.csv, polygon_ages.csv, unit_ages.png, polygon_age_map*.png
"""
import csv
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "experiments/unit_ages"
GEOL = ROOT / "data/geology/SIM3292_MarsGlobalGeologicGIS_20M/SIM3292_Shapefiles/SIM3292_Global_Geology.shp"
CATALOG = ROOT / "Catalog_Mars_Release_2020_1kmPlus_FullMorphData.csv"
A_EQUAT, B_POLAR = 3396.19, 3376.20
FITS = {"all": "1,362", "small": "1,3", "large": "5,362"}
MIN_N = {"all": 10, "small": 10, "large": 5}   # skip fits with fewer craters in range
JOBS = int(os.environ.get("JOBS", 28))
CRATERSTATS = shutil.which("craterstats") or str(ROOT / ".venv/bin/craterstats")

# ---------- map epochs -> age ranges ----------

def epoch_bounds():
    """Base ages (Ga) of the Mars epochs (Michael 2013 densities) under Neukum-Ivanov, via craterstats."""
    import craterstats as cst
    import craterstats.gm as gm
    src = gm.read_textstructure(os.path.join(os.path.dirname(cst.__file__), "config/functions.txt"))
    cs = next(c for c in src["chronology_system"] if c["name"] == "Mars, Neukum-Ivanov (2001)")
    e = cst.Epochs(src, "Mars, Michael (2013)", cst.Productionfn(src, cs["pf"]), cst.Chronologyfn(src, cs["cf"]))
    t = [float(x) for x in e.time]  # [0, base lA, base mA, base eA, base lH, base eH, base lN, base mN]
    return {"lA": (0, t[1]), "mA": (t[1], t[2]), "eA": (t[2], t[3]), "lH": (t[3], t[4]),
            "eH": (t[4], t[5]), "lN": (t[5], t[6]), "mN": (t[6], t[7]), "eN": (t[7], 4.1)}


def unit_epoch_range(unit, eb):
    """Age range (Ga) implied by the unit symbol: e.g. lHv -> Late Hesperian, AHi -> Amazonian-Hesperian."""
    period = {"A": (0, eb["eA"][1]), "H": (eb["lH"][0], eb["eH"][1]), "N": (eb["lN"][0], 4.1)}
    if unit[0] in "eml" and unit[1] in "AHN":
        return eb[unit[:2]]
    if len(unit) > 1 and unit[1] in "AHN" and unit[0] in "AHN":     # two-period unit, e.g. AH, HN, AN
        lo, hi = period[unit[0]], period[unit[1]]
        return (min(lo[0], hi[0]), max(lo[1], hi[1]))
    return period[unit[0]]

# ---------- build counts ----------

def load_craters():
    c = pd.read_csv(CATALOG, usecols=["LAT_CIRC_IMG", "LON_CIRC_IMG", "DIAM_CIRC_IMG"]).dropna()
    c["lon180"] = (c.LON_CIRC_IMG + 180) % 360 - 180
    return gpd.GeoDataFrame(c, geometry=gpd.points_from_xy(c.lon180, c.LAT_CIRC_IMG), crs=None)


def write_diam(path, area, craters):
    """craterstats .diam file: explicit area + diameters. (An .scc would make craterstats recompute the
    area from the outline, and the unit outlines are multi-part with holes.)"""
    rows = [f"{d:.6f} 1" for d in craters.DIAM_CIRC_IMG]
    path.write_text("\n".join([f"area={area:.6f}", "crater={diameter,fraction", *rows, "}"]) + "\n")


def build(geol, craters):
    hit = gpd.sjoin(craters, geol[["OBJECTID", "Unit", "geometry"]], predicate="within", how="inner")
    hit = hit[~hit.index.duplicated()]  # a point on a shared edge: keep one polygon
    print(f"craters assigned to a polygon: {len(hit):,} of {len(craters):,}")
    jobs = []
    for kind, key in (("unit", "Unit"), ("polygon", "OBJECTID")):
        d = OUT / kind / "diam"
        d.mkdir(parents=True, exist_ok=True)
        for k, g in geol.groupby(key):
            name = f"{kind}_{k}"
            cr = hit[hit[key] == k]
            write_diam(d / f"{name}.diam", g.SphArea_km.sum(), cr)
            for fit, rng in FITS.items():
                lo, hi = map(float, rng.split(","))
                n = int(((cr.DIAM_CIRC_IMG >= lo) & (cr.DIAM_CIRC_IMG <= hi)).sum())
                jobs.append(dict(kind=kind, key=k, unit=g.Unit.iloc[0], fit=fit, n_in_range=n,
                                 area=g.SphArea_km.sum(), src=d / f"{name}.diam", name=name))
    return pd.DataFrame(jobs)

# ---------- fit ----------

def read_fit_csv(path):
    with open(path, newline="") as f:
        r = csv.reader(f)
        next(r, None); next(r, None)
        header = next(r)
        row = next(r)
    full = {}
    for k, v in zip(header, row):
        full.setdefault(k, v)
    return {k: float(full[k]) for k in ("N", "Age", "Age-", "Age+", "N(1)")}


def fit_one(job):
    if job["n_in_range"] < MIN_N[job["fit"]]:
        return {}
    fdir = OUT / job["kind"] / "fits"
    prefix = fdir / f"{job['name']}_{job['fit']}.fit"
    csvp = Path(str(prefix)[:-4] + ".csv")
    if not csvp.exists():
        cmd = [CRATERSTATS, "-o", str(prefix), "-pr", "cumul", "-cs", "neukumivanov",
               "-p", f"source={job['src']},psym=sq",
               "-p", f"type=poisson,range=[{FITS[job['fit']]}],buffered=0", "-f", "csv"]
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode or not csvp.exists():
            return {"error": (p.stderr or p.stdout).strip().splitlines()[-1:]}
    return read_fit_csv(csvp)


def fit_all(jobs):
    for kind in jobs.kind.unique():
        (OUT / kind / "fits").mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(JOBS) as ex:
        res = list(ex.map(fit_one, jobs.to_dict("records")))
    out = pd.concat([jobs.drop(columns="src"), pd.DataFrame(res, index=jobs.index)], axis=1)
    if "error" in out:
        bad = out[out.error.notna()]
        print(f"failed fits: {len(bad)}", bad[["name", "fit", "error"]].head().to_string() if len(bad) else "")
    return out

# ---------- figures ----------

def unit_figure(units, eb, path):
    """Per unit: fitted ages (all / small / large) against the age range of the map's assigned epoch."""
    w = units.pivot(index="unit", columns="fit", values=["Age", "Age-", "Age+", "N"])
    order = sorted(w.index, key=lambda u: (np.mean(unit_epoch_range(u, eb)), u))
    fig, ax = plt.subplots(figsize=(15, 7), constrained_layout=True)
    x = np.arange(len(order))
    for name, (lo, hi) in eb.items():
        ax.axhspan(lo, hi, color="0.92" if name[1] != "H" else "0.85", zorder=0)
        ax.text(len(order) - 0.4, (lo + hi) / 2, name, va="center", fontsize=8, color="0.4")
    for i, u in enumerate(order):
        lo, hi = unit_epoch_range(u, eb)
        ax.add_patch(plt.Rectangle((i - 0.4, lo), 0.8, hi - lo, color="#9ecae1", alpha=0.6, zorder=1, lw=0))
    style = {"all": ("k", "o", "all craters 1–362 km"), "small": ("#d95f02", "v", "1–3 km only"),
             "large": ("#1b9e77", "^", "≥5 km only")}
    for dx, (fit, (c, m, lab)) in zip((-0.2, 0, 0.2), style.items()):
        if ("Age", fit) not in w:
            continue
        a, lo, hi = (w[(k, fit)].reindex(order).values for k in ("Age", "Age-", "Age+"))
        ax.errorbar(x + dx, a, yerr=[a - lo, hi - a], fmt=m, color=c, ms=5, lw=1, label=lab, zorder=3)
    ax.set_xticks(x, order, rotation=90, fontsize=9)
    ax.set_xlim(-0.7, len(order) - 0.3)
    ax.set_ylim(0, 4.2)
    ax.set_ylabel("Model age (Ga, Neukum-Ivanov)")
    ax.add_patch(plt.Rectangle((0, 0), 0, 0, color="#9ecae1", alpha=0.6, label="age range of map epoch"))
    ax.legend(loc="lower right", fontsize=9)
    ax.set_title("Crater model age per geologic unit (Tanaka et al. 2014) vs the unit's mapped epoch; "
                 "units sorted by mapped epoch. Epoch bands: Michael (2013) densities → Neukum-Ivanov ages", fontsize=11)
    fig.savefig(path, dpi=130)
    print("wrote", path)


def polygon_maps(geol, polys, path):
    sys.path.insert(0, str(ROOT / "figures"))
    from make_heatmap import style_map
    p = polys.pivot(index="key", columns="fit", values="Age")
    g = geol.merge(p, left_on="OBJECTID", right_index=True, how="left")
    g["diff"] = g.get("large") - g.get("small")
    for col, cmap, lo, hi, lab, fname in (
            ("all", "magma", 0, 4, "Model age, all craters 1–362 km (Ga)", path),
            ("diff", "RdBu_r", -2, 2, "Age(≥5 km) − age(1–3 km)  (Ga; red = small craters lost)",
             path.with_name(path.stem + "_small_vs_large.png"))):
        fig, ax = plt.subplots(figsize=(14, 7.4), constrained_layout=True)
        style_map(ax)
        g[g[col].isna()].plot(ax=ax, color="#9a9a9a", edgecolor="none")
        g[g[col].notna()].plot(ax=ax, column=col, cmap=cmap, vmin=lo, vmax=hi, edgecolor="white", lw=0.15)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(lo, hi))
        fig.colorbar(sm, ax=ax, shrink=0.8, pad=0.01, label=lab)
        ax.set_xlim(-180, 180); ax.set_ylim(-90, 90)
        what = "Crater model age" if col == "all" else "Large- minus small-crater age"
        ax.set_title(f"{what} per geologic map polygon (Tanaka et al. 2014; {g[col].notna().sum()} of {len(g)} "
                     f"polygons, grey = too few craters) · Poisson, Neukum-Ivanov", fontsize=11)
        fig.savefig(fname, dpi=130)
        print("wrote", fname)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    geol = gpd.read_file(GEOL).set_crs(None, allow_override=True)
    jobs = build(geol, load_craters())
    res = fit_all(jobs)
    eb = epoch_bounds()
    for kind in ("unit", "polygon"):
        r = res[res.kind == kind].copy()
        r[["epoch_lo", "epoch_hi"]] = [unit_epoch_range(u, eb) for u in r.unit]
        r.to_csv(OUT / f"{kind}_ages.csv", index=False)
    units = res[(res.kind == "unit") & res.Age.notna()]
    unit_figure(units, eb, OUT / "unit_ages.png")
    polygon_maps(geol, res[(res.kind == "polygon") & res.Age.notna()], OUT / "polygon_age_map.png")
    a = units[units.fit == "all"].copy()
    a[["lo", "hi"]] = [unit_epoch_range(u, eb) for u in a.unit]
    inside = (a["Age+"] >= a.lo) & (a["Age-"] <= a.hi)
    print(f"units whose all-sizes age (±1σ) overlaps the mapped epoch: {inside.sum()} of {len(a)}")
    print(f"too young: {(a['Age+'] < a.lo).sum()}, too old: {(a['Age-'] > a.hi).sum()}")


if __name__ == "__main__":
    main()
