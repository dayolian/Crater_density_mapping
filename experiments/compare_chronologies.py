"""Compare the Mars chronology systems available in craterstats on representative circles.

For each selected circle and each chronology system, runs craterstats with
  (a) a buffered Poisson fit to all diameters 1-362 km, and
  (b) a cumulative fit to 1-10 km with resurfacing correction,
then overlays the four (a) isochrons on the buffered cumulative crater counts and
scores how well each isochron's *shape* matches the data:
  frac_above : fraction of cumulative points (root-2 bin edges) above the isochron
               (0.5 = line passes through the middle of the data)
  dev_per_bin: binned Poisson deviance per bin between observed and expected counts
               (~1 = consistent with Poisson scatter; >>1 = shape mismatch)

Outputs in experiments/chronology_compare/: ages.csv, scores.csv, isochrons.png,
age_scatter.png, and the craterstats plots per system.

Usage: python experiments/compare_chronologies.py [--run large] [--n 10]
"""
import argparse
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "runs"))
from sample_plots import select_circles, craterstats_png  # noqa: E402

import craterstats as cst  # noqa: E402

FUNCS = cst.PATH + "config/functions.txt"
R_MARS = 3389.5
# key: (CLI abbreviation, system name, production fn, chronology fn)
SYSTEMS = {
    "neukum_ivanov": ("marsneukumivanov", "Neukum-Ivanov (2001)", "Mars, Ivanov (2001)", "Mars, Hartmann & Neukum (2001)"),
    "ivanov":        ("marsivanov", "Ivanov (2001)", "Mars, Ivanov (2001)", "Mars, Ivanov (2001)"),
    "hartmann2004":  ("marshartmann2004", "Hartmann 2004 iteration", "Mars, Hartmann (2005)", "Mars, Hartmann (2005) [Michael (2013)]"),
    "hartmann_daubar2016": ("marshartmanndaubar", "Hartmann & Daubar (2016)", "Mars, Hartmann & Daubar (2016)", "Mars, Hartmann (2005) [Michael (2013)]"),
}
FITS = "-p type=poisson,range=[1,362],buffered=1 -p type=c-fit,range=[1,10],resurf=1"
COLORS = {"neukum_ivanov": "#1f77b4", "ivanov": "#2ca02c", "hartmann2004": "#d62728", "hartmann_daubar2016": "#9467bd"}


def read_scc(path):
    txt = Path(path).read_text()
    area = float(re.search(r"Total_area = ([0-9.eE+-]+)", txt).group(1))
    radius = float(re.search(r"radius ([0-9.]+) km", txt).group(1))
    block = txt.split("crater = {diam,lon,lat")[1].split("}")[0]
    diam = np.array([float(l.split("\t")[0]) for l in block.strip().splitlines() if l.strip()])
    perimeter = 2 * np.pi * R_MARS * np.sin(radius / R_MARS)
    return area, perimeter, np.sort(diam)[::-1]


def read_fits(csv_path):
    lines = Path(csv_path).read_text(encoding="utf-8-sig").splitlines()
    import csv
    rows = list(csv.reader(lines))
    hdr = rows[2]
    out = []
    for r in rows[3:]:
        d = {}
        for k, v in zip(hdr, r):
            d.setdefault(k, v)
        out.append(d)
    return out


def score(area, perim, diam, pf, a0):
    """frac_above and binned Poisson deviance for an isochron (buffered geometry)."""
    edges = 2 ** (np.arange(0, 17) / 2)          # 1 km ... 256 km, root-2
    edges = edges[edges <= 362]
    w = 1 / (area + perim * diam / 2 + np.pi * diam ** 2 / 4)    # buffered density contribution
    cum_obs = np.array([w[diam >= e].sum() for e in edges])
    cum_mod = pf.C(edges, a0)
    have = cum_obs > 0
    frac_above = np.mean(cum_obs[have] > cum_mod[have])
    # expected counts per bin: integral of (A + P d/2 + pi d^2/4) F(d) dd
    dev = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        d = np.geomspace(lo, hi, 64)
        e = np.trapezoid((area + perim * d / 2 + np.pi * d ** 2 / 4) * pf.F(d, a0), d)
        o = np.sum((diam >= lo) & (diam < hi))
        dev.append(2 * ((o * np.log(o / e) if o > 0 else 0) - (o - e)))
    return frac_above, float(np.mean(dev)), edges, cum_obs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", default="large")
    ap.add_argument("--n", type=int, default=10)
    a = ap.parse_args()
    out = ROOT / "experiments" / "chronology_compare"
    out.mkdir(parents=True, exist_ok=True)
    tiles = ROOT / f"tiles_{a.run}"
    sel = select_circles(ROOT / "runs" / a.run / "agg.csv", n=a.n, method="poisson", dmin=1)

    # --- craterstats runs: every circle x every system
    jobs = {}
    with ThreadPoolExecutor(max_workers=16) as ex:
        for key, (abbr, *_rest) in SYSTEMS.items():
            (out / key).mkdir(exist_ok=True)
            for _, r in sel.iterrows():
                scc = tiles / f"circle_{r.tile_id}.scc"
                jobs[(key, r.tile_id)] = ex.submit(craterstats_png, scc, out / key / r.tile_id, FITS,
                                                   chronology=abbr, formats="png csv")
    rows = []
    for (key, tid), j in jobs.items():
        res = j.result()
        if res.returncode:  # craterstats can crash while plotting (negative yerr); retry without the PNG
            res = craterstats_png(tiles / f"circle_{tid}.scc", out / key / tid, FITS,
                                  chronology=SYSTEMS[key][0], formats="csv")
        if res.returncode:
            print("FAIL", key, tid, res.stderr[-200:]); continue
        for f in read_fits(out / key / f"{tid}.csv"):
            rows.append(dict(system=key, tile_id=tid, method=f["Method"], d_min=float(f["d_min"]),
                             N=float(f["N"]), age=float(f["Age"]), age_lo=float(f["Age-"]), age_hi=float(f["Age+"]),
                             a0=float(f["a0"])))
    ages = pd.DataFrame(rows)
    ages.to_csv(out / "ages.csv", index=False)

    # --- isochron overlays + shape scores (buffered Poisson fits)
    pfs = {k: cst.Productionfn(FUNCS, v[2]) for k, v in SYSTEMS.items()}
    ncol = 5
    nrow = int(np.ceil(len(sel) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 3.8 * nrow), sharex=True, sharey=True)
    scores = []
    for ax, (_, r) in zip(axes.ravel(), sel.iterrows()):
        area, perim, diam = read_scc(tiles / f"circle_{r.tile_id}.scc")
        for key in SYSTEMS:
            q = ages[(ages.system == key) & (ages.tile_id == r.tile_id) & (ages.method == "poisson")]
            if q.empty:
                continue
            a0 = q.a0.iloc[0]
            fa, dv, edges, cum_obs = score(area, perim, diam, pfs[key], a0)
            scores.append(dict(system=key, tile_id=r.tile_id, frac_above=fa, dev_per_bin=dv, age=q.age.iloc[0]))
            d = np.geomspace(1, 362, 200)
            dashed = key in ("neukum_ivanov", "hartmann2004")  # share PF shape with ivanov / hartmann_daubar2016
            ax.loglog(d, pfs[key].C(d, a0), color=COLORS[key], lw=1.4, ls=(0, (4, 3)) if dashed else "-", zorder=3 if dashed else 2,
                      label=f"{SYSTEMS[key][1]}: {q.age.iloc[0]:.2f} Ga")
        ax.loglog(edges[cum_obs > 0], cum_obs[cum_obs > 0], "ks", mfc="none", ms=5)
        ax.set_title(f"{r.tile_id}  (N={int(r.N)})", fontsize=9)
        ax.legend(fontsize=6.5, loc="lower left", frameon=False)
        ax.set_xlim(0.8, 400); ax.set_ylim(1e-7, 1e-1)
        ax.grid(alpha=0.2, which="both")
    for ax in axes.ravel()[len(sel):]:
        ax.axis("off")
    fig.supxlabel("Diameter (km)"); fig.supylabel("Cumulative crater density (km$^{-2}$, buffered)")
    fig.suptitle("Buffered Poisson fits to all diameters (1–362 km): best-fit isochron of each Mars chronology system\n"
                 "(dashed lines overlap their solid partner: same production-function shape above 1 km, different chronology)", fontsize=12)
    fig.tight_layout()
    fig.savefig(out / "isochrons.png", dpi=130)

    sc = pd.DataFrame(scores)
    sc.to_csv(out / "scores.csv", index=False)

    # --- age scatter vs Neukum-Ivanov for both fit types
    fig, axs = plt.subplots(1, 2, figsize=(11, 5))
    for ax, (meth, dmin, label) in zip(axs, [("poisson", 1, "buffered Poisson, 1–362 km"), ("c-fit", 1, "c-fit 1–10 km, resurf")]):
        base = ages[(ages.system == "neukum_ivanov") & (ages.method == meth)].set_index("tile_id").age
        for key in SYSTEMS:
            if key == "neukum_ivanov":
                continue
            other = ages[(ages.system == key) & (ages.method == meth)].set_index("tile_id").age
            j = pd.concat([base, other], axis=1, keys=["ni", "o"]).dropna()
            ax.plot(j.ni, j.o, "o", color=COLORS[key], label=SYSTEMS[key][1], alpha=0.85)
        ax.plot([0, 4.2], [0, 4.2], "k--", lw=0.8)
        ax.set_xlabel("Neukum-Ivanov (2001) age, Ga"); ax.set_ylabel("Other system age, Ga")
        ax.set_title(label); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out / "age_scatter.png", dpi=130)

    summary = sc.groupby("system").agg(frac_above_median=("frac_above", "median"),
                                       dev_per_bin_median=("dev_per_bin", "median"))
    print(summary.round(2).to_string())
    print(ages.pivot_table(index="tile_id", columns=["method", "system"], values="age").round(2).to_string())


if __name__ == "__main__":
    main()
