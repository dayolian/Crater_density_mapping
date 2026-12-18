"""Regional resolution test: ages and age uncertainties for several crater thresholds, side by side.

Rows: model age, age uncertainty (half-width of the craterstats age range).
Columns: one run each (e.g. 50 / 25 / 15 craters per circle), MOLA hillshade + geologic contacts.

Example:
    python figures/regional_compare.py --region hellas --bbox -60 -20 45 95 \
        --runs "large_dense:50" "hellas_n25:25" "hellas_n15:15"
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from make_heatmap import AgeField, load_basemap, load_contacts, add_contacts, ROOT

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--region", required=True, help="name used in title and output file")
ap.add_argument("--bbox", type=float, nargs=4, required=True, metavar=("LAT_MIN", "LAT_MAX", "LON_MIN", "LON_MAX"))
ap.add_argument("--runs", nargs="+", required=True, help="RUN:THRESHOLD, e.g. hellas_n25:25")
ap.add_argument("--res", type=float, default=0.05)
ap.add_argument("--min-n", type=int, default=5, help="blank fits with fewer craters (low: these runs use small N)")
ap.add_argument("--unc-max", type=float, default=0.6, help="colour-scale max for uncertainty, Ga")
a = ap.parse_args()

la0, la1, lo0, lo1 = a.bbox
pad = 0.0
lon = np.arange(lo0, lo1, a.res) + a.res / 2
lat = np.arange(la1, la0, -a.res) - a.res / 2
LON, LAT = np.meshgrid(lon, lat)
ext = [lo0, lo1, la0, la1]

base = load_basemap()
ny, nx = base.shape
r0, r1 = int((90 - la1) / 180 * ny), int((90 - la0) / 180 * ny)
c0, c1 = int((lo0 + 180) / 360 * nx), int((lo1 + 180) / 360 * nx)
base_crop = base[r0:r1, c0:c1]
lines = load_contacts()

ncol = len(a.runs)
aspect = (lo1 - lo0) * np.cos(np.radians((la0 + la1) / 2)) / (la1 - la0)
fig, axes = plt.subplots(2, ncol, figsize=(4.6 * ncol * max(aspect, 0.8), 9.2), squeeze=False)
stats = []
for j, spec in enumerate(a.runs):
    run, thr = spec.split(":")
    field = AgeField(ROOT / "runs" / run / "agg.csv", ROOT / f"tiles_{run}_summary.csv", dmin=1, method="poisson")
    inside = field.df[(field.df.centroid_lat.between(la0, la1)) & (field.df.lon.between(lo0, lo1))]
    stats.append(dict(run=run, threshold=int(thr), circles=len(inside),
                      median_radius_km=inside.final_radius.median(),
                      median_N=inside.N.median(),
                      median_unc_Ga=((inside["Age+"] - inside["Age-"]) / 2).median(),
                      median_age_Ga=inside.Age.median()))
    for i, (value, cmap, vmax, label) in enumerate([("age", "magma", 4, "Model age (Ga)"),
                                                    ("unc", "viridis", a.unc_max, "Age uncertainty, ± Ga")]):
        ax = axes[i, j]
        ax.imshow(base_crop, extent=ext, cmap="gray", vmin=0, vmax=1, zorder=0)
        im = ax.imshow(field.at(LAT, LON, a.min_n, value), extent=ext, cmap=cmap, vmin=0, vmax=vmax,
                       alpha=0.75, interpolation="nearest", zorder=1)
        lc = add_contacts(ax, lines, lw=0.5)
        ax.set_xlim(lo0, lo1); ax.set_ylim(la0, la1)
        ax.set_aspect(1 / np.cos(np.radians((la0 + la1) / 2)))
        ax.tick_params(labelsize=8)
        if i == 0:
            s = stats[-1]
            ax.set_title(f"≥{thr} craters per circle  ({run})\n{s['circles']:,} circles · median r "
                         f"{s['median_radius_km']:.0f} km · median ±{s['median_unc_Ga']:.2f} Ga", fontsize=9.5)
        if j == ncol - 1:
            cb = fig.colorbar(im, ax=axes[i, :], fraction=0.02, pad=0.01); cb.set_label(label); cb.solids.set_alpha(1)
fig.suptitle(f"{a.region}: resolution test · buffered Poisson, all craters 1–362 km · MOLA hillshade, "
             f"contacts Tanaka et al. (2014) · no fill = fit N < {a.min_n}", fontsize=11)
out = ROOT / "figures" / f"regional_{a.region.lower()}.png"
fig.savefig(out, dpi=150, bbox_inches="tight")
print("wrote", out)
print(pd.DataFrame(stats).round(3).to_string(index=False))
