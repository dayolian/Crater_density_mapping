"""Small-crater vs large-crater model ages from the `split` run.

Three stacked global maps: age from 1-3 km craters, age from >=5 km craters, and their difference
(large - small). Where the difference is large and positive, the surface is old but has lost its
small craters (erosion, mantling, burial): the small-crater age is a resurfacing age.

    cd figures && python split_maps.py [--run split] [--contacts] [--out ../figures/split_small_vs_large.png]
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np

from make_heatmap import (AgeField, EXTENT, ROOT, add_contacts, load_contacts, lonlat_grid, style_map)

ap = argparse.ArgumentParser()
ap.add_argument("--run", default="split")
ap.add_argument("--small", type=float, default=1, help="d_min of the small-crater fit")
ap.add_argument("--large", type=float, default=5, help="d_min of the large-crater fit")
ap.add_argument("--min-n-small", type=int, default=10)
ap.add_argument("--min-n-large", type=int, default=8)
ap.add_argument("--res", type=float, default=0.2)
ap.add_argument("--contacts", action="store_true", help="overlay Tanaka et al. 2014 contacts")
ap.add_argument("--out", default=str(ROOT / "figures/split_small_vs_large.png"))
a = ap.parse_args()

agg, summ = ROOT / "runs" / a.run / "agg.csv", ROOT / f"tiles_{a.run}_summary.csv"
small = AgeField(agg, summ, dmin=a.small, method="poisson")
large = AgeField(agg, summ, dmin=a.large, method="poisson")
lon_g, lat_g = lonlat_grid(a.res)
age_s = small.at(lat_g, lon_g, a.min_n_small)
age_l = large.at(lat_g, lon_g, a.min_n_large)
diff = age_l - age_s

lines = load_contacts() if a.contacts else None
fig, axes = plt.subplots(3, 1, figsize=(13, 19), constrained_layout=True)
panels = [(age_s, f"Model age from {a.small:g}–3 km craters only (fit N ≥ {a.min_n_small})", "magma", 0, 4, "Age (Ga)"),
          (age_l, f"Model age from craters ≥ {a.large:g} km only (fit N ≥ {a.min_n_large})", "magma", 0, 4, "Age (Ga)"),
          (diff, "Difference: large-crater age − small-crater age  (red = small craters lost → resurfaced)",
           "RdBu_r", -2, 2, "Δ age (Ga)")]
for ax, (z, title, cmap, lo, hi, lab) in zip(axes, panels):
    style_map(ax)
    im = ax.imshow(z, extent=EXTENT, cmap=cmap, vmin=lo, vmax=hi, interpolation="nearest", zorder=1)
    if lines is not None:
        add_contacts(ax, lines, color="black" if cmap == "RdBu_r" else "white", lw=0.35, alpha=0.6)
    ax.set_xlim(-180, 180); ax.set_ylim(-90, 90)
    ax.set_title(title, fontsize=11)
    fig.colorbar(im, ax=ax, shrink=0.85, pad=0.01, label=lab)
fig.suptitle(f"Mars small- vs large-crater ages — run '{a.run}' ({len(small):,} circles, r 100–300 km, ≥150 craters), "
             "buffered Poisson, Neukum-Ivanov · grey = too few craters", fontsize=12)
fig.savefig(a.out, dpi=130)
print("wrote", a.out)

# area-weighted summary
w = np.cos(np.radians(lat_g))
ok = np.isfinite(diff)
print(f"pixels with both ages: {np.sum(w*ok)/np.sum(w):.1%} of planet")
print(f"median small age {np.nanmedian(age_s):.2f} Ga | median large age {np.nanmedian(age_l):.2f} Ga | "
      f"median diff {np.nanmedian(diff):+.2f} Ga")
for t in (0.5, 1.0):
    print(f"area with diff > {t} Ga: {np.sum(w*(ok & (diff > t)))/np.sum(w*ok):.1%}")
