"""Difference map between two age runs: (base age) - (resurfacing age), in Ga.

Positive = the young-crater (resurfacing) age is younger than the large-crater
(base) age, i.e. the surface was resurfaced after the underlying crust formed.

Example:
    python figures/compare_maps.py \
        --a runs/smooth/agg.csv tiles_smooth_summary.csv poisson 10 \
        --b runs/resurf_dense/agg.csv tiles_resurf_dense_summary.csv c-fit 1 \
        --out figures/compare_base_minus_resurf.png
"""
import argparse
import numpy as np, matplotlib.pyplot as plt
from make_heatmap import grid_ages, style_map, EXTENT

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--a", nargs=4, metavar=("AGG", "SUMMARY", "METHOD", "DMIN"), required=True, help="base (older) run")
ap.add_argument("--b", nargs=4, metavar=("AGG", "SUMMARY", "METHOD", "DMIN"), required=True, help="resurfacing run")
ap.add_argument("--a-label", default="base age (buffered Poisson, D ≥ 10 km, smooth run)")
ap.add_argument("--b-label", default="resurfacing age (1–10 km c-fit, dense run)")
ap.add_argument("--min-n", type=int, default=10)
ap.add_argument("--res", type=float, default=0.25)
ap.add_argument("--out", default="figures/compare_base_minus_resurf.png")
a = ap.parse_args()

A, _ = grid_ages(a.a[0], a.a[1], float(a.a[3]), a.a[2], a.min_n, a.res)
B, _ = grid_ages(a.b[0], a.b[1], float(a.b[3]), a.b[2], a.min_n, a.res)
diff = A - B

fig, ax = plt.subplots(figsize=(14, 7.5), dpi=150)
im = ax.imshow(diff, extent=EXTENT, cmap="RdBu_r", vmin=-3, vmax=3, interpolation="nearest")
style_map(ax)
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
cb.set_label("Base age − resurfacing age (Ga)")
ax.set_title(f"{a.a_label}  minus  {a.b_label}\n"
             f"red = resurfaced (young-crater age younger than base) · grey = either fit N < {a.min_n} or no data",
             fontsize=11)
fig.tight_layout()
fig.savefig(a.out, bbox_inches="tight")
ok = ~np.isnan(diff)
print("wrote", a.out, f"| median diff {np.nanmedian(diff):.2f} Ga, >0.5 Ga on {np.mean(diff[ok] > 0.5):.1%} of mapped pixels")
