"""Render adaptive-circle ages as a nearest-centre heatmap PNG (equirectangular).

Each map pixel takes the age of the nearest circle centre; pixels outside every
circle (or whose circle has fewer than --min-n craters in the fit) are grey.

Examples:
    python figures/make_heatmap.py                                   # original 1-10 km run
    python figures/make_heatmap.py --agg runs/large/agg.csv --summary tiles_large_summary.csv \
        --dmin 10 --method poisson --out figures/large_10km.png --label "buffered Poisson, D >= 10 km"
"""
import argparse
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from scipy.spatial import cKDTree

R = 3389.5
EXTENT = [-180, 180, -90, 90]
LANDMARKS = [("Tharsis", -112, 3), ("Olympus Mons", -134, 18), ("Elysium", 147, 25),
             ("Hellas", 70, -42), ("Argyre", -43, -50), ("Utopia", 118, 46),
             ("Amazonis", -160, 18), ("Isidis", 88, 13)]


def xyz(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], -1)


def grid_ages(agg, summary, dmin=None, method=None, min_n=10, res=0.25):
    """Nearest-centre age grid (rows run from +90 lat down). Returns (age_grid, n_circles)."""
    df = pd.read_csv(agg)
    if dmin is not None:
        df = df[np.isclose(df.d_min, dmin)]
    if method is not None:
        df = df[df.Method == method]
    assert df.tile_id.is_unique, "several fits per circle: choose one with dmin / method"
    summ = pd.read_csv(summary)
    summ["tile_id"] = [f"lat{la:+07.2f}_lon{lo:+08.2f}" for la, lo in zip(summ.lat, summ.lon)]
    df = df.merge(summ[["tile_id", "final_radius"]], on="tile_id", how="left")
    df["lon"] = (df.centroid_lon + 180) % 360 - 180

    tree = cKDTree(xyz(df.centroid_lat.values, df.lon.values))
    h = res / 2
    lon_g, lat_g = np.meshgrid(np.arange(-180, 180, res) + h, np.arange(90, -90, -res) - h)
    d, idx = tree.query(xyz(lat_g.ravel(), lon_g.ravel()))
    dist_km = 2 * np.arcsin(d / 2) * R
    age = df.Age.values[idx].astype(float)
    age[dist_km > df.final_radius.fillna(100).values[idx]] = np.nan   # outside every circle
    age[df.N.values[idx] < min_n] = np.nan                            # too few craters in the fit
    return age.reshape(lat_g.shape), len(df)


def style_map(ax):
    ax.set_facecolor("#9a9a9a")
    ax.set_xticks(range(-180, 181, 30)); ax.set_yticks(range(-90, 91, 30))
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
    ax.grid(color="white", alpha=0.25, lw=0.5)
    for name, lo, la in LANDMARKS:
        ax.annotate(name, (lo, la), color="white", fontsize=9, ha="center",
                    path_effects=[pe.withStroke(linewidth=2, foreground="black")])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--agg", default="mars_age_circles_agg_adaptive.csv", help="aggregated craterstats table")
    ap.add_argument("--summary", default="tiles_adaptive_summary.csv", help="circle summary (for radii)")
    ap.add_argument("--dmin", type=float, default=None, help="select fit rows with this d_min")
    ap.add_argument("--method", default=None, help="select fit rows with this Method (c-fit, poisson)")
    ap.add_argument("--min-n", type=int, default=10, help="grey out circles whose fit has fewer craters")
    ap.add_argument("--res", type=float, default=0.25, help="map pixel size, degrees")
    ap.add_argument("--label", default="Neukum-Ivanov (2001) chronology, cumulative fit 1–10 km, resurfacing correction")
    ap.add_argument("--out", default="figures/mars_age_heatmap.png")
    a = ap.parse_args()

    age, n = grid_ages(a.agg, a.summary, a.dmin, a.method, a.min_n, a.res)
    fig, ax = plt.subplots(figsize=(14, 7.5), dpi=150)
    im = ax.imshow(age, extent=EXTENT, cmap="magma", vmin=0, vmax=4, interpolation="nearest")
    style_map(ax)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01); cb.set_label("Model age (Ga)")
    ax.set_title(f"Mars surface model ages from crater density — {n:,} circles\n"
                 f"{a.label} · grey = fit N < {a.min_n} or no data", fontsize=11)
    fig.tight_layout()
    fig.savefig(a.out, bbox_inches="tight")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
