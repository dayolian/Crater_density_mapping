"""Render adaptive-circle ages as a nearest-centre heatmap PNG (equirectangular).

Each map pixel takes the age of the nearest circle centre; pixels outside every
circle (or whose circle has fewer than --min-n craters in the fit) are left
empty (grey, or the basemap if one is given).

Examples:
    python figures/make_heatmap.py                                   # original 1-10 km run
    python figures/make_heatmap.py --agg runs/large/agg.csv --summary tiles_large_summary.csv \
        --dmin 10 --method poisson --out figures/large_10km.png --label "buffered Poisson, D >= 10 km"
    # with MOLA hillshade underneath and geologic contacts (Tanaka et al. 2014) on top:
    python figures/make_heatmap.py ... --basemap --contacts --alpha 0.7
"""
import argparse
from pathlib import Path

import numpy as np, pandas as pd, matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
R = 3389.5
EXTENT = [-180, 180, -90, 90]
BASEMAP = ROOT / "data/basemap/mars_basemap_7200.tif"
CONTACTS = ROOT / "data/geology/SIM3292_MarsGlobalGeologicGIS_20M/SIM3292_Shapefiles/SIM3292_Global_Contacts.shp"
LANDMARKS = [("Tharsis", -112, 3), ("Olympus Mons", -134, 18), ("Elysium", 147, 25),
             ("Hellas", 70, -42), ("Argyre", -43, -50), ("Utopia", 118, 46),
             ("Amazonis", -160, 18), ("Isidis", 88, 13)]


def xyz(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], -1)


class AgeField:
    """Fitted circle ages of one run/fit, queryable at arbitrary (lat, lon)."""

    def __init__(self, agg, summary, dmin=None, method=None):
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
        self.df = df
        self.tree = cKDTree(xyz(df.centroid_lat.values, df.lon.values))

    def __len__(self):
        return len(self.df)

    def at(self, lat, lon, min_n=10, value="age"):
        """Value of the nearest circle centre; NaN outside every circle or if fit N < min_n.

        value: "age" (Ga), "unc" (half-width of the age range, (Age+ - Age-)/2, Ga),
               "radius" (circle radius, km) or "n" (craters in the fit).
        """
        lat, lon = np.asarray(lat, float), np.asarray(lon, float)
        d, idx = self.tree.query(xyz(lat.ravel(), lon.ravel()))
        dist_km = 2 * np.arcsin(np.minimum(d / 2, 1)) * R
        col = {"age": self.df.Age.values,
               "unc": (self.df["Age+"].values - self.df["Age-"].values) / 2,
               "radius": self.df.final_radius.values,
               "n": self.df.N.values}[value]
        age = col[idx].astype(float)
        age[dist_km > self.df.final_radius.fillna(100).values[idx]] = np.nan
        age[self.df.N.values[idx] < min_n] = np.nan
        return age.reshape(lat.shape)


def lonlat_grid(res):
    h = res / 2
    return np.meshgrid(np.arange(-180, 180, res) + h, np.arange(90, -90, -res) - h)


def grid_ages(agg, summary, dmin=None, method=None, min_n=10, res=0.25):
    """Equirectangular age grid (rows run from +90 lat down). Returns (age_grid, n_circles)."""
    field = AgeField(agg, summary, dmin, method)
    lon_g, lat_g = lonlat_grid(res)
    return field.at(lat_g, lon_g, min_n), len(field)


# ---------- optional layers ----------

def load_basemap(path=BASEMAP):
    """MOLA hillshade (0.05 deg, -180..180, rows from +90), contrast-stretched to 0..1."""
    import rasterio
    with rasterio.open(path) as src:
        img = src.read(1).astype(float)
        nodata = src.nodata
    if nodata is not None:
        img[img == nodata] = np.nan
    lo, hi = np.nanpercentile(img, [1, 99])
    return np.clip((img - lo) / (hi - lo), 0, 1)


def basemap_at(img, lat, lon):
    """Sample the basemap (nearest pixel) at arbitrary lat/lon."""
    ny, nx = img.shape
    r = np.clip(((90 - lat) / 180 * ny).astype(int), 0, ny - 1)
    c = np.clip((((lon + 180) % 360) / 360 * nx).astype(int), 0, nx - 1)
    return img[r, c]


def load_contacts(path=CONTACTS, types=("Certain", "Approx")):
    """Geologic contacts (Tanaka et al. 2014) as a list of (lon, lat) arrays; map-frame borders dropped."""
    import geopandas as gpd
    g = gpd.read_file(path)
    g = g[g.ConType.isin(types)]
    lines = []
    for geom in g.geometry:
        for part in getattr(geom, "geoms", [geom]):
            xy = np.asarray(part.coords)
            lines.append(xy[:, :2])
    return lines


def add_contacts(ax, lines, color="white", lw=0.45, alpha=0.9, transform=None):
    from matplotlib.collections import LineCollection
    segs = []
    for xy in lines:
        if transform is not None:
            xy = transform(xy)
            if xy is None or len(xy) < 2:
                continue
        else:  # break lines that cross the dateline
            jumps = np.where(np.abs(np.diff(xy[:, 0])) > 180)[0]
            for part in np.split(xy, jumps + 1):
                if len(part) > 1:
                    segs.append(part)
            continue
        segs.append(xy)
    lc = LineCollection(segs, colors=color, linewidths=lw, alpha=alpha, zorder=3,
                        path_effects=[pe.withStroke(linewidth=lw + 0.6, foreground="black", alpha=0.5)])
    ax.add_collection(lc)
    return lc


def style_map(ax, landmarks=True):
    ax.set_facecolor("#9a9a9a")
    ax.set_xticks(range(-180, 181, 30)); ax.set_yticks(range(-90, 91, 30))
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
    ax.grid(color="white", alpha=0.25, lw=0.5)
    if landmarks:
        for name, lo, la in LANDMARKS:
            ax.annotate(name, (lo, la), color="white", fontsize=9, ha="center", zorder=4,
                        path_effects=[pe.withStroke(linewidth=2, foreground="black")])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--agg", default="mars_age_circles_agg_adaptive.csv", help="aggregated craterstats table")
    ap.add_argument("--summary", default="tiles_adaptive_summary.csv", help="circle summary (for radii)")
    ap.add_argument("--dmin", type=float, default=None, help="select fit rows with this d_min")
    ap.add_argument("--method", default=None, help="select fit rows with this Method (c-fit, poisson)")
    ap.add_argument("--min-n", type=int, default=10, help="blank out circles whose fit has fewer craters")
    ap.add_argument("--res", type=float, default=0.25, help="map pixel size, degrees")
    ap.add_argument("--basemap", action="store_true", help="MOLA hillshade underneath the ages")
    ap.add_argument("--contacts", action="store_true", help="overlay geologic contacts (Tanaka et al. 2014)")
    ap.add_argument("--alpha", type=float, default=1.0, help="opacity of the age layer (use <1 with --basemap)")
    ap.add_argument("--value", default="age", choices=["age", "unc"], help="map the age or its uncertainty")
    ap.add_argument("--label", default="Neukum-Ivanov (2001) chronology, cumulative fit 1–10 km, resurfacing correction")
    ap.add_argument("--out", default="figures/mars_age_heatmap.png")
    a = ap.parse_args()

    field = AgeField(a.agg, a.summary, a.dmin, a.method)
    lon_g, lat_g = lonlat_grid(a.res)
    age, n = field.at(lat_g, lon_g, a.min_n, a.value), len(field)
    cmap, vmax, cblabel = ("magma", 4, "Model age (Ga)") if a.value == "age" else ("viridis", 0.6, "Age uncertainty, ± Ga")
    fig, ax = plt.subplots(figsize=(14, 7.5), dpi=150)
    if a.basemap:
        ax.imshow(load_basemap(), extent=EXTENT, cmap="gray", vmin=0, vmax=1, interpolation="bilinear", zorder=0)
    im = ax.imshow(age, extent=EXTENT, cmap=cmap, vmin=0, vmax=vmax, interpolation="nearest",
                   alpha=a.alpha, zorder=1)
    style_map(ax)
    if a.contacts:
        add_contacts(ax, load_contacts())
    ax.set_xlim(-180, 180); ax.set_ylim(-90, 90)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01); cb.set_label(cblabel); cb.solids.set_alpha(1)
    extras = " · MOLA hillshade" * a.basemap + " · contacts: Tanaka et al. (2014)" * a.contacts
    what = "model ages" if a.value == "age" else "model-age uncertainty"
    ax.set_title(f"Mars surface {what} from crater density — {n:,} circles\n"
                 f"{a.label} · no fill = fit N < {a.min_n} or no data{extras}", fontsize=11)
    fig.tight_layout()
    fig.savefig(a.out, bbox_inches="tight")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
