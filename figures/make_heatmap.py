"""Render the adaptive-circle ages as a nearest-centre heatmap PNG (equirectangular)."""
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.spatial import cKDTree

R = 3389.5
df = pd.read_csv("mars_age_circles_agg_adaptive.csv")
summ = pd.read_csv("tiles_adaptive_summary.csv")
summ["tile_id"] = [f"lat{a:+07.2f}_lon{o:+08.2f}" for a, o in zip(summ.lat, summ.lon)]
df = df.merge(summ[["tile_id", "final_radius"]], on="tile_id", how="left")
df["lon"] = (df.centroid_lon + 180) % 360 - 180

def xyz(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], -1)

tree = cKDTree(xyz(df.centroid_lat.values, df.lon.values))
lon_g, lat_g = np.meshgrid(np.arange(-180, 180, 0.25) + 0.125, np.arange(90, -90, -0.25) - 0.125)
d, idx = tree.query(xyz(lat_g.ravel(), lon_g.ravel()))
dist_km = 2 * np.arcsin(d / 2) * R
age = df.Age.values[idx].astype(float)
age[dist_km > df.final_radius.fillna(100).values[idx]] = np.nan   # outside every circle
low = (df.N.values[idx] < 10)
age_ok = np.where(low, np.nan, age).reshape(lat_g.shape)
age_low = np.where(low, age, np.nan).reshape(lat_g.shape)

fig, ax = plt.subplots(figsize=(14, 7.5), dpi=150)
ext = [-180, 180, -90, 90]
im = ax.imshow(age_ok, extent=ext, cmap="magma", vmin=0, vmax=4, interpolation="nearest")
ax.imshow(np.where(np.isnan(age_low), np.nan, 1), extent=ext, cmap="Greys", vmin=0, vmax=2,
          interpolation="nearest")
ax.set_facecolor("#dddddd")
ax.set_xticks(range(-180, 181, 30)); ax.set_yticks(range(-90, 91, 30))
ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
ax.grid(color="white", alpha=0.25, lw=0.5)
for name, lo, la in [("Tharsis", -112, 3), ("Olympus Mons", -134, 18), ("Elysium", 147, 25),
                     ("Hellas", 70, -42), ("Argyre", -43, -50), ("Utopia", 118, 46),
                     ("Amazonis", -160, 18), ("Isidis", 88, 13)]:
    ax.annotate(name, (lo, la), color="white", fontsize=9, ha="center",
                path_effects=[__import__("matplotlib.patheffects").patheffects.withStroke(linewidth=2, foreground="black")])
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01); cb.set_label("Model age (Ga)")
ax.set_title(f"Mars surface model ages from crater density — {len(df):,} adaptive circles\n"
             "Neukum-Ivanov (2001) chronology, cumulative fit 1–10 km, resurfacing correction · "
             "grey = fit N < 10 or no data", fontsize=11)
fig.tight_layout()
fig.savefig("figures/mars_age_heatmap.png", bbox_inches="tight")
print("wrote figures/mars_age_heatmap.png")
