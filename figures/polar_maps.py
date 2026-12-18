"""North and south polar stereographic views of a run's ages, side by side.

Example:
    python figures/polar_maps.py --agg runs/large_dense/agg.csv --summary tiles_large_dense_summary.csv \
        --method poisson --dmin 1 --basemap --contacts --alpha 0.75 \
        --label "large_dense · buffered Poisson 1–362 km" --out figures/polar_large_dense.png
"""
import argparse

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

from make_heatmap import AgeField, load_basemap, basemap_at, load_contacts, add_contacts

R = 3389.5


def to_xy(lat, lon, pole):
    """Polar stereographic (spherical), km. Lon 0 points down (N) / up (S), standard orientation."""
    lat, lon = np.radians(lat), np.radians(lon)
    if pole == "N":
        rho = 2 * R * np.tan((np.pi / 2 - lat) / 2)
        return rho * np.sin(lon), -rho * np.cos(lon)
    rho = 2 * R * np.tan((np.pi / 2 + lat) / 2)
    return rho * np.sin(lon), rho * np.cos(lon)


def to_latlon(x, y, pole):
    rho = np.hypot(x, y)
    c = 2 * np.arctan(rho / (2 * R))
    if pole == "N":
        return np.degrees(np.pi / 2 - c), np.degrees(np.arctan2(x, -y))
    return np.degrees(-np.pi / 2 + c), np.degrees(np.arctan2(x, y))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--agg", required=True); ap.add_argument("--summary", required=True)
    ap.add_argument("--method"); ap.add_argument("--dmin", type=float)
    ap.add_argument("--min-n", type=int, default=10)
    ap.add_argument("--min-lat", type=float, default=55, help="map edge latitude (absolute)")
    ap.add_argument("--px", type=int, default=1400, help="pixels across each panel")
    ap.add_argument("--basemap", action="store_true"); ap.add_argument("--contacts", action="store_true")
    ap.add_argument("--alpha", type=float, default=1.0)
    ap.add_argument("--label", default="")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    field = AgeField(a.agg, a.summary, a.dmin, a.method)
    base = load_basemap() if a.basemap else None
    lines = load_contacts() if a.contacts else None

    fig, axes = plt.subplots(1, 2, figsize=(15, 7.6), dpi=150)
    for ax, pole in zip(axes, ["N", "S"]):
        edge = to_xy(np.array(a.min_lat if pole == "N" else -a.min_lat), np.array(0.0), pole)
        rmax = float(np.hypot(*edge))
        g = np.linspace(-rmax, rmax, a.px)
        X, Y = np.meshgrid(g, g[::-1])
        lat, lon = to_latlon(X, Y, pole)
        outside = np.hypot(X, Y) > rmax
        ext = [-rmax, rmax, -rmax, rmax]

        if base is not None:
            b = basemap_at(base, lat, lon)
            b[outside] = np.nan
            ax.imshow(b, extent=ext, cmap="gray", vmin=0, vmax=1, zorder=0)
        age = field.at(lat, lon, a.min_n)
        age[outside] = np.nan
        im = ax.imshow(age, extent=ext, cmap="magma", vmin=0, vmax=4, alpha=a.alpha, zorder=1,
                       interpolation="nearest")

        if lines is not None:
            def proj(xy, pole=pole):
                keep = (xy[:, 1] >= a.min_lat - 1) if pole == "N" else (xy[:, 1] <= -a.min_lat + 1)
                if keep.sum() < 2:
                    return None
                px, py = to_xy(xy[keep, 1], xy[keep, 0], pole)
                return np.column_stack([px, py])
            lc = add_contacts(ax, lines, transform=proj)
            lc.set_clip_path(plt.Circle((0, 0), rmax, transform=ax.transData))

        # graticule
        t = np.linspace(-180, 180, 361)
        for la in (60, 70, 80):
            if la < a.min_lat:
                continue
            x, y = to_xy(np.full_like(t, la if pole == "N" else -la), t, pole)
            ax.plot(x, y, color="white", lw=0.5, alpha=0.4, zorder=2)
            lx, ly = to_xy(np.array(la if pole == "N" else -la), np.array(45.0), pole)
            ax.text(lx, ly, f"{la}°{'N' if pole == 'N' else 'S'}", color="white", fontsize=7, zorder=4,
                    path_effects=[pe.withStroke(linewidth=1.5, foreground="black")])
        for lo in range(0, 360, 30):
            x, y = to_xy(np.array([a.min_lat if pole == "N" else -a.min_lat, 89.9 if pole == "N" else -89.9]),
                         np.array([lo, lo]), pole)
            ax.plot(x, y, color="white", lw=0.5, alpha=0.4, zorder=2)
            tx, ty = to_xy(np.array(a.min_lat - 2.5 if pole == "N" else -a.min_lat + 2.5), np.array(lo), pole)
            lab = f"{lo}°E" if lo <= 180 else f"{360 - lo}°W"
            ax.text(tx, ty, lab, ha="center", va="center", fontsize=8)
        ax.add_patch(plt.Circle((0, 0), rmax, fill=False, lw=1, color="black", zorder=3))
        ax.set_xlim(-rmax * 1.08, rmax * 1.08); ax.set_ylim(-rmax * 1.08, rmax * 1.08)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title(f"{'North' if pole == 'N' else 'South'} polar region (poleward of {a.min_lat:.0f}°)", fontsize=11)

    cb = fig.colorbar(im, ax=axes, fraction=0.025, pad=0.02); cb.set_label("Model age (Ga)"); cb.solids.set_alpha(1)
    extras = " · MOLA hillshade" * a.basemap + " · contacts: Tanaka et al. (2014)" * a.contacts
    fig.suptitle(f"{a.label}\npolar stereographic · no fill = fit N < {a.min_n} or no data{extras}", fontsize=11)
    fig.savefig(a.out, bbox_inches="tight")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
