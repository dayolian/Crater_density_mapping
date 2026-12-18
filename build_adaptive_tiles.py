"""Build adaptive-radius circular .scc tiles on a hex grid of centers.

For each hex-grid center: grow the radius with crater_loop, query craters at the
final radius, and write a .scc file to tiles_adaptive/. Resumable: points whose
.scc already exists are skipped. One summary row per written circle is appended
to tiles_adaptive_summary.csv; errors go to build_errors.log.

Usage:
    python build_adaptive_tiles.py            # full grid
    python build_adaptive_tiles.py --limit 20 # first 20 points only
    python build_adaptive_tiles.py --spacing 50 --r-start 50 --r-max 125 --out-dir tiles_dense
    python build_adaptive_tiles.py --buffered --out-dir tiles_buffered   # rim-overlap crater lists (BCC)
    python build_adaptive_tiles.py --bbox -60 -20 45 95 --spacing 30 --out-dir tiles_hellas   # region only
"""
import argparse
import csv
import os
import time
import traceback
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent
os.chdir(PROJECT_ROOT)  # catalog csv is loaded by relative path in the imported modules

from make_circle_tiles import hex_grid, write_circle_scc  # noqa: E402
from Craters_loop import crater_loop  # noqa: E402
from Craters_query import craters_within  # noqa: E402

N_VERTICES = 72  # write_circle_scc default
SUMMARY_FIELDS = ["lat", "lon", "final_radius", "final_count", "status", "area_km2", "n_vertices"]


def scc_path(lat, lon, OUT_DIR):
    """Must match the filename format used in write_circle_scc."""
    return OUT_DIR / f"circle_lat{lat:+07.2f}_lon{lon:+08.2f}.scc"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--limit", type=int, default=None, help="process only the first N grid points")
    parser.add_argument("--spacing", type=float, default=150.0, help="hex grid spacing, km")
    parser.add_argument("--r-start", type=float, default=100.0, help="starting circle radius, km")
    parser.add_argument("--r-max", type=float, default=250.0, help="maximum circle radius, km")
    parser.add_argument("--min-craters", type=int, default=50, help="grow until this many craters (centre-inside)")
    parser.add_argument("--buffered", action="store_true",
                        help="write every crater whose rim overlaps the circle (for buffered crater counting)")
    parser.add_argument("--out-dir", default="tiles_adaptive", help="directory for .scc files")
    parser.add_argument("--bbox", type=float, nargs=4, metavar=("LAT_MIN", "LAT_MAX", "LON_MIN", "LON_MAX"),
                        help="only centres inside this box (lon in -180..180)")
    args = parser.parse_args()

    OUT_DIR = Path(args.out_dir)
    SUMMARY_CSV = Path(f"{args.out_dir}_summary.csv")
    ERROR_LOG = Path(f"{args.out_dir}_build_errors.log")

    OUT_DIR.mkdir(exist_ok=True)

    points = hex_grid(spacing_km=args.spacing)
    if args.bbox is not None:
        la0, la1, lo0, lo1 = args.bbox
        points = [(la, lo) for la, lo in points if la0 <= la <= la1 and lo0 <= lo <= lo1]
    if args.limit is not None:
        points = points[:args.limit]
    total = len(points)
    print(f"{total} points to process")

    new_summary = not SUMMARY_CSV.exists()
    n_written = n_skipped = n_errors = 0
    t0 = time.time()

    with open(SUMMARY_CSV, "a", newline="") as summary_f, open(ERROR_LOG, "a") as err_f:
        writer = csv.DictWriter(summary_f, fieldnames=SUMMARY_FIELDS)
        if new_summary:
            writer.writeheader()

        for i, (lat, lon) in enumerate(points, start=1):
            if scc_path(lat, lon, OUT_DIR).exists():
                n_skipped += 1
            else:
                try:
                    _density, status, final_radius, final_count = crater_loop(
                        lat, lon, radius_km=args.r_start, max_radius_km=args.r_max, min_craters=args.min_craters)
                    craters = craters_within(lat, lon, final_radius, buffered=args.buffered)
                    _fname, area = write_circle_scc(lat, lon, final_radius, craters,
                                                    out_dir=OUT_DIR, n_vertices=N_VERTICES)
                    writer.writerow({
                        "lat": lat,
                        "lon": lon,
                        "final_radius": final_radius,
                        "final_count": final_count,
                        "status": status,
                        "area_km2": area,
                        "n_vertices": N_VERTICES,
                    })
                    summary_f.flush()
                    n_written += 1
                except Exception as exc:
                    n_errors += 1
                    err_f.write(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] lat={lat} lon={lon}: "
                                f"{type(exc).__name__}: {exc}\n{traceback.format_exc()}\n")
                    err_f.flush()

            if i % 100 == 0 or i == total:
                elapsed = time.time() - t0
                print(f"{i}/{total}  written={n_written} skipped={n_skipped} errors={n_errors}  "
                      f"elapsed={elapsed:.1f}s", flush=True)

    print(f"Done. written={n_written} skipped={n_skipped} errors={n_errors}  "
          f"total time {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
