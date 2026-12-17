# aggregate_adaptive.py  —  usage: python aggregate_adaptive.py RUN_DIR [OUT_CSV]
import sys, re, csv, pandas as pd
from pathlib import Path

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("run_2_tiles")
pattern = "**/*.csv"

print(f"[info] Searching: {root}/{pattern}")
files = list(root.glob(pattern))
print(f"[info] Found {len(files)} CSV(s). Showing up to 10:")
for p in files[:10]:
    print("  -", p)

# columns kept
keep_cols = ["Name","Area","Binning","d_min","d_max","Method","Resurf","N","N_event",
             "Age","Age-","Age+","a0","a0-","a0+","N(1)","N(1)-","N(1)+","Source"]

rows = []
pat = re.compile(r"circle_lat(?P<lat>[-+]?\d+(?:\.\d+)?)_lon(?P<lon>[-+]?\d+(?:\.\d+)?)", re.I)
for path in files:
    m = pat.search(path.name)
    if not m:
        # skip files that don't encode the centroid in the filename
        continue
    lat = float(m.group("lat")); lon = float(m.group("lon"))

    try:
        with open(path, "r", newline="", encoding="utf-8") as f:
            r = csv.reader(f)
            # Skip the first two preface lines
            next(r, None)
            next(r, None)
            # Read header line 
            header = next(r, None)
            if header is None:
                continue
            # Read all remaining data rows
            for row in r:
                if not row:
                    continue
                # Map by header name (craterstats >=3.x inserts extra columns, e.g. Sort_order)
                # (header repeats Age / N(1) in trailing "formatted" columns -> keep first occurrence)
                full = {}
                for k, v in zip(header, row):
                    full.setdefault(k, v)
                if not all(c in full for c in keep_cols):
                    continue  # malformed row
                rec = {c: full[c] for c in keep_cols}
                # Attach centroid + stable tile id
                rec["centroid_lat"] = lat
                rec["centroid_lon"] = lon
                rec["tile_id"] = f"lat{lat:+07.2f}_lon{lon:+08.2f}"
                rows.append(rec)
    except Exception as e:
        print(f"[warn] Could not read {path.name}: {e}")

if rows:
    df = pd.DataFrame(rows)
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("mars_age_circles_agg_adaptive.csv")
    df.to_csv(out, index=False)
    print(f"[ok] Aggregated {len(df)} rows from {len(set((r['tile_id'] for r in rows)))} tiles → {out}")
else:
    print("[warn] No matching tile CSVs or no usable rows found.")
