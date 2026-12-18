"""Apply local fixes to an installed craterstats 3.7.1 (idempotent).

1. Craterpdf.py: scipy >= 1.14 made simpson's x keyword-only -> simpson(y, x=d).
   Without it, buffered Poisson fits crash.
2. Spatialcount.find_enclosing_polygon: converting a spherical polygon that
   contains a pole to a planar shapely polygon fails ("Points of LinearRing do
   not form a closed linestring"), so every circle containing a pole failed.
   The planar bounds are only used for the plotting extent; fall back to the
   bounds of the polygon's vertices (the existing pole checks then widen them).

Usage: python tools/patch_craterstats.py   (run with the interpreter that has craterstats)
"""
from pathlib import Path
import craterstats as cst

root = Path(cst.PATH)
patches = [
    (root / "Craterpdf.py", "I1=simpson(y,d)", "I1=simpson(y,x=d)"),
    (root / "Spatialcount.py",
     "        minx, miny, maxx, maxy = shp.from_wkt(sph.to_wkt(self.polygon)).bounds\n",
     "        try:\n"
     "            minx, miny, maxx, maxy = shp.from_wkt(sph.to_wkt(self.polygon)).bounds\n"
     "        except Exception:  # polygon containing a pole has no valid planar ring [local patch]\n"
     "            import re as _re\n"
     "            _v = [float(e) for e in _re.findall(r'-?[0-9.]+(?:e-?[0-9]+)?', sph.to_wkt(self.polygon))]\n"
     "            minx, maxx, miny, maxy = min(_v[0::2]), max(_v[0::2]), min(_v[1::2]), max(_v[1::2])\n"),
]
for path, old, new in patches:
    s = path.read_text()
    if new in s:
        print(f"already patched: {path.name}")
    elif old in s:
        path.write_text(s.replace(old, new, 1))
        print(f"patched: {path.name}")
    else:
        raise SystemExit(f"pattern not found in {path} - craterstats version changed? check manually")
