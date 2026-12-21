# Credits

The original pipeline in this repository (crater catalog querying, adaptive circle tiling, craterstats batch runs, aggregation and mapping) was developed by **[myldncnsn-boop](https://github.com/myldncnsn-boop)** and **[jessicayeh35](https://github.com/jessicayeh35)**. Their full commit history is preserved here; the original repository is [myldncnsn-boop/mars-crater-density](https://github.com/myldncnsn-boop/mars-crater-density).

Later changes are maintained by [dayolian](https://github.com/dayolian).

# Overview  

Estimates Mars surface ages from crater densities over the whole planet and maps them. Craters from the Mars crater catalog in this repo (1 km and larger) are grouped into spatial regions, each region is run through Craterstats to fit a model age, and the ages are aggregated and plotted.

There are two pipelines in this repo:

Original: Fixed 5° x 5° lat/lon tiles 

Adaptive circles: Centroids are dispersed roughly evenly, and circles grow from these centroids starting at 100km, and are capped at 250km, stopping once they contain at least 50 craters.  

# New Files Descriptions

Craters_loop.py 
 - The looping system that starts at 100km, and is capped at 250, stopping when the circle contains at least 50 craters. Returns crater density, a label (insufficient vs sufficient), a final radius, and the crater count
 - looping done with crater_loop(lat, lon)
Craters_query.py
- loads crater catalog
- provides craters_within(lat,lon,radius_km), which returns all the craters inside a circle using a KD-tree search followed by an exact distance check on the mars ellipsoid
- also contains loop_Area, which returns a circles area
make_circle_tiles.py
- helper module, builds grid of circle centers, draws each circle as polygon, writes .scc files that craterstats reads
- used by build_adaptive_tiles.py
build_adaptive_tiles.py
- runs crater_loop on every centroid
run_adaptive.sh
- runs craterstats on every circle in parallel, writes the fits to run_adaptive/, putting failed circles in run_adaptive/failed_tiles.log
aggregate_adaptive.py
- merges per circle craterstats results into one table (mars_age_circles_agg_adaptive.csv)
csv_to_gpkg_adaptive.ipynb
- reads the table, flags circles w/ fewer than 10 craters, reprojects to equal earth, plots the heatmap
- saves mars_age_circles_points.gpkg

# Setup

    python -m venv --system-site-packages .venv
    .venv/bin/pip install craterstats            # tested with 3.7.1
    .venv/bin/python tools/patch_craterstats.py  # local fixes: SciPy>=1.14 simpson call; circles containing a pole
    export PATH=$PWD/.venv/bin:$PATH

Run configurations (build circles -> craterstats -> aggregate -> sample plots) are in `runs/run_all.sh`;
maps in `figures/` (`make_heatmap.py`, `polar_maps.py`, `compare_maps.py`; `--basemap --contacts` need the
MOLA hillshade and Tanaka et al. 2014 GIS data under `data/`, see `figures/make_heatmap.py`).
Chronology-system comparison: `experiments/compare_chronologies.py`.

## Runs (`runs/run_all.sh <name>`; Neukum-Ivanov chronology, cumulative)

| Run | Grid | Fit | Circles | Median age | Notes / figures |
|---|---|---|---|---|---|
| (original) | students' default grid, r 100–250 km, ≥50 craters | c-fit 1–10 km, resurf | 7,454 | 3.56 Ga | `mars_age_heatmap.png` |
| `large` | same grid, buffered | Poisson 1–362 km and 10–362 km | 7,454 | 3.38 Ga | `large_*.png`, `polar_large*.png`; 10 km+ mostly N<10 |
| `resurf_dense` | 50 km spacing, r 50–125 km | c-fit 1–10 km, resurf | 66,535 | 3.56 Ga | `resurf_dense*.png`; 298 polar/young circles have no 1–10 km craters |
| `smooth` | 200 km spacing, r 200–500 km, ≥200 craters, buffered | all three fits | | | `smooth_*.png`, `compare_base_minus_resurf.png` |
| `large_dense` | 50 km spacing, r 50–125 km, buffered | Poisson 1–362 km | 66,836 | 3.38 Ga | `large_dense*.png`, `polar_large_dense*.png` |
| `hellas_n25/n15`, `tharsis_n25/n15` | regional, 30 km spacing, r 25–125 km, ≥25 / ≥15 | Poisson 1–362 km | | | `regional_*.png`; ≥15 adds mostly noise |
| `fine_n25` | **global**, 30 km spacing, r 25–125 km, ≥25 craters, buffered | Poisson 1–362 km | 185,492 | 3.39 Ga | `fine_n25*.png`, `polar_fine_n25_geology.png`; median r 64 km, median N 30, median ±0.09 Ga, 9.4% at r cap, 0 failed fits (~2 h 50 min on this machine) |
| `split` | global, 100 km spacing, r 100–300 km, ≥150 craters, buffered | Poisson 1–3 km and 5–362 km | 16,738 | 3.22 / 3.76 Ga | `split_small_vs_large.png` (`figures/split_maps.py`): age gap > 0.5 Ga on 43% of mapped area |

Per-unit ages (Tanaka et al. 2014 map units and polygons; all / 1–3 km / ≥5 km vs mapped epoch): `experiments/unit_ages.py` → `experiments/unit_ages/`.

Per-circle results (`runs/<name>/agg.csv` + `tiles_<name>_summary.csv`) are local only (gitignored).

# How To Run

Run these in order:

1. python build_adaptive_tiles.py
2. ./run_adaptive.sh
3. python aggregate_adaptive.py run_adaptive
4. all cells in csv_to_gpkg_adaptive.ipynb
