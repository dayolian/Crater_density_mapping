#!/bin/bash
# Build circles, fit with craterstats, aggregate and map for each run configuration.
#   usage: runs/run_all.sh [large|resurf_dense|smooth|large_dense ...]   (default: first three)
# Needs craterstats on PATH (e.g. the project .venv) and JOBS (default 28) for parallelism.
set -euo pipefail
cd "$(dirname "$0")/.."
export JOBS="${JOBS:-28}"

P_ALL="-p type=poisson,range=[1,362],buffered=1"      # buffered Poisson, all diameters (362 km = PF limit)
P_LARGE="-p type=poisson,range=[10,362],buffered=1"   # buffered Poisson, large craters only
C_RESURF="-p type=c-fit,range=[1,10],resurf=1"        # original resurfacing fit
P_SMALL="-p type=poisson,range=[1,3],buffered=1"     # small craters only (sensitive to resurfacing)
P_MID="-p type=poisson,range=[5,362],buffered=1"     # >=5 km craters (closer to formation age)

run() {  # name  build-args  fit-args  formats
  local name="$1" build="$2" fits="$3" formats="$4"
  local tiles="tiles_${name}" out="runs/${name}"
  echo "=== ${name}: build ${build}"
  python build_adaptive_tiles.py ${build} --out-dir "${tiles}" | tail -1
  echo "=== ${name}: craterstats (${fits})"
  INPUT_DIR="${tiles}" OUTPUT_DIR="${out}/fits" FIT_ARGS="${fits}" FORMATS="${formats}" \
    ./run_adaptive.sh > "${out}.log" 2>&1
  echo "    failed: $(wc -l < "${out}/fits/failed_tiles.log")"
  python aggregate_adaptive.py "${out}/fits" "${out}/agg.csv" | tail -1
  echo "=== ${name}: sample craterstats plots -> figures/fit_samples/${name}/"
  python runs/sample_plots.py "${name}" --fit-args "${fits}" --n "${N_SAMPLE_PLOTS:-10}" | grep -c "^ok" | sed 's/$/ plots written/'
}

for name in "${@:-large resurf_dense smooth}"; do
  for n in $name; do
    case "$n" in
      # 1) original grid (150 km, r 100->250 km), rim-overlap crater lists, buffered Poisson fits
      large)        run large "--buffered" "${P_ALL} ${P_LARGE}" "csv" ;;
      # 2) dense resurfacing run: 50 km spacing, r 50->125 km, 1-10 km cumulative fit
      resurf_dense) run resurf_dense "--spacing 50 --r-start 50 --r-max 125" "${C_RESURF}" "csv" ;;
      # 4) dense grid (as resurf_dense) with rim-overlap crater lists, buffered Poisson fit over all sizes
      large_dense)  run large_dense "--buffered --spacing 50 --r-start 50 --r-max 125" "${P_ALL}" "csv" ;;
      # 6) whole-planet fine run: 30 km spacing, r 25->125 km, >=25 craters, buffered Poisson all sizes
      fine_n25)     run fine_n25 "--buffered --spacing 30 --r-start 25 --r-max 125 --min-craters 25" "${P_ALL}" "csv" ;;
      # 5) regional resolution tests: 30 km spacing, r 25->125 km, buffered Poisson, crater threshold 25 / 15
      hellas_n25)   run hellas_n25  "--buffered --bbox -60 -20 45 95 --spacing 30 --r-start 25 --r-max 125 --min-craters 25" "${P_ALL}" "csv" ;;
      hellas_n15)   run hellas_n15  "--buffered --bbox -60 -20 45 95 --spacing 30 --r-start 25 --r-max 125 --min-craters 15" "${P_ALL}" "csv" ;;
      tharsis_n25)  run tharsis_n25 "--buffered --bbox -10 40 -175 -100 --spacing 30 --r-start 25 --r-max 125 --min-craters 25" "${P_ALL}" "csv" ;;
      tharsis_n15)  run tharsis_n15 "--buffered --bbox -10 40 -175 -100 --spacing 30 --r-start 25 --r-max 125 --min-craters 15" "${P_ALL}" "csv" ;;
      # 3) smooth run: 200 km spacing, r 200->500 km grown to >=200 craters, all three fits
      smooth)       run smooth "--buffered --spacing 200 --r-start 200 --r-max 500 --min-craters 200" \
                        "${P_ALL} ${P_LARGE} ${C_RESURF}" "csv" ;;
      # 7) small-vs-large split: 100 km spacing, r 100->300 km grown to >=150 craters (~15-20 at >=5 km)
      split)        run split "--buffered --spacing 100 --r-start 100 --r-max 300 --min-craters 150" \
                        "${P_SMALL} ${P_MID}" "csv" ;;
      *) echo "unknown run: $n"; exit 1 ;;
    esac
  done
done
