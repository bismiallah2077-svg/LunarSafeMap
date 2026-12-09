#!/usr/bin/env bash
set -euo pipefail

# Local B-frame control for the C-frame TRN ortho. Pass a fresh output dir.
cd "$(dirname "$0")/.."
run_dir="${1:-outputs/geometry/trn_b_ortho_20261208}"
asp_prefix="${ASP_PREFIX:-/home/zwx/miniconda3/envs/asp}"
export ISISROOT="$asp_prefix" ISISDATA="$asp_prefix/data"
export PATH="$asp_prefix/bin:$PATH"

if [[ -e "$run_dir/B_dem_4m.tif" || -e "$run_dir/left_B_1m.tif" || -e "$run_dir/right_B_1m.tif" ]]; then
  echo "Output already exists; provide a fresh output directory." >&2
  exit 2
fi
mkdir -p "$run_dir"

dem=outputs/formal_abc_20261203/B/stereo/run-DEM.tif
left=data/interim/nac_pair/M1406988604LE_cal.cub
right=data/interim/nac_pair/M1406995626LE_cal.cub
ba=outputs/formal_abc_20261203/ba/run
srs='+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=354.81 +R=1737400 +units=m +no_defs'

gdalwarp -te 218 282266 2018 284066 -ts 450 450 -r bilinear \
  -srcnodata -1000000 -dstnodata -1000000 -co COMPRESS=DEFLATE \
  "$dem" "$run_dir/B_dem_4m.tif"
mapproject --bundle-adjust-prefix "$ba" --t_srs "$srs" --tr 1 \
  --t_projwin 218 282266 2018 284066 "$run_dir/B_dem_4m.tif" "$left" "$run_dir/left_B_1m.tif"
mapproject --bundle-adjust-prefix "$ba" --t_srs "$srs" --tr 1 \
  --t_projwin 218 282266 2018 284066 "$run_dir/B_dem_4m.tif" "$right" "$run_dir/right_B_1m.tif"
