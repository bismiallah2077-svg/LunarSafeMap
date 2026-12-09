#!/usr/bin/env bash
set -euo pipefail

# Recreate the local C-frame TRN image pair. Pass a fresh output directory.
cd "$(dirname "$0")/.."
run_dir="${1:-outputs/geometry/trn_c_ortho_20261208}"
asp_prefix="${ASP_PREFIX:-/home/zwx/miniconda3/envs/asp}"
export ISISROOT="$asp_prefix" ISISDATA="$asp_prefix/data"
export PATH="$asp_prefix/bin:$PATH"

if [[ -e "$run_dir/left_C_1m.tif" || -e "$run_dir/right_C_1m.tif" ]]; then
  echo "Output images already exist; provide a fresh output directory." >&2
  exit 2
fi
mkdir -p "$run_dir/cameras"

dem=outputs/formal_abc_20261203/safety.P9e6PS/results/C/dem_4m.tif
# pc_align was called with B DEM as reference and LOLA as source.  Its
# inverse transform maps B cameras and B DEM into the same LOLA/C frame.
transform=outputs/formal_abc_20261203/C-production.9Rhd2s/alignment/control/run-inverse-transform.txt
left=data/interim/nac_pair/M1406988604LE_cal.cub
right=data/interim/nac_pair/M1406995626LE_cal.cub
ba=outputs/formal_abc_20261203/ba/run
srs='+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=354.81 +R=1737400 +units=m +no_defs'

bundle_adjust --input-adjustments-prefix "$ba" \
  --initial-transform "$transform" --apply-initial-transform-only \
  "$left" "$right" -o "$run_dir/cameras/run"

for side in left right; do
  if [[ "$side" == left ]]; then cube="$left"; else cube="$right"; fi
  mapproject --bundle-adjust-prefix "$run_dir/cameras/run" \
    --t_srs "$srs" --tr 1 --t_projwin 218 282266 2018 284066 \
    "$dem" "$cube" "$run_dir/${side}_C_1m.tif"
done

echo "C-frame ortho pair: $run_dir"
