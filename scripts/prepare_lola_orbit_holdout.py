#!/usr/bin/env python3
"""Validate provenance and prepare orbit/spatially disjoint LOLA CSV files."""

import argparse
import csv
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path

from geometry_experiment import validate_orbit_split


REQUIRED_FIELDS = (
    "orbit_id", "product_id", "longitude_deg", "latitude_deg", "radius_m",
    "acquisition_utc", "source_url", "source_sha256", "coordinate_frame",
    "radius_definition", "precision_m",
)


def _utc(value):
    parsed = datetime.fromisoformat(value.strip().replace("Z", "+00:00"))
    if parsed.tzinfo is None:
        raise ValueError("acquisition_utc must include a timezone")
    return parsed.astimezone(timezone.utc)


def _inside(lon, lat, bounds):
    west, south, east, north = map(float, bounds)
    return west <= lon <= east and south <= lat <= north


def partition_rows(rows, control_orbits, check_orbits, min_acquisition_utc,
                   control_bounds_lonlat, check_bounds_lonlat,
                   require_spatial_disjoint=True):
    control_orbits, check_orbits = validate_orbit_split(control_orbits, check_orbits)
    cutoff = _utc(min_acquisition_utc)
    groups = {"control": [], "check": []}
    seen = set()
    for line_number, row in enumerate(rows, start=2):
        missing = [field for field in REQUIRED_FIELDS if not row.get(field, "").strip()]
        if missing:
            raise ValueError(f"LOLA row {line_number} lacks {missing}")
        orbit = row["orbit_id"].strip()
        if orbit in control_orbits:
            group, bounds, opposite_bounds = "control", control_bounds_lonlat, check_bounds_lonlat
        elif orbit in check_orbits:
            group, bounds, opposite_bounds = "check", check_bounds_lonlat, control_bounds_lonlat
        else:
            continue
        lon = float(row["longitude_deg"])
        lat = float(row["latitude_deg"])
        radius = float(row["radius_m"])
        if not all(map(math.isfinite, (lon, lat, radius))) or not 0 <= lon <= 360:
            raise ValueError(f"Invalid lunar coordinates at row {line_number}")
        if require_spatial_disjoint and _inside(lon, lat, opposite_bounds):
            raise ValueError(
                f"Orbit {orbit} point at row {line_number} is outside its declared spatial partition"
            )
        if not _inside(lon, lat, bounds):
            continue
        if _utc(row["acquisition_utc"]) < cutoff:
            raise ValueError(f"Pre-cutoff LOLA observation at row {line_number}")
        digest = row["source_sha256"].strip().lower()
        precision = float(row["precision_m"])
        if len(digest) != 64 or any(character not in "0123456789abcdef" for character in digest):
            raise ValueError(f"Invalid source SHA-256 at row {line_number}")
        if not math.isfinite(precision) or precision <= 0:
            raise ValueError(f"Invalid stated product precision at row {line_number}")
        key = (orbit, row["product_id"].strip(), lon, lat, radius)
        if key in seen:
            raise ValueError(f"Duplicate LOLA observation at row {line_number}")
        seen.add(key)
        clean = {field: row[field].strip() for field in REQUIRED_FIELDS}
        clean.update(longitude_deg=lon, latitude_deg=lat, radius_m=radius,
                     source_sha256=digest, precision_m=precision)
        groups[group].append(clean)
    if not groups["control"] or not groups["check"]:
        raise ValueError("Both control and check partitions need LOLA observations")
    represented_control = {row["orbit_id"] for row in groups["control"]}
    represented_check = {row["orbit_id"] for row in groups["check"]}
    if represented_control != control_orbits or represented_check != check_orbits:
        raise ValueError("Every declared control/check orbit must contribute in-partition points")
    return groups["control"], groups["check"]


def _write_asp_points(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        stream.write("# longitude_deg,latitude_deg,radius_m\n")
        writer = csv.writer(stream, lineterminator="\n")
        for row in rows:
            writer.writerow((row["longitude_deg"], row["latitude_deg"], row["radius_m"]))


def prepare(config):
    source = Path(config["lola_observations"])
    with source.open(newline="", encoding="utf-8-sig") as stream:
        control, check = partition_rows(
            csv.DictReader(stream), config["control_orbits"], config["check_orbits"],
            config["min_acquisition_utc"], config["control_bounds_lonlat"],
            config["check_bounds_lonlat"],
            config.get("require_spatial_disjoint", True),
        )
    control_path = Path(config["lola_control_points"])
    check_path = Path(config["lola_check_points"])
    control_path.parent.mkdir(parents=True, exist_ok=True)
    _write_asp_points(control_path, control)
    _write_asp_points(check_path, check)
    provenance = control_path.parent / "lola_observation_provenance.csv"
    with provenance.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=("partition", *REQUIRED_FIELDS), lineterminator="\n")
        writer.writeheader()
        for partition, rows in (("control", control), ("check", check)):
            for row in rows:
                writer.writerow({"partition": partition, **row})
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    manifest = {
        "source": str(source), "source_sha256": digest,
        "control_points": len(control), "check_points": len(check),
        "control_orbits": sorted({row["orbit_id"] for row in control}),
        "check_orbits": sorted({row["orbit_id"] for row in check}),
        "min_acquisition_utc": config["min_acquisition_utc"],
        "coordinate_frame": "Moon body-fixed planetocentric, east-positive 0-360 degrees",
        "vertical_coordinate": "radius from lunar center of mass, metres",
    }
    (control_path.parent / "lola_holdout_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8-sig"))
    print(json.dumps(prepare(config), indent=2))


if __name__ == "__main__":
    main()
