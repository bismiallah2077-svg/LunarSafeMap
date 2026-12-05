#!/usr/bin/env python3
"""Normalize an ODE LOLA point CSV and restore product/orbit provenance by UTC."""

import argparse
import csv
import hashlib
import io
import json
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path


ODE_URL = "https://oderest.rsl.wustl.edu/live2/"
FIELDS = (
    "orbit_id", "product_id", "longitude_deg", "latitude_deg", "radius_m",
    "acquisition_utc", "source_url", "source_sha256", "coordinate_frame",
    "radius_definition", "precision_m",
)
PRODUCT_FIELDS = (
    "Product_name", "Start_orbit_number", "UTC_start_time", "UTC_stop_time", "External_url"
)


def _utc(value):
    value = value.strip().replace("Z", "+00:00")
    if "." in value:
        head, tail = value.split(".", 1)
        zone = "+00:00" if "+00:00" in tail else ""
        fraction = tail.replace("+00:00", "")[:6]
        value = f"{head}.{fraction}{zone}"
    parsed = datetime.fromisoformat(value)
    if parsed.tzinfo is None:
        parsed = parsed.replace(tzinfo=timezone.utc)
    return parsed.astimezone(timezone.utc)


def fetch_products(bounds):
    west, south, east, north = bounds
    params = {
        "query": "product", "results": "m", "output": "JSON", "target": "moon",
        "ihid": "LRO", "iid": "LOLA", "pt": "RDR4", "minlat": south,
        "maxlat": north, "westlon": west, "eastlon": east, "limit": 100,
    }
    with urllib.request.urlopen(ODE_URL + "?" + urllib.parse.urlencode(params), timeout=600) as response:
        payload = json.load(response)
    products = payload["ODEResults"]["Products"]["Product"]
    return products if isinstance(products, list) else [products]


def _write_products(path, products):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=PRODUCT_FIELDS, extrasaction="ignore",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(products)


def load_products(path, bounds):
    path = Path(path)
    if path.is_file():
        with path.open(newline="", encoding="utf-8-sig") as stream:
            products = list(csv.DictReader(stream))
        if not products:
            raise ValueError(f"Empty ODE product metadata cache: {path}")
        return products
    products = fetch_products(bounds)
    _write_products(path, products)
    return products


def normalize_rows(raw_rows, products, source_sha256):
    intervals = []
    for product in products:
        intervals.append((_utc(product["UTC_start_time"]), _utc(product["UTC_stop_time"]), product))
    result = []
    for line_number, raw in enumerate(raw_rows, start=2):
        row = {key.strip(): (value.strip() if value is not None else "")
               for key, value in raw.items()}
        when = _utc(row["Coordinated_Universal_Time"])
        matches = [product for start, stop, product in intervals if start <= when <= stop]
        if len(matches) != 1:
            raise ValueError(
                f"LOLA row {line_number} at {when.isoformat()} matched {len(matches)} RDR products"
            )
        product = matches[0]
        if row.get("Flg") != "0":
            raise ValueError(f"LOLA row {line_number} is not a valid return")
        product_name = product["Product_name"].upper()
        product_id = product_name.replace(".", "_")
        result.append({
            "orbit_id": str(product["Start_orbit_number"]),
            "product_id": product_id,
            "longitude_deg": float(row["Pt_Longitude"]),
            "latitude_deg": float(row["Pt_Latitude"]),
            "radius_m": float(row["Pt_Radius"]) * 1000.0,
            "acquisition_utc": when.isoformat().replace("+00:00", "Z"),
            "source_url": product["External_url"],
            "source_sha256": source_sha256,
            "coordinate_frame": "Moon body-fixed Mean Earth/polar axis; planetocentric east-positive 0-360 degrees",
            "radius_definition": "distance from Moon center of mass to laser spot centroid",
            "precision_m": 0.1,
        })
    if not result:
        raise ValueError("No LOLA points were normalized")
    return result


def normalize_archive(archive, output, bounds, product_metadata):
    archive = Path(archive)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    products = load_products(product_metadata, bounds)
    with zipfile.ZipFile(archive) as package:
        csv_names = [name for name in package.namelist() if name.lower().endswith("_pts_csv.csv")]
        if len(csv_names) != 1:
            raise ValueError(f"Expected one ODE point CSV, found {csv_names}")
        with package.open(csv_names[0]) as binary:
            raw_rows = csv.DictReader(io.TextIOWrapper(binary, encoding="utf-8-sig"))
            rows = normalize_rows(raw_rows, products, digest)
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    product_output = Path(product_metadata)
    return {"points": len(rows), "products": len(products), "sha256": digest,
            "output": str(output), "product_output": str(product_output)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8-sig"))
    print(json.dumps(normalize_archive(
        config["lola_ode_zip"], config["lola_observations"], config["query_bounds_lonlat"],
        config["lola_product_metadata"],
    ), indent=2))


if __name__ == "__main__":
    main()
