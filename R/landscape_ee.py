"""Submit and monitor landscape exports using Earth Engine's Python API."""

import json
import os
import sys
from pathlib import Path

import ee


def task_states(descriptions):
    wanted = set(descriptions)
    latest = {}
    for task in ee.data.getTaskList():
        name = task.get("description")
        if name in wanted:
            old = latest.get(name, {})
            if task.get("creation_timestamp_ms", 0) >= old.get("creation_timestamp_ms", -1):
                latest[name] = task
    return {name: latest.get(name, {}).get("state") for name in descriptions}


def buffer_collection(points, radius):
    features = [
        {
            "type": "Feature",
            "geometry": {"type": "Point", "coordinates": [point["X"], point["Y"]]},
            "properties": {"ptIDn": point["ptIDn"], "timestamp": point["timestamp"]},
        }
        for point in points
    ]
    collection = ee.FeatureCollection({"type": "FeatureCollection", "features": features})
    return collection.map(lambda feature: ee.Feature(feature).buffer(radius))


def product_image(product, year):
    start, end = f"{year}-01-01", f"{year + 1}-01-01"
    if product == "EVIc2":
        images = ee.ImageCollection("LANDSAT/COMPOSITES/C02/T1_L2_8DAY_EVI")
        return images.filterDate(start, end).select("EVI").toBands(), 30
    if product == "ALAN":
        images = ee.ImageCollection("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG")
        return images.filterDate(start, end).select("avg_rad").toBands(), 500
    if product == "DW":
        start = "2015-06-23" if year in (2015, 2016, 2017) else f"{year - 2}-01-01"
        end = f"{year + 2}-12-31"
        images = ee.ImageCollection("GOOGLE/DYNAMICWORLD/V1")
        return images.filterDate(start, end).select(["crops", "water", "trees"]).mean(), 10
    raise ValueError(f"Unknown landscape product: {product}")


def submit_exports(jobs, points, radius):
    states = task_states([job["description"] for job in jobs])
    reusable = {"READY", "RUNNING", "COMPLETED", "CANCEL_REQUESTED"}
    batches = {}
    for point in points:
        batches.setdefault((point["year"], point["batch"]), []).append(point)

    buffered = {}
    images = {}
    submitted = []
    for job in jobs:
        name = job["description"]
        if states[name] in reusable:
            continue
        batch_key = (job["year"], job["batch"])
        if batch_key not in buffered:
            buffered[batch_key] = buffer_collection(batches[batch_key], radius)
        image_key = (job["product"], job["year"])
        if image_key not in images:
            images[image_key] = product_image(*image_key)
        image, scale = images[image_key]
        reduced = image.reduceRegions(
            collection=buffered[batch_key], reducer=ee.Reducer.mean(), scale=scale
        )
        task = ee.batch.Export.table.toDrive(
            collection=reduced, description=name, folder=job["folder"],
            fileNamePrefix=name, fileFormat="CSV"
        )
        try:
            task.start()
        except Exception as error:
            raise RuntimeError(f"Could not submit landscape export {name}") from error
        submitted.append(name)
    return submitted


def main():
    action, request_path = sys.argv[1:]
    request = json.loads(Path(request_path).read_text(encoding="utf-8"))
    ee.Initialize(project=os.environ.get("EARTHENGINE_PROJECT") or None)
    if action == "status":
        result = task_states(request["descriptions"])
    elif action == "submit":
        result = submit_exports(request["jobs"], request["points"], request["radius"])
    else:
        raise ValueError(f"Unknown Earth Engine action: {action}")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
