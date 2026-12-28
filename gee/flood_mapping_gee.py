"""Google Earth Engine alternative to the Lagos workflow (optional, NEVER EXECUTED).

The published results were produced with the Planetary Computer RTC workflow
(notebooks/). This script reproduces the core change detection on Earth
Engine's ``COPERNICUS/S1_GRD`` collection so the two processing chains can be
compared. Note the product difference: GEE S1_GRD is sigma0 (dB), calibrated,
thermal-noise-removed and orthorectified with SRTM/ASTER DEM, *without*
radiometric terrain flattening; the RTC product used in the main workflow is
terrain-flattened gamma0. Thresholds therefore differ slightly.

Authentication (one-off, done by the user):
    pip install earthengine-api
    earthengine authenticate              # opens a browser, Google account
    # a Google Cloud project with the Earth Engine API enabled is required:
    python gee/flood_mapping_gee.py --project YOUR_CLOUD_PROJECT

Status: written against the documented Earth Engine Python API; it has NEVER
been executed. No Earth Engine credentials existed in the working environment,
and no number in the report, README or outputs comes from Earth Engine. All
published results come from Microsoft Planetary Computer `sentinel-1-rtc`
items accessed remotely (see docs/data_provenance.md). Note also that this
script uses JRC/GSW1_4 (v1.4), whereas the main workflow used JRC GSW v1.3 from
Planetary Computer.
"""
import argparse

import ee

# FAO GAUL 2015 level-1 boundaries (long-standing EE catalogue asset). The main
# workflow uses geoBoundaries (GRID3), so the boundary differs slightly; for an
# exact match upload data/raw/geoBoundaries_NGA_ADM1.gpkg as an EE asset.
LAGOS_ADM1 = "FAO/GAUL/2015/level1"
PRE = ("2026-06-18", "2026-06-19")
POST = ("2026-06-30", "2026-07-01")
REL_ORBIT = 95


def s1_image(aoi, start, end):
    col = (ee.ImageCollection("COPERNICUS/S1_GRD")
           .filterBounds(aoi).filterDate(start, end)
           .filter(ee.Filter.eq("instrumentMode", "IW"))
           .filter(ee.Filter.eq("orbitProperties_pass", "DESCENDING"))
           .filter(ee.Filter.eq("relativeOrbitNumber_start", REL_ORBIT))
           .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
           .select(["VV", "VH"]))
    return col.mosaic().clip(aoi), col


def lee_like(img_db, radius=2):
    """Boxcar mean in linear power (EE has no built-in Lee filter); 5x5 window."""
    lin = ee.Image(10).pow(img_db.divide(10))
    sm = lin.focal_mean(radius=radius, kernelType="square", units="pixels")
    return sm.log10().multiply(10).rename(img_db.bandNames())


def otsu(histogram):
    """Otsu threshold from an ee.Dictionary histogram (standard EE recipe)."""
    counts = ee.Array(ee.Dictionary(histogram).get("histogram"))
    means = ee.Array(ee.Dictionary(histogram).get("bucketMeans"))
    size = means.length().get([0])
    total = counts.reduce(ee.Reducer.sum(), [0]).get([0])
    mean = counts.multiply(means).reduce(ee.Reducer.sum(), [0]).get([0]).divide(total)
    indices = ee.List.sequence(1, size)

    def bss(i):
        a_counts = counts.slice(0, 0, i)
        a_count = a_counts.reduce(ee.Reducer.sum(), [0]).get([0])
        a_means = means.slice(0, 0, i)
        a_mean = a_means.multiply(a_counts).reduce(ee.Reducer.sum(), [0]).get([0]).divide(a_count)
        b_count = total.subtract(a_count)
        b_mean = total.multiply(mean).subtract(a_count.multiply(a_mean)).divide(b_count)
        return a_count.multiply(a_mean.subtract(mean).pow(2)).add(b_count.multiply(b_mean.subtract(mean).pow(2)))

    return means.sort(ee.Array(indices.map(bss))).get([-1])


def main(project, export=False):
    ee.Initialize(project=project)
    aoi = ee.FeatureCollection(LAGOS_ADM1).filter(ee.Filter.eq("ADM0_NAME", "Nigeria")) \
        .filter(ee.Filter.eq("ADM1_NAME", "Lagos")).geometry()
    pre, pre_col = s1_image(aoi, *PRE)
    post, post_col = s1_image(aoi, *POST)
    print("pre scenes:", pre_col.aggregate_array("system:index").getInfo())
    print("post scenes:", post_col.aggregate_array("system:index").getInfo())
    pre_f, post_f = lee_like(pre.select("VV")), lee_like(post.select("VV"))
    hist = post_f.reduceRegion(ee.Reducer.histogram(255, 0.1), aoi, 30, maxPixels=1e10, bestEffort=True).get("VV")
    t_post = ee.Number(otsu(hist))
    hist_pre = pre_f.reduceRegion(ee.Reducer.histogram(255, 0.1), aoi, 30, maxPixels=1e10, bestEffort=True).get("VV")
    t_pre = ee.Number(otsu(hist_pre))
    print("Otsu thresholds (global, sigma0 dB): post", t_post.getInfo(), "pre", t_pre.getInfo())
    perm = ee.Image("JRC/GSW1_4/GlobalSurfaceWater").select("occurrence").gte(80).unmask(0)
    slope = ee.Terrain.slope(ee.ImageCollection("COPERNICUS/DEM/GLO30").select("DEM").mosaic())
    flood = (post_f.lt(t_post).And(pre_f.gte(t_pre)).And(post_f.subtract(pre_f).lt(-3))
             .And(perm.Not()).And(slope.lte(5)))
    flood = flood.updateMask(flood.connectedPixelCount(8, True).gte(8)).selfMask().rename("flood")
    area = flood.multiply(ee.Image.pixelArea()).reduceRegion(ee.Reducer.sum(), aoi, 10, maxPixels=1e11)
    print("GEE flood area (km2):", ee.Number(area.get("flood")).divide(1e6).getInfo())
    if export:
        ee.batch.Export.image.toDrive(flood.toByte(), description="lagos_flood_gee_20260630", region=aoi,
                                      scale=10, crs="EPSG:32631", maxPixels=1e11).start()
        print("Export task started (check https://code.earthengine.google.com/tasks)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True, help="Google Cloud project registered for Earth Engine")
    ap.add_argument("--export", action="store_true")
    a = ap.parse_args()
    main(a.project, a.export)
