"""Lagos Sentinel-1 surface-water change detection and exposure package.

On import, point GDAL/PROJ at the data files bundled with the rasterio wheel.
Machines with another GIS stack installed (e.g. PostGIS, QGIS) often export a
global PROJ_LIB/GDAL_DATA pointing to an incompatible PROJ database, which
makes every EPSG lookup fail.
"""
import importlib.util as _ilu
import os as _os

_spec = _ilu.find_spec("rasterio")
if _spec and _spec.submodule_search_locations:
    _base = _spec.submodule_search_locations[0]
    _proj = _os.path.join(_base, "proj_data")
    _gdal = _os.path.join(_base, "gdal_data")
    if _os.path.isdir(_proj):
        _os.environ["PROJ_DATA"] = _proj
        _os.environ["PROJ_LIB"] = _proj
    if _os.path.isdir(_gdal):
        _os.environ["GDAL_DATA"] = _gdal

__version__ = "1.1.0"
