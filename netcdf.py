from pathlib import Path
import re
import numpy as np

from .core import DURATIONS, Cell, cell_index, nearest_cell


def _version_tuple(path):
    match = re.search(r"(\d+(?:\.\d+)*)", pxr_version(path))
    return tuple(int(part) for part in match.group(1).split(".")) if match else ()


def find_pxr_file(folder):
    if not folder:
        return None
    files = sorted(Path(folder).glob("pxr2-*.nc"), key=_version_tuple)
    return files[-1] if files else None


def pxr_version(path):
    stem = Path(path).stem
    return "v" + stem.split("-", 1)[1] if "-" in stem else stem


def _check_v2(path, version_attr=None):
    version_text = version_attr or pxr_version(path).lstrip("v")
    match = re.match(r"(\d+)", str(version_text))
    if match and int(match.group(1)) < 2:
        raise ValueError(
            f"{Path(path).name} is PXR-2 v{version_text} (Gumbel), not v2.x (GEV with kappa=-0.114). "
            "Download pxr2-2.1.0.nc from https://doi.org/10.5281/zenodo.2616438."
        )


def _read_with_gdal(path, i, j):
    from osgeo import gdal

    ds = gdal.OpenEx(str(path), gdal.OF_MULTIDIM_RASTER)
    if ds is None:
        raise OSError(f"Could not open {path}")
    root = ds.GetRootGroup()
    if root is None:
        raise OSError(f"No root group in {path}")
    ver_attr = root.GetAttribute("version")
    version = str(ver_attr.Read()) if ver_attr is not None else None

    def open_arr(name):
        arr = root.OpenMDArray(name)
        if arr is None:
            raise ValueError(f"Missing variable {name!r} in {path}")
        return arr

    durations = open_arr("duration").ReadAsArray()
    file_lat = float(open_arr("latitude").ReadAsArray(array_start_idx=[i], count=[1])[0])
    file_lon = float(open_arr("longitude").ReadAsArray(array_start_idx=[j], count=[1])[0])
    count = len(durations)
    mu = open_arr("location").ReadAsArray(array_start_idx=[i, j, 0], count=[1, 1, count]).ravel()
    sigma = open_arr("scale").ReadAsArray(array_start_idx=[i, j, 0], count=[1, 1, count]).ravel()
    return version, durations, file_lat, file_lon, mu, sigma


def _read_with_netcdf4(path, i, j):
    import netCDF4

    with netCDF4.Dataset(str(path)) as nc:
        version = getattr(nc, "version", None)
        for name in ("duration", "latitude", "longitude", "location", "scale"):
            if name not in nc.variables:
                raise ValueError(f"Missing variable {name!r} in {path}")
        durations = np.asarray(nc["duration"][:])
        file_lat = float(nc["latitude"][i])
        file_lon = float(nc["longitude"][j])
        mu = np.asarray(nc["location"][i, j, :]).ravel()
        sigma = np.asarray(nc["scale"][i, j, :]).ravel()
        return version, durations, file_lat, file_lon, mu, sigma


def read_cell(path, lat, lon):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"PXR-2 file not found: {path}")

    clat, clon = nearest_cell(lat, lon)
    i, j = cell_index(clat, clon)

    try:
        version, durations, file_lat, file_lon, mu, sigma = _read_with_gdal(path, i, j)
    except ImportError:
        try:
            version, durations, file_lat, file_lon, mu, sigma = _read_with_netcdf4(path, i, j)
        except ImportError as exc:
            raise ImportError("Reading PXR-2 NetCDF requires osgeo.gdal (QGIS) or netCDF4.") from exc

    _check_v2(path, version)
    if tuple(int(d) for d in durations) != DURATIONS:
        raise ValueError(f"Unexpected PXR-2 durations in {path}: {list(durations)}")
    if abs(file_lat - clat) > 1e-4 or abs(file_lon - clon % 360) > 1e-4:
        raise ValueError(f"Unexpected PXR-2 grid in {path}: cell {i},{j} is {file_lat},{file_lon}")

    mu = np.asarray(mu, float)
    sigma = np.asarray(sigma, float)
    if np.any(~np.isfinite(mu)) or np.any(~np.isfinite(sigma)) or np.any(mu < 0) or np.any(sigma < 0):
        raise ValueError(f"Invalid GEV parameters at cell {clat:.2f}, {clon:.2f} in {path}")

    return Cell(lat=clat, lon=clon, durations=np.asarray(durations, float), mu=mu, sigma=sigma)
