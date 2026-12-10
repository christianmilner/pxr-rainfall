# Design Rainfall (PXR)

Standalone QGIS plugin (QGIS 3.28+ / QGIS 4) and command-line tool for generating design rainfall hyetographs and IDF curves from **PXR-2 v2.x** (Courty et al. 2019, `pxr2-2.1.0.nc` from [Zenodo 2616438](https://doi.org/10.5281/zenodo.2616438)).

> PXR-2 is a ~31 km ERA5 grid-cell average and underestimates short-duration point rainfall. In the UK, use FEH22 via ReFH2 for formal design work.

## QGIS plugin
- Adds a **Design Rainfall (PXR)** toolbar button that toggles a native right-hand QGIS dock panel (plus **Plugins → Design Rainfall (PXR)** menu entries), keeping the map canvas visible while picking cells.
- Point **Settings…** at the folder holding `pxr2-2.1.0.nc` (automatically inherits any folder previously configured in BMT Tools).
- Exports TUFLOW-ready rainfall CSVs (`Time` in decimal hours, incremental depth in **mm per step**, with leading and trailing `0` rows) and a labelled QGIS cell layer. Interactive charts can be zoomed, panned, and saved directly from Matplotlib's toolbar.

Build a distributable ZIP:
```bash
python3 build_zip.py
```

## Command-line usage
No QGIS needed if `netCDF4` is installed (or run with QGIS's `python3`, which provides `osgeo.gdal`):

```bash
PYTHONPATH=.. python3 -m pxr_rainfall \
  --file ~/Development/pxr/pxr2-2.1.0.nc \
  --lat 51.99 --lon -2.02 \
  --aep 50 10 1 \
  --duration 1 4 24 \
  --step 5m \
  --profile chicago \
  --csv storm.csv \
  --charts charts/
```

- Set `PXR2_FILE` to omit `--file`.
- Use `--csv -` to write the TUFLOW CSV directly to stdout.
- `--aep` accepts percentages (`50`, `1%`, `0.5`) or return periods (`2Y`, `100Y`).
- `--step` accepts `5m`, `15m`, `30m`, `1h`, `2h`, etc., or decimal hours.

## Modules
- `core.py` — GEV return levels, log–log depth curve, Chicago & FEH profiles, TUFLOW CSV formatting, grid cell maths (NumPy only).
- `netcdf.py` — PXR-2 v2.x reader (`osgeo.gdal` or `netCDF4`) with version and NaN validation.
- `cli.py` / `__main__.py` — CLI entry point over `core`, `netcdf`, and `plots`.
- `plots.py` — Matplotlib hyetograph and IDF charts (compatible with matplotlib 3.3+).
- `layers.py`, `dock.py`, `plugin.py` — QGIS layers, native dockable panel, and toolbar plugin wrapper.

## Tests
```bash
PXR2_FILE=~/Development/pxr/pxr2-2.1.0.nc /Applications/QGIS.app/Contents/MacOS/bin/python3 tests/test_pxr.py
```
