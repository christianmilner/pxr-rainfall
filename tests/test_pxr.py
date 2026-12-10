"""Run with QGIS's Python:  PXR2_FILE=/path/to/pxr2-2.1.0.nc <QGIS python> tests/test_pxr.py"""
import csv
import io
import os
from pathlib import Path
import sys
import tempfile
import warnings

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from pxr_rainfall.core import (
    AEPS,
    DURATIONS,
    Cell,
    aep_text,
    cell_index,
    cells_in_extent,
    chicago,
    csv_rows,
    depth_at,
    design_storm,
    event_name,
    feh,
    fit_sherman,
    intensity,
    nearest_cell,
    parse_aep,
    parse_step,
    peak_time,
    profile_tag,
    rise_to_peak,
    sherman_chicago,
    step_label,
    valid_steps,
)
from pxr_rainfall.netcdf import _check_v2, _version_tuple, find_pxr_file
from pxr_rainfall.plots import draw_hyetograph, draw_idf, qt_backend, save_png

power = np.array(DURATIONS, float)
synth_depths = 30 * power ** 0.3
p = lambda d: 30 * d ** 0.3

# Log-log interpolation, zero window, bounds, zero-rain cells
assert np.allclose(depth_at([5, 7, 100], DURATIONS, synth_depths), [p(5), p(7), p(100)])
assert depth_at(0, DURATIONS, synth_depths)[0] == 0
for bad in (-1, 0.5, 361):
    try:
        depth_at(bad, DURATIONS, synth_depths)
        raise AssertionError(f"depth_at({bad}) should raise")
    except ValueError:
        pass

assert np.allclose(depth_at([0, 0.25, 4], DURATIONS, np.zeros_like(power), extend_below=True), [0, 0, 0])

# Monotonic clamping
assert np.isclose(depth_at(2, [1, 2, 3], [10, 9, 12], extend_below=True)[0], 10)
assert np.isclose(depth_at(0.5, [1, 2, 3], [10, 9, 12], extend_below=True)[0], 10)

# GEV return levels (Hosking kappa = -0.114)
assert np.isclose(intensity(30, 8, 0.01), 78.4, atol=0.05)
assert np.isclose(intensity(30, 8, 0.5), 33.0, atol=0.05)

# Chicago peak placement and integration
assert peak_time(5, 1, 0.5) == 2.5
assert np.allclose(
    chicago(DURATIONS, synth_depths, 5, 1, 2.5),
    [(p(5) - p(3)) / 2, (p(3) - p(1)) / 2, p(1), (p(3) - p(1)) / 2, (p(5) - p(3)) / 2],
)
assert peak_time(4, 1, 0.5) == 2.0
assert np.allclose(chicago(DURATIONS, synth_depths, 4, 1, 2.0)[1:3], p(2) / 2)
assert peak_time(8, 2, 3.5 / 8) == 3.0
assert peak_time(12, 1, 0.3) == 4.0

# Sub-hourly Chicago matches hourly totals
mu, sigma = 4.2 * power ** -0.55, 1.0 * power ** -0.6
for D in (1, 3, 4, 6, 24):
    for r in (0.3, 0.5, 0.7):
        hourly = design_storm(DURATIONS, mu, sigma, 0.01, D, 1, r)
        assert not hourly.extrapolated
        for sub in (0.5, 0.25, 1 / 12):
            s = design_storm(DURATIONS, mu, sigma, 0.01, D, sub, r)
            assert s.extrapolated and len(s.blocks) == round(D / sub)
            assert np.allclose(s.blocks.reshape(-1, round(1 / sub)).sum(axis=1), hourly.blocks)
            assert np.isclose(s.blocks.sum(), hourly.total)

# FEH summer and winter profiles
for season, central in (("summer", 0.583), ("winter", 0.524)):
    b = feh(100, 4, 0.25, season)
    assert len(b) == 16 and np.isclose(b.sum(), 100) and np.allclose(b, b[::-1])
    assert np.isclose(b[6:10].sum(), 100 * central, atol=0.05)
for season in ("summer", "winter"):
    for D, step in ((360, 1), (144, 0.25), (4, 1 / 12), (5, 1)):
        b = feh(100, D, step, season)
        half = b[:(len(b) + 1) // 2]
        assert np.all(np.diff(half) >= 0) and np.allclose(b, b[::-1]) and np.isclose(b.sum(), 100)

# Sherman Chicago: single peak, symmetry at r=0.5, zero-rain cell, profile tags
assert profile_tag("chicago") == "Chicago" and profile_tag("sherman") == "Sherman" and profile_tag("summer") == "FEHsummer"
assert fit_sherman(DURATIONS, np.zeros_like(power)) == (0.0, 0.0)
assert np.all(sherman_chicago(0.0, 0.0, 4, 1 / 12) == 0)
for D, step in ((1, 1), (2, 1), (4, 1 / 12), (4, 1), (24, 1)):
    for r in (0.1, 0.3, 0.5, 0.7, 0.9):
        sh = design_storm(DURATIONS, mu, sigma, 0.01, D, step, r=r, profile="sherman")
        assert len(sh.blocks) == round(D / step) and np.isclose(sh.total, sh.blocks.sum())
        assert sh.extrapolated == (step < 1)
        assert int(np.sum(sh.blocks >= sh.blocks.max() - 1e-9)) == 1
sh_sym = design_storm(DURATIONS, mu, sigma, 0.5, 4, 1 / 12, r=0.5, profile="sherman")
assert np.allclose(sh_sym.blocks[1:24], sh_sym.blocks[25:][::-1])
sh_1h = design_storm(DURATIONS, mu, sigma, 0.5, 4, 1, r=0.5, profile="sherman")
assert np.isclose(sh_sym.total, sh_1h.total)

# Sorting to peak
assert list(rise_to_peak(np.array([1, 3, 2, 9, 2, 4, 1.0]), 4)) == [1, 2, 3, 9, 4, 2, 1]

# Steps, labels, parsing
assert valid_steps([4, 6]) == [1 / 12, 0.25, 0.5, 1, 2]
assert valid_steps([1]) == [1 / 12, 0.25, 0.5, 1]
assert [step_label(s) for s in (1 / 12, 0.25, 0.5, 1, 24)] == ["5 min", "15 min", "30 min", "1 h", "24 h"]
assert parse_step("5m") == 1 / 12 and parse_step("15min") == 0.25 and parse_step("2h") == 2
assert parse_aep("1") == ("1", 0.01) and parse_aep("100Y") == ("1", 0.01) and parse_aep("2Y") == ("50", 0.5)
assert parse_aep("0.5") == ("0.5", 0.005) and parse_aep("0.50") == ("0.5", 0.005) and parse_aep("0.5%") == ("0.5", 0.005)
assert parse_aep("0.4") == ("0.4", 0.004)
for bad_aep in ("0", "100", "100%", "-1", "1Y"):
    try:
        parse_aep(bad_aep)
        raise AssertionError(f"parse_aep({bad_aep!r}) should raise")
    except ValueError:
        pass
assert [aep_text(a) for a in (AEPS[0], AEPS[7])] == ["50% (2Y)", "1% (100Y)"]
assert event_name(AEPS[7], 4) == "0100R_4h"

# TUFLOW CSV: leading zero, trailing zero, no "-0", clean 5-min times
rows = csv_rows([("A", [1.0, 2.0]), ("B", [3.0, -1e-16, 5.25])], 2)
assert rows == [
    ["Time", "A", "B"],
    ["0", "0", "0"],
    ["2", "1", "3"],
    ["4", "2", "0"],
    ["6", "0", "5.25"],
    ["8", "0", "0"],
], rows
times_5m = [row[0] for row in csv_rows([("A", [1.0] * 12)], 1 / 12)]
assert times_5m[:5] == ["Time", "0", "0.083333", "0.166667", "0.25"] and times_5m[-2:] == ["1", "1.083333"]

# Grid cells, antimeridian & cap
assert nearest_cell(51.5, -0.12) == (51.5, 0.0)
assert nearest_cell(10.0, 179.95) == (10.0, -180.0)
assert cell_index(51.5, -0.25) == (154, 1439)
assert cells_in_extent(-0.2, 51.4, 0.2, 51.6) == [(51.5, -0.25), (51.5, 0.0), (51.5, 0.25)]
assert cells_in_extent(179.5, -17.0, 180.0, -16.75) == [
    (-17.0, 179.5), (-17.0, 179.75), (-17.0, 180.0),
    (-16.75, 179.5), (-16.75, 179.75), (-16.75, 180.0),
]
full_band = cells_in_extent(-180, 51.0, 180, 51.2)
assert len(full_band) == len(set(full_band)) == 2880
assert cells_in_extent(-1e9, -90, 1e9, 90) is None

# Version sorting & v1 rejection
assert _version_tuple("pxr2-1.0.0.nc") == (1, 0, 0)
assert _version_tuple("pxr2-2.2.0.nc") == (2, 2, 0)
assert _version_tuple("pxr2-2.10.0.nc") == (2, 10, 0)
with tempfile.TemporaryDirectory() as td:
    for name in ("pxr2-2.10.0.nc", "pxr2-2.2.0.nc", "pxr2-1.0.0.nc"):
        (Path(td) / name).write_text("")
    assert find_pxr_file(td).name == "pxr2-2.10.0.nc"
try:
    _check_v2("pxr2-1.0.0.nc")
    raise AssertionError("v1.0.0 should be rejected")
except ValueError:
    pass

# Plots (including matplotlib 3.3 compatibility and native Qt toolbar)
assert all(qt_backend())
cell = Cell(lat=51.5, lon=-0.25, durations=power, mu=mu, sigma=sigma)
storm = design_storm(DURATIONS, mu, sigma, 0.01, 4, 1 / 12)
with tempfile.TemporaryDirectory() as td, warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    p1, p2 = Path(td) / "hyeto.png", Path(td) / "idf.png"
    save_png(p1, lambda ax: draw_hyetograph(ax, storm.blocks, 1 / 12, "Hyetograph"))
    save_png(p2, lambda ax: draw_idf(ax, cell, [AEPS[7]], (AEPS[7], 4), 1.0, "IDF", below=1 / 12, sherman_max=12.0))
    assert p1.stat().st_size > 1000 and p2.stat().st_size > 1000
    assert not [w for w in caught if "dpi" in str(w.message)], [str(w.message) for w in caught]

# Real file & CLI end-to-end
nc = os.environ.get("PXR2_FILE")
if nc:
    from pxr_rainfall.cli import main as cli_main
    from pxr_rainfall.netcdf import read_cell

    real = read_cell(nc, 51.5, -0.25)
    assert (real.lat, real.lon) == (51.5, -0.25)
    depth = intensity(real.mu, real.sigma, 0.01) * real.durations
    assert np.isclose(depth[0], 10.8, atol=0.05) and np.isclose(depth[4], 34.3, atol=0.05)

    # Sherman parity against SCALGO UK test point (-2.02698, 51.99165)
    uk = read_cell(nc, 51.99165, -2.02698)
    uk_t2 = design_storm(uk.durations, uk.mu, uk.sigma, 0.5, 4, 1 / 12, profile="sherman")
    uk_t100 = design_storm(uk.durations, uk.mu, uk.sigma, 0.01, 4, 1 / 12, profile="sherman")
    assert np.isclose(uk_t2.blocks.max() * 12, 7.0027, atol=0.002) and np.isclose(uk_t2.total, 11.94, atol=0.01)
    assert np.isclose(uk_t100.blocks.max() * 12, 15.0105, atol=0.002) and np.isclose(uk_t100.total, 29.00, atol=0.01)

    with tempfile.TemporaryDirectory() as td:
        csv_file = Path(td) / "out.csv"
        charts = Path(td) / "charts"
        rc = cli_main([
            "--file", nc, "--lat", "51.99", "--lon", "-2.02",
            "--aep", "2Y", "50%", "--duration", "4", "4", "--step", "5m",
            "--csv", str(csv_file), "--charts", str(charts),
        ])
        assert rc == 0
        with open(csv_file) as fh:
            parsed = list(csv.reader(fh))
        assert parsed[0] == ["Time", "0002R_4h"]
        assert parsed[1] == ["0", "0"] and parsed[-1] == ["4.083333", "0"]
        assert len(parsed) == 51  # header + t=0 + 48 blocks + trailing 0
        assert (charts / "PXR2_52.00_-2.00_Chicago_IDF.png").exists()
        assert (charts / "PXR2_52.00_-2.00_Chicago_0002R_4h.png").exists()

        rc_sh = cli_main([
            "--file", nc, "--lat", "51.99", "--lon", "-2.02",
            "--aep", "2Y", "--duration", "4", "--step", "5m", "--profile", "sherman",
            "--charts", str(charts),
        ])
        assert rc_sh == 0
        assert (charts / "PXR2_52.00_-2.00_Sherman_IDF.png").exists()
        assert (charts / "PXR2_52.00_-2.00_Sherman_0002R_4h.png").exists()
    print("test_pxr: real-file and CLI checks passed")

print("test_pxr: all passed")
