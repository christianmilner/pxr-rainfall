import argparse
import csv
import os
from pathlib import Path
import sys

from .core import (
    DURATIONS,
    PROFILES,
    SHERMAN_FIT_MAX,
    aep_text,
    csv_rows,
    design_storm,
    distance_km,
    event_name,
    parse_aep,
    parse_step,
    profile_tag,
    step_label,
)
from .netcdf import find_pxr_file, pxr_version, read_cell


def _resolve_file(file_arg):
    target = file_arg or os.environ.get("PXR2_FILE")
    if not target:
        raise SystemExit("Pass --file /path/to/pxr2-2.1.0.nc (or a folder), or set PXR2_FILE.")
    path = Path(target).expanduser()
    if path.is_dir():
        found = find_pxr_file(path)
        if found is None:
            raise SystemExit(f"No pxr2-*.nc file found in {path}")
        return found
    return path


def _build_parser():
    p = argparse.ArgumentParser(
        prog="pxr_rainfall",
        description="Compute PXR-2 design rainfall hyetographs (TUFLOW CSV and optional PNG charts).",
    )
    p.add_argument("--file", "-f", help="Path to pxr2-2.x.nc or folder containing it (default: $PXR2_FILE)")
    p.add_argument("--lat", type=float, required=True, help="Latitude in degrees (-90 to 90)")
    p.add_argument("--lon", type=float, required=True, help="Longitude in degrees (-180 to 180)")
    p.add_argument("--aep", nargs="+", default=["1"], help="AEP(s) in %% or return periods, e.g. 50 10 1 or 2Y 100Y")
    p.add_argument("--duration", "-d", nargs="+", type=int, default=[4], help="Storm duration(s) in hours (1-360)")
    p.add_argument("--step", "-s", default="1h", help="Time step, e.g. 5m, 15m, 30m, 1h, 2h (default: 1h)")
    p.add_argument("--profile", "-p", choices=list(PROFILES), default="chicago", help="Storm profile (default: chicago)")
    p.add_argument("--peak", "-r", type=float, default=0.5, help="Chicago peak position 0.1-0.9 (default: 0.5)")
    p.add_argument("--multiplier", "-m", type=float, default=1.0, help="Depth multiplier (default: 1.0)")
    p.add_argument("--csv", dest="csv_out", help="Write TUFLOW CSV to path (use '-' for stdout)")
    p.add_argument("--charts", dest="charts_dir", help="Save IDF and hyetograph PNGs into this folder")
    p.add_argument("--show", action="store_true", help="Open interactive matplotlib window for the first event")
    return p


def main(argv=None):
    args = _build_parser().parse_args(argv)
    if not -90 <= args.lat <= 90 or not -180 <= args.lon <= 180:
        raise SystemExit("Latitude must be in -90..90 and longitude in -180..180.")
    if not 0.1 <= args.peak <= 0.9:
        raise SystemExit("--peak must be between 0.1 and 0.9.")
    if args.multiplier <= 0:
        raise SystemExit("--multiplier must be positive.")

    step = parse_step(args.step)
    aeps = list(dict.fromkeys(parse_aep(item) for item in args.aep))
    durations = list(dict.fromkeys(args.duration))
    for dur in durations:
        if dur not in DURATIONS:
            raise SystemExit(f"Duration {dur} h is not in PXR-2 ({', '.join(str(d) for d in DURATIONS)}).")
        if abs(dur / step - round(dur / step)) > 1e-9:
            raise SystemExit(f"Time step {step_label(step)} does not divide duration {dur} h.")

    path = _resolve_file(args.file)
    cell = read_cell(path, args.lat, args.lon)
    dist = distance_km(args.lat, args.lon, cell.lat, cell.lon)

    storms = []
    for aep in aeps:
        for dur in durations:
            storm = design_storm(
                cell.durations, cell.mu, cell.sigma, aep[1], dur, step,
                r=args.peak, multiplier=args.multiplier, profile=args.profile,
            )
            storms.append((event_name(aep, dur), aep, dur, storm))

    rows = csv_rows([(name, s.blocks) for name, _, _, s in storms], step)
    if args.csv_out == "-":
        csv.writer(sys.stdout).writerows(rows)
    else:
        if args.csv_out:
            out_path = Path(args.csv_out)
            out_path.parent.mkdir(parents=True, exist_ok=True)
            with open(out_path, "w", newline="") as fh:
                csv.writer(fh).writerows(rows)

        print(f"PXR-2 {pxr_version(path)} | cell ({cell.lat:.2f}, {cell.lon:.2f}), {dist:.1f} km from point")
        print(f"Profile: {PROFILES[args.profile][0]} | step: {step_label(step)} | multiplier: {args.multiplier:g}x")
        print()
        print(f"{'Event':<12} {'AEP':<14} {'Dur':>5} {'Total (mm)':>11} {'Peak (mm)':>10} {'Peak (mm/h)':>12}")
        for name, aep, dur, s in storms:
            peak_mm = float(s.blocks.max())
            print(f"{name:<12} {aep_text(aep):<14} {dur:>4}h {s.total:>11.2f} {peak_mm:>10.3f} {peak_mm / step:>12.2f}")
        if args.csv_out:
            print(f"\nWrote {args.csv_out}")

    if args.charts_dir:
        from .plots import draw_hyetograph, draw_idf, save_png

        charts_dir = Path(args.charts_dir)
        charts_dir.mkdir(parents=True, exist_ok=True)
        base = f"PXR2_{cell.lat:.2f}_{cell.lon:.2f}_{profile_tag(args.profile)}"
        below = step if step < 1 and args.profile in ("chicago", "sherman") else None
        sherman_max = max(SHERMAN_FIT_MAX, max(durations)) if args.profile == "sherman" else None
        source = f"PXR-2 {pxr_version(path)}, cell {cell.lat:.2f}, {cell.lon:.2f}"
        mult = f" (depth x {args.multiplier:.2f})" if abs(args.multiplier - 1) > 1e-9 else ""

        save_png(
            charts_dir / f"{base}_IDF.png",
            lambda ax: draw_idf(ax, cell, aeps, (aeps[0], durations[0]), args.multiplier, f"IDF curves{mult}\n{source}", below, sherman_max),
        )
        for name, aep, dur, s in storms:
            extra = " · extrapolated below 1 h" if s.extrapolated else ""
            title = f"{aep_text(aep)}, {dur} h · Total depth {s.total:.1f} mm{mult}\n{source} · {PROFILES[args.profile][0]}{extra}"
            save_png(charts_dir / f"{base}_{name}.png", lambda ax, st=s, t=title: draw_hyetograph(ax, st.blocks, step, t))
        if args.csv_out != "-":
            print(f"Saved {len(storms) + 1} chart(s) to {charts_dir}")

    if args.show:
        import matplotlib.pyplot as plt
        from .plots import draw_hyetograph, draw_idf

        _, first_aep, first_dur, first_storm = storms[0]
        below = step if step < 1 and args.profile in ("chicago", "sherman") else None
        sherman_max = max(SHERMAN_FIT_MAX, first_dur) if args.profile == "sherman" else None
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
        draw_hyetograph(ax1, first_storm.blocks, step, f"{PROFILES[args.profile][0]}, {step_label(step)} steps")
        draw_idf(ax2, cell, aeps, (first_aep, first_dur), args.multiplier, "IDF curves", below, sherman_max)
        fig.suptitle(f"{aep_text(first_aep)}, {first_dur} h · Total {first_storm.total:.1f} mm · PXR-2 {pxr_version(path)}")
        fig.tight_layout()
        plt.show()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
