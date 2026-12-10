from dataclasses import dataclass
import math
import numpy as np

KAPPA = -0.114
DURATIONS = (1, 2, 3, 4, 6, 8, 10, 12, 18, 24, 48, 72, 96, 120, 144, 192, 240, 288, 360)
STEPS = (1 / 12, 0.25, 0.5, 1, 2, 3, 4, 6, 12, 24)
CELL = 0.25

AEPS = (
    ("50", 0.5),
    ("20", 0.2),
    ("10", 0.1),
    ("5", 0.05),
    ("3.33", 1 / 30),
    ("2", 0.02),
    ("1.33", 1 / 75),
    ("1", 0.01),
    ("0.5", 0.005),
    ("0.2", 0.002),
    ("0.1", 0.001),
)

PROFILES = {
    "chicago": ("Chicago", None, None),
    "sherman": ("Chicago (Sherman)", None, None),
    "summer": ("FEH 50% summer", 0.1, 0.815),
    "winter": ("FEH 75% winter", 0.06, 1.026),
}

# shortcut: fixed b=0.5 h (30 min) and 1-12 h fit window match SCALGO on 4 h storms;
# revisit if SCALGO's window scales with storm duration above 12 h.
SHERMAN_B = 0.5
SHERMAN_FIT_MAX = 12.0


@dataclass(frozen=True)
class Cell:
    lat: float
    lon: float
    durations: np.ndarray
    mu: np.ndarray
    sigma: np.ndarray


@dataclass(frozen=True)
class Storm:
    blocks: np.ndarray
    total: float
    extrapolated: bool


def intensity(mu, sigma, aep):
    if not 0 < aep < 1:
        raise ValueError(f"AEP must be between 0 and 1, got {aep}")
    y = -math.log(1 - aep)
    return np.asarray(mu, float) + np.asarray(sigma, float) / KAPPA * (1 - y ** KAPPA)


def depth_at(x, durations, depths, extend_below=False):
    d = np.asarray(durations, float)
    raw = np.asarray(depths, float)
    if np.any(~np.isfinite(raw)) or np.any(raw < 0):
        raise ValueError("Depths must be finite and non-negative")
    held = np.maximum.accumulate(raw)

    x = np.atleast_1d(np.asarray(x, float))
    if np.any(x < -1e-9):
        raise ValueError(f"Negative duration window: {x.min():g} h")
    if np.all(held == 0):
        return np.zeros_like(x)
    if held[0] <= 0:
        raise ValueError("Shortest duration depth must be positive")

    out = np.zeros_like(x)
    nonzero = x > 1e-9
    inside = x[nonzero]
    if inside.size == 0:
        return out
    short = inside < d[0] - 1e-9
    if (np.any(short) and not extend_below) or np.any(inside > d[-1] + 1e-9):
        raise ValueError(f"Window outside {d[0]:g}-{d[-1]:g} h: {inside.min():g}-{inside.max():g} h")

    log_d, log_p = np.log(d), np.log(held)
    slope = (log_p[1] - log_p[0]) / (log_d[1] - log_d[0])
    log_x = np.log(inside)
    values = np.interp(np.clip(log_x, log_d[0], log_d[-1]), log_d, log_p)
    values[short] = log_p[0] + slope * (log_x[short] - log_d[0])
    out[nonzero] = np.exp(values)
    return out


def rise_to_peak(blocks, split):
    return np.concatenate([np.sort(blocks[:split]), np.sort(blocks[split:])[::-1]])


def _step_bounds(tp, step):
    below = math.floor(tp / step + 1e-9) * step
    if abs(tp - below) < 1e-9:
        return tp - step, tp + step
    return below, below + step


def peak_time(duration, step, r, shortest=1.0):
    n = round(duration / step)
    candidates = [((k + 0.5) * step, 0) for k in range(n)] + [(k * step, 1) for k in range(1, n)]
    allowed = []
    for tp, is_boundary in candidates:
        rr = tp / duration
        lower, upper = _step_bounds(tp, step)
        if (tp - lower) / rr >= shortest - 1e-9 and (upper - tp) / (1 - rr) >= shortest - 1e-9:
            allowed.append((abs(tp - r * duration), is_boundary, tp))
    return min(allowed)[2]


def chicago(durations, depths, duration, step, tp, extend_below=False):
    r = tp / duration
    t = np.arange(0, duration + step / 2, step, dtype=float)
    before = t <= tp
    cum = np.empty_like(t)
    total = depth_at(duration, durations, depths, extend_below)[0]
    cum[before] = r * total - r * depth_at((tp - t[before]) / r, durations, depths, extend_below)
    cum[~before] = r * total + (1 - r) * depth_at((t[~before] - tp) / (1 - r), durations, depths, extend_below)
    return np.maximum(0.0, np.diff(cum))


def feh(total, duration, step, season):
    _, a, b = PROFILES[season]
    u = np.arange(0, duration + step / 2, step, dtype=float) * 2 / duration - 1
    y = (1 - a ** (np.abs(u) ** b)) / (1 - a)
    blocks = np.maximum(0.0, total * np.diff((1 + np.sign(u) * y) / 2))
    return rise_to_peak(blocks, (len(blocks) + 1) // 2)


def fit_sherman(durations, rates, max_duration=SHERMAN_FIT_MAX, b=SHERMAN_B):
    d = np.asarray(durations, float)
    r = np.asarray(rates, float)
    if np.any(~np.isfinite(r)) or np.any(r < 0):
        raise ValueError("Intensities must be finite and non-negative")
    mask = (d <= max_duration + 1e-9) & (r > 0)
    if np.count_nonzero(mask) < 2:
        return 0.0, 0.0
    slope, intercept = np.polyfit(np.log(d[mask] + b), np.log(r[mask]), 1)
    return float(np.exp(intercept)), float(-slope)


def sherman_chicago(a, c, duration, step, r=0.5, b=SHERMAN_B):
    n = round(duration / step)
    if a <= 0 or n <= 0:
        return np.zeros(max(n, 0), dtype=float)
    if n == 1:
        return np.array([duration * a / (duration + b) ** c], dtype=float)
    peak_idx = min(n - 1, max(0, int(round(r * n)) if abs(r - 0.5) < 1e-9 else int(r * n)))
    tp = (peak_idx + 0.5) * step
    t = np.arange(n + 1, dtype=float) * step
    before = t <= tp
    cum = np.empty_like(t)
    w_before = (tp - t[before]) / r
    w_after = (t[~before] - tp) / (1 - r)
    cum[before] = -r * np.where(w_before > 0, w_before * a / (w_before + b) ** c, 0.0)
    cum[~before] = (1 - r) * np.where(w_after > 0, w_after * a / (w_after + b) ** c, 0.0)
    blocks = np.maximum(0.0, np.diff(cum))
    # Preserve the exact Sherman storm depth across all time steps and peak positions.
    target = duration * a / (duration + b) ** c
    return blocks * (target / blocks.sum()) if blocks.sum() > 0 else blocks


def design_storm(durations, mu, sigma, aep, duration, step, r=0.5, multiplier=1.0, profile="chicago"):
    if profile not in PROFILES:
        raise ValueError(f"Unknown profile {profile!r}; expected one of {', '.join(PROFILES)}")
    durations = np.asarray(durations, float)
    rates = intensity(mu, sigma, aep) * multiplier
    depths = rates * durations
    if profile == "chicago":
        total = float(depth_at(duration, durations, depths)[0])
        extrapolated = step < durations[0] - 1e-9
        tp = peak_time(duration, max(step, durations[0]), r, shortest=durations[0])
        raw = chicago(durations, depths, duration, step, tp, extend_below=extrapolated)
        blocks = rise_to_peak(raw, math.ceil(tp / step - 1e-9))
    elif profile == "sherman":
        a, c = fit_sherman(durations, rates, max_duration=max(SHERMAN_FIT_MAX, duration))
        extrapolated = step < durations[0] - 1e-9
        blocks = sherman_chicago(a, c, duration, step, r)
        total = float(blocks.sum())
    else:
        total = float(depth_at(duration, durations, depths)[0])
        extrapolated = False
        blocks = feh(total, duration, step, profile)
    return Storm(blocks=blocks, total=total, extrapolated=extrapolated)


def profile_tag(profile):
    return {"chicago": "Chicago", "sherman": "Sherman"}.get(profile, f"FEH{profile}")


def valid_steps(durations):
    return [s for s in STEPS if all(abs(d / s - round(d / s)) < 1e-9 for d in durations)]


def step_label(step):
    return f"{round(step * 60)} min" if step < 1 else f"{step:g} h"


def parse_step(text):
    s = str(text).strip().lower()
    if s.endswith("min"):
        value = float(s[:-3]) / 60
    elif s.endswith("m"):
        value = float(s[:-1]) / 60
    elif s.endswith("h"):
        value = float(s[:-1])
    else:
        value = float(s)
    for candidate in STEPS:
        if abs(candidate - value) < 1e-6:
            return candidate
    if value <= 0:
        raise ValueError(f"Time step must be positive, got {text!r}")
    return value


def return_period(aep):
    return round(1 / aep)


def aep_text(aep_entry):
    label, frac = aep_entry
    return f"{label}% ({return_period(frac)}Y)"


def event_name(aep_entry, duration):
    return f"{return_period(aep_entry[1]):04d}R_{int(duration)}h"


def parse_aep(text):
    raw = str(text).strip()
    upper = raw.upper()
    if upper.endswith("Y"):
        rp = float(upper[:-1])
        if rp <= 1:
            raise ValueError(f"Return period must exceed 1 year, got {text!r}")
        frac = 1.0 / rp
        label = f"{frac * 100:g}"
    else:
        pct = float(raw.rstrip("%"))
        if not 0 < pct < 100:
            raise ValueError(f"AEP (%) must be between 0 and 100, got {text!r}")
        frac = pct / 100.0
        label = f"{pct:g}"
    for entry in AEPS:
        if raw.rstrip("%") == entry[0] or abs(frac - entry[1]) < 1e-9:
            return entry
    return label, frac


def _format_num(x, decimals=3):
    if abs(x) < 0.5 * 10 ** -decimals:
        return "0"
    return f"{x:.{decimals}f}".rstrip("0").rstrip(".") or "0"


def csv_rows(events, step):
    """TUFLOW rainfall CSV rows: Time (h), incremental mm per step, leading and trailing zero rows."""
    n = max(len(b) for _, b in events)
    rows = [["Time"] + [name for name, _ in events]]
    # Trailing zero at (n + 1) * step prevents TUFLOW holding the final non-zero block constant.
    for k in range(n + 2):
        row = [_format_num(k * step, 6)]
        for _, blocks in events:
            row.append(_format_num(blocks[k - 1]) if 1 <= k <= len(blocks) else "0")
        rows.append(row)
    return rows


def nearest_cell(lat, lon):
    clat = min(90.0, max(-90.0, round(lat / CELL) * CELL))
    clon = (round(lon / CELL) * CELL + 180) % 360 - 180
    return clat, clon


def cell_index(clat, clon):
    return round((90 - clat) / CELL), round((clon % 360) / CELL) % 1440


def cell_bounds(clat, clon):
    h = CELL / 2
    return clon - h, max(-90.0, clat - h), clon + h, min(90.0, clat + h)


def cells_in_extent(xmin, ymin, xmax, ymax, cap=20000):
    h = CELL / 2
    lat_lo = max(round(-90 / CELL), math.ceil((max(ymin, -90) - h) / CELL))
    lat_hi = min(round(90 / CELL), math.floor((min(ymax, 90) + h) / CELL))
    lon_lo = math.ceil((max(xmin, -180) - h) / CELL)
    lon_hi = math.floor((min(xmax, 180) + h) / CELL)
    if lat_hi < lat_lo or lon_hi < lon_lo:
        return []
    n_lat = lat_hi - lat_lo + 1
    n_lon = lon_hi - lon_lo + 1
    if n_lat * n_lon > cap:
        return None
    lats = np.arange(lat_lo, lat_hi + 1) * CELL
    lons = np.arange(lon_lo, lon_hi + 1) * CELL
    # Avoid duplicating the ±180° column when a view covers the full globe.
    if len(lons) > 1 and lons[0] == -180.0 and lons[-1] == 180.0:
        lons = lons[:-1]
    return [(float(la), float(lo)) for la in lats for lo in lons]


def distance_km(lat1, lon1, lat2, lon2):
    p1, p2 = math.radians(lat1), math.radians(lat2)
    a = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(math.radians(lon2 - lon1) / 2) ** 2
    return 2 * 6371.0 * math.asin(math.sqrt(min(1.0, a)))
