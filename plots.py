import numpy as np

from .core import SHERMAN_B, depth_at, fit_sherman, intensity

ACCENT = "#1f77b4"
MUTED = "#a6a6a6"
TEXT = "#333333"


def qt_backend():
    for module in ("matplotlib.backends.backend_qtagg", "matplotlib.backends.backend_qt5agg"):
        try:
            backend = __import__(module, fromlist=["FigureCanvasQTAgg", "NavigationToolbar2QT"])
            return backend.FigureCanvasQTAgg, backend.NavigationToolbar2QT
        except ImportError:
            continue
    return None, None


def _clean_axes(ax, grid_axis="both"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(True, axis=grid_axis, alpha=0.25)


def save_png(path, draw):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(6, 4), dpi=150)
    FigureCanvasAgg(figure)
    draw(figure.subplots())
    figure.tight_layout()
    figure.savefig(str(path))


def draw_message(ax, message):
    ax.clear()
    ax.set_axis_off()
    ax.text(0.5, 0.5, message, ha="center", va="center", color=TEXT, transform=ax.transAxes)


def draw_hyetograph(ax, blocks, step, title):
    scale = 60 if step < 1 else 1
    edges = [k * step * scale for k in range(len(blocks) + 1)]
    rates = [float(b) / step for b in blocks]
    step_y = rates + [rates[-1]]

    ax.fill_between(edges, step_y, step="post", color=ACCENT, alpha=0.25, linewidth=0)
    ax.step(edges, step_y, where="post", color=ACCENT, linewidth=1.6)
    ax.vlines([edges[0], edges[-1]], 0, [rates[0], rates[-1]], color=ACCENT, linewidth=1.6)

    peak = max(rates)
    tops = [k for k, rate in enumerate(rates) if rate >= peak - 1e-9]
    centre = (edges[tops[0]] + edges[tops[-1] + 1]) / 2
    ax.annotate(f"{peak:.1f} mm/h", (centre, peak), xytext=(0, 4), textcoords="offset points",
                ha="center", color=TEXT, fontsize=9)

    ax.set_xlim(0, edges[-1])
    ax.set_ylim(0, max(peak * 1.18, 1.0))
    if scale == 60:
        from matplotlib.ticker import MultipleLocator
        every = next((m for m in (15, 30, 60, 120, 240, 480, 960, 1440, 2880) if edges[-1] / m <= 8), 4320)
        ax.xaxis.set_major_locator(MultipleLocator(every))
    ax.set_xlabel("Time (min)" if scale == 60 else "Time (h)")
    ax.set_ylabel("Intensity (mm/h)")
    ax.set_title(title, loc="left")
    _clean_axes(ax, grid_axis="y")


def draw_idf(ax, cell, aeps, preview, multiplier, title, below=None, sherman_max=None):
    from matplotlib.ticker import FuncFormatter, NullFormatter

    d = cell.durations
    preview_aep, preview_d = preview
    series = list(aeps) + ([preview_aep] if preview_aep not in aeps else [])

    for label, frac in series:
        rates = intensity(cell.mu, cell.sigma, frac) * multiplier
        main = (label, frac) == preview_aep
        colour = ACCENT if main else MUTED
        width = 1.8 if main else 1.0
        z = 3 if main else 2
        ax.plot(d, rates, color=colour, linewidth=width, marker="o", markersize=3.5 if main else 2, zorder=z)

        if sherman_max and np.any(rates > 0):
            a, c = fit_sherman(d, rates, max_duration=sherman_max)
            xs = np.geomspace(below or d[0], sherman_max, 40)
            ax.plot(xs, a / (xs + SHERMAN_B) ** c, color=colour, linewidth=width, linestyle="--", zorder=z)
        elif below and np.all(rates > 0):
            short = np.geomspace(below, d[0], 11)
            ax.plot(short, depth_at(short, d, rates * d, extend_below=True) / short,
                    color=colour, linewidth=width, linestyle="--", zorder=z)

        ax.annotate(f"{label}%", (d[-1], rates[-1]), xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=8, color=ACCENT if main else TEXT)
        if main:
            at = list(d).index(preview_d)
            ax.plot([preview_d], [rates[at]], marker="o", markersize=7, color=ACCENT,
                    markeredgecolor="white", markeredgewidth=1.5, zorder=4)
            ax.annotate(f"{rates[at]:.1f} mm/h", (preview_d, rates[at]), xytext=(6, 6),
                        textcoords="offset points", color=TEXT, fontsize=9)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ticks = ([1 / 12, 0.25, 0.5] if below else []) + [1, 2, 4, 6, 12, 24, 48, 96, 192, 360]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{round(t, 3):g}" for t in ticks])
    ax.set_xlim((below or 1) * 0.9, 600)
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Duration (h)")
    ax.set_ylabel("Intensity (mm/h)")
    ax.set_title(title, loc="left")
    _clean_axes(ax, grid_axis="both")
