"""Compare ForCAD Studio benchmark CSVs with Python and Matplotlib."""

import argparse
import csv
import math
import re
import textwrap
from collections import defaultdict, namedtuple
from pathlib import Path
from statistics import fmean

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

INK, MUTED, GRID = "#102b42", "#405c72", "#dbe5ed"
COLORS = {
    "GNU Fortran": "#2263b6", "Intel ifx": "#008576", "LLVM Flang": "#8053ad",
    "NVIDIA": "#ce5a19", "LFortran": "#b33865",
}
VIEWS = {"fit": "Opening view", "close": "Close-up"}
COUNTS = ("width height visible_curves visible_surfaces visible_volumes mesh_visible "
          "repeats frames_per_action samples_per_pixel").split()
Settings = namedtuple("Settings", ["project", "studio_version", "omp_num_threads", *COUNTS])
Run = namedtuple("Run", "name version flags settings scales peak actions ranges work")


def compiler(description, options):
    version = re.search(r"\d+\.\d+[\w.-]*", description)
    version = version.group() if version else ""
    lower = description.lower()
    if "nvidia" in lower and "flang" in lower:
        sdk = re.search(r"/hpc_sdk/[^/ ]+/(\d+\.\d+[\w.-]*)/compilers/", options)
        return "NVIDIA", sdk.group(1) if sdk else "Flang " + version
    for token, name in [
        ("gcc", "GNU Fortran"), ("gfortran", "GNU Fortran"), ("intel", "Intel ifx"),
        ("flang", "LLVM Flang"), ("lfortran", "LFortran"),
        ("nvfortran", "NVIDIA"), ("nvidia", "NVIDIA"),
    ]:
        if token in lower:
            return name, version
    return description.split()[0], version


def display_flags(options):
    """Show optimization, CPU, floating-point and parallelism switches without build paths."""
    groups = ("-O", "/O", "-g", "-ipo", "-flto", "-march", "-mcpu", "-mtune", "-K", "-fast", "--fast",
              "-fp-", "/fp:", "-ffp-", "-ffast-", "--no-fast-", "-mp", "-fopenmp", "-qopenmp", "/Qopenmp")
    switches = re.findall(r"(?<!\S)(?:-fp-model\s+\w+|[-/][\w.+:=-]+)(?!\S)", options)
    return " ".join(s for s in switches if s.startswith(groups)) or "—"


def read_run(path):
    samples = defaultdict(dict)
    work = defaultdict(lambda: [0, 0])
    scales = {}
    peak = 0
    metadata = None
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        required = ("compiler options view action rep frame elapsed_ms render_ms peak_mib "
                    "start_scale projected_points display_quads").split()
        missing = set(required + list(Settings._fields)).difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}: malformed CSV row {reader.line_num}")
            settings = Settings(row["project"], row["studio_version"], row["omp_num_threads"],
                                *(int(row[k]) for k in COUNTS))
            current = (row["compiler"], row["options"], settings)
            if metadata and current != metadata:
                raise ValueError(f"{path}: inconsistent project, compiler or settings")
            metadata = current
            case = row["view"], row["action"]
            scale = float(row["start_scale"])
            if not math.isfinite(scale) or scale <= 0 or scales.setdefault(row["view"], scale) != scale:
                raise ValueError(f"{path}: inconsistent starting zoom")
            frame = int(row["rep"]), int(row["frame"])
            elapsed, render, rss = (float(row[k]) for k in ("elapsed_ms", "render_ms", "peak_mib"))
            if not all(map(math.isfinite, (elapsed, render, rss))) or elapsed <= 0 or render < 0:
                raise ValueError(f"{path}: invalid timing or memory value")
            if frame in samples[case]:
                raise ValueError(f"{path}: duplicate frame {frame} for {case}")
            points, quads = int(row["projected_points"]), int(row["display_quads"])
            if points < 0 or quads < 0:
                raise ValueError(f"{path}: negative render count on row {reader.line_num}")
            work[row["view"]][0] += points
            work[row["view"]][1] += quads
            samples[case][frame] = elapsed
            peak = max(peak, rss)

    if not metadata or not metadata[0].strip():
        raise ValueError(f"{path}: no benchmark samples")
    if not settings.project or not settings.studio_version or min(settings.width, settings.height, settings.samples_per_pixel) < 1:
        raise ValueError(f"{path}: missing project, version or viewport information")
    name, version = compiler(metadata[0], metadata[1])
    flags = display_flags(metadata[1])
    frames, repeats = settings.frames_per_action, settings.repeats
    if not scales.keys() <= VIEWS.keys() or set(samples) != {(v, a) for v in scales for a in ("orbit", "zoom")}:
        raise ValueError(f"{path}: expected orbit and zoom for each view")
    actions, ranges = {}, {}
    for case, group in samples.items():
        if len(group) != frames * repeats or any(not 1 <= r <= repeats or not 1 <= i <= frames for r, i in group):
            raise ValueError(f"{path}: expected {frames} frames in each of {repeats} passes for {case}")
        actions[case] = 1000 / fmean(group.values())
        fps = [1000 / fmean(group[rep, i] for i in range(1, frames + 1)) for rep in range(1, repeats + 1)]
        ranges[case] = min(fps), max(fps)
    return Run(name, version, flags, settings, scales, peak, actions, ranges, work)


def workload(s):
    ranks = [(s.visible_curves, "curve"), (s.visible_surfaces, "surface"), (s.visible_volumes, "volume")]
    visible = [(n, kind) for n, kind in ranks if n]
    if not visible:
        return "Mesh only" if s.mesh_visible else "Empty viewport"
    if len(visible) == 1:
        n, kind = visible[0]
        label = f"{n:,} visible {kind} patch" + ("es" if n != 1 else "")
    else:
        label = "Visible   " + "  ·  ".join(f"{n:,} {k}" + ("s" if n != 1 else "") for n, k in visible)
    return label + ("  ·  Mesh on" if s.mesh_visible else "")


def charts(speed, memory, runs, colors):
    repeated = runs[0].settings.repeats > 1
    rotation = 90 if len(runs) > 5 else 0
    label_style = dict(size=10, padding=4, rotation=rotation, bbox=dict(facecolor="white", edgecolor="none", pad=.6))
    for ax, title, caption in [
        (speed, "Navigation speed", "Frames per second (FPS)   ·   Higher is better"),
        (memory, "Peak memory", "Resident memory (MiB)   ·   Lower is better"),
    ]:
        ax.set_title(title, loc="left", size=16, weight="bold", pad=32)
        ax.text(0, 1.064, caption, transform=ax.transAxes, size=10.5, color=MUTED)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7, colors=MUTED, labelsize=10)
        ax.set_axisbelow(True)
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.grid(axis="y", color=GRID, linewidth=.8)
        ax.axhline(0, color="#849aab", linewidth=1)
        ax.margins(y=.36 if rotation else .16)

    views = [v for v in VIEWS if v in runs[0].scales]
    cases = [(v, a) for v in views for a in ("orbit", "zoom")]
    speed.set_xticks(range(len(cases)), [a.capitalize() for _, a in cases])
    for i, view in enumerate(views):
        center = 2 * i + .5
        speed.hlines(-.14, center - .92, center + .92, transform=speed.get_xaxis_transform(),
                     color=GRID, clip_on=False)
        speed.text(center, -.23, f"{VIEWS[view]}   ·   {runs[0].scales[view]:.2f}×", weight="bold", size=10.5,
                   transform=speed.get_xaxis_transform(), ha="center")
    speed.set_xlim(-.48, len(cases) - .52)
    width = min(.83 / len(runs), .36)
    for i, run in enumerate(runs):
        x = [j + width * (i - (len(runs) - 1) / 2) for j in range(len(cases))]
        values = [run.actions[c] for c in cases]
        error = None
        if repeated:
            error = [[abs(run.ranges[c][end] - run.actions[c]) for c in cases] for end in (0, 1)]
        bars = speed.bar(x, values, width * .88, color=colors[i], yerr=error,
                         error_kw=dict(ecolor=INK, capsize=3, elinewidth=1.1))
        labels = [f"{v:.1f}" if v >= 1 else f"{v:.2g}" for v in values]
        speed.bar_label(bars, labels=labels, **label_style)

    memory.set_xticks([])
    memory.set_xlim(-.65, len(runs) - .35)
    memory.yaxis.set_major_formatter("{x:,.0f}")
    if not any(r.peak for r in runs):
        memory.set_yticks([])
        memory.set_ylim(0, 1)
    bars = memory.bar(range(len(runs)), [r.peak for r in runs], width=min(.66, .22 * len(runs)), color=colors)
    labels = [f"{r.peak:,.1f}" if r.peak else "N/A" for r in runs]
    memory.bar_label(bars, labels=labels, **label_style)
    memory.text(.5, -.10, "Process peak through the last measured frame", transform=memory.transAxes,
                size=9.5, color=MUTED, ha="center")
    if repeated:
        speed.text(1, 1.064, "Lines show the range across passes", ha="right",
                   transform=speed.transAxes, size=10, color=MUTED)


def compiler_key(ax, runs, flags, colors):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(sum(map(len, flags)) + .5, -.5)
    ax.axhspan(-.5, .5, color="#e9f0f5")
    for x, label in [(.014, "Compiler"), (.21, "Version"), (.375, "Selected Fortran flags")]:
        ax.text(x, 0, label, va="center", weight="bold", size=10.5)
    y = 1
    for i, (run, lines) in enumerate(zip(runs, flags)):
        ax.scatter(.02, y, marker="s", s=82, color=colors[i])
        ax.text(.04, y, run.name, va="center", weight="bold", size=11)
        ax.text(.21, y, run.version, va="center", size=10.5)
        for line in lines:
            ax.text(.375, y, line, va="center", family="monospace", size=9.5)
            y += 1
        ax.axhline(y - .5, color=GRID, linewidth=.8)


def run_details(runs):
    run = runs[0]
    s = run.settings
    frames = len(run.actions) * s.repeats * s.frames_per_action
    project = textwrap.fill(" ".join(s.project.split()), 86, break_on_hyphens=False)
    passes = "1 pass" if s.repeats == 1 else f"{s.repeats} passes"
    geometry = workload(s)
    project = f"{project}   ·   {geometry}" if len(project) + len(geometry) < 100 else f"{project}\n{geometry}"
    frames_per_view = len(runs) * frames // len(run.scales)
    frame_means = []
    for view, label in VIEWS.items():
        if view not in run.scales:
            continue
        points = sum(r.work[view][0] for r in runs) / frames_per_view
        quads = sum(r.work[view][1] for r in runs) / frames_per_view
        frame_means.append(f"{label}   ·   {points:,.0f} projected points   ·   {quads:,.0f} display quads")
    return [
        ("Project", project),
        ("Mean per frame", "\n".join(frame_means)),
        ("Viewport", f"{s.width} × {s.height} px   ·   Presentation   ·   Shaded with edges   ·   "
                     f"{s.samples_per_pixel} samples per pixel   ·   Fast Navigation off"),
        ("Run", f"{frames} frames per build   ·   {passes} per view   ·   OMP_NUM_THREADS={s.omp_num_threads}"),
    ]


def draw(runs, args):
    colors = [COLORS.get(run.name) for run in runs]
    if None in colors:
        palette = [*COLORS.values(), "#537028"]
        if len(runs) > len(palette):
            palette = mpl.colormaps["turbo"].resampled(len(runs))(range(len(runs)))
        colors = palette[:len(runs)]
    details = [(label, value.splitlines()) for label, value in run_details(runs)]
    rows = sum(len(lines) for _, lines in details)
    flags = [textwrap.wrap(r.flags, 87, break_on_hyphens=False) for r in runs]
    heights = [.76, .93, 2.85, .98, .36 * (1 + sum(map(len, flags))), .15, .32 * rows + .24]
    fig = Figure(figsize=(14, sum(heights) + .28), facecolor="white")
    grid = fig.add_gridspec(len(heights), 2, height_ratios=heights, width_ratios=(2.18, 1),
                            left=.055, right=.955, top=1, bottom=.033, wspace=.23, hspace=0)
    header_height = heights[0] / fig.get_figheight()
    head = fig.add_axes([0, 1 - header_height, 1, header_height])
    head.set_axis_off()
    head.set_ylim(0, 1)
    head.axhspan(0, 1, color=INK)
    head.axhspan(0, .04, color="#27c4b8")
    title = "Viewport performance by compiler" if len(runs) > 1 else "Viewport benchmark"
    head.text(.055, .53, title, size=21, weight="bold", color="white", va="center")
    head.text(.955, .53, f"ForCAD Studio v{runs[0].settings.studio_version}", color="#88e3da",
              weight="bold", size=13, ha="right", va="center")
    charts(fig.add_subplot(grid[2, 0]), fig.add_subplot(grid[2, 1]), runs, colors)
    compiler_key(fig.add_subplot(grid[4, :]), runs, flags, colors)

    footer = fig.add_subplot(grid[6, :])
    footer.set_axis_off()
    footer.set_ylim(rows - .15, -.85)
    footer.axhspan(rows - .15, -.85, color="#f3f7fa")
    y = 0
    for label, lines in details:
        footer.text(.014, y, label, weight="bold", size=10.5, va="center")
        for line in lines:
            footer.text(.165, y, line, color=MUTED, size=10.5, va="center")
            y += 1

    for ext in ("png", "svg"):
        path = args.output / f"comparison.{ext}"
        fig.savefig(path, dpi=175)
        print(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="+", type=Path, help="One Studio benchmark CSV per build")
    parser.add_argument("-o", "--output", type=Path, default=Path("build/studio-plots"))
    args = parser.parse_args()
    try:
        runs = [read_run(path) for path in args.csv]
        for path, run in zip(args.csv[1:], runs[1:]):
            if run.settings != runs[0].settings:
                fields = [k for k in Settings._fields if getattr(run.settings, k) != getattr(runs[0].settings, k)]
                parser.error(f"{path} differs from {args.csv[0]} in {', '.join(fields)}")
            if run.scales != runs[0].scales:
                parser.error("Use matching views and starting zoom levels.")
        names = [run.name for run in runs]
        for i, run in enumerate(runs):
            if names.count(run.name) > 1:
                runs[i] = run._replace(name=f"{run.name} · {i + 1}")
        args.output.mkdir(parents=True, exist_ok=True)
        mpl.rcParams.update({"text.color": INK, "text.parse_math": False, "font.size": 11})
        draw(runs, args)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        parser.error(f"Cannot plot Studio benchmark data: {exc}")


if __name__ == "__main__":
    main()
