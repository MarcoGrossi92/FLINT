#!/usr/bin/env python3
"""Chart of the batch reactor times written by test-batchCXX and test-batchF in performance mode.

  batch-performance.py [LABEL=DIR ...] [--row TITLE=SUBDIR ...] [-o FIGURE] [--csv FILE] [--skip PREFIX]

Every DIR is one machine (default: this folder). The files comp-batch-<series>.dat are searched in DIR and
below it, so that several rounds can be kept in subfolders. The chart shows the median over the rounds of the
time over the time of Cantera in the same round: on a shared machine the speed changes from one round to the
next, and less within a round. The csv has the least time of Cantera and these medians.
A line of a file is: case, least time [s], median time [s], final temperature [K], mean final temperature of the
timed runs [K].
With --row every row of panels takes the files of the folder SUBDIR of the machines (for example a tolerance).
The mechanisms are in order of number of species.
A run that does not end at the temperature of reference/<case>.dat is left out, and reported: its time is not
the time of the solution. So is a time whose runs do not end, as a mean, at the temperature of Cantera's.
"""
import argparse
from pathlib import Path
from statistics import median

import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
TOL = 5e-4                       # relative, on the final temperature (as in test-batchF check)
BASE = "cantera"
SERIES = {                       # file name part: label, colour, marker
    "canteraFor": ("FLINT-Cantera", "#777777", "D"),
    "general": ("FLINT-general", "#257de0", "s"),
    "explicit": ("FLINT-explicit", "#f47230", "o"),
    "jacobian": ("FLINT-explicit + Jacobian", "#00b894", "^"),
    "jacobianSmooth": ("FLINT-explicit + Jacobian, smooth tables", "#b0217a", "v"),
}
EXTRA = ("generalSmooth", "explicitSmooth")      # in the csv only


def cases():
    lines = (HERE / "cases.txt").read_text().splitlines()
    return [l.split()[0] for l in lines if l.strip() and not l.startswith("#")]


def species(case):
    """Number of species: the lines of phase.txt after the title"""
    for path in [HERE / "../../database" / case, *(HERE / "../../database/external").glob(f"*/{case}")]:
        if (path / "phase.txt").is_file():
            return sum(1 for l in (path / "phase.txt").read_text().splitlines()[1:] if l.strip())
    return {"GRI-3.0": 53, "TSR-CDF-13": 13, "TSR-GP-24": 24, "TSR-Rich-31": 31}.get(case, 999)


def final_temperature(case):
    rows = [l.split() for l in (HERE / "reference" / f"{case}.dat").read_text().splitlines()]
    return float([r for r in rows if len(r) == 2 and not r[0].startswith("#")][-1][1])


def read(folder, reference):
    """{series: {case: median of time / time of Cantera in a round}} of a machine, and the least time of Cantera"""
    rounds, means = {}, {}
    for path in sorted(Path(folder).rglob("comp-batch-*.dat")):
        series = path.stem[len("comp-batch-"):]
        if series not in (BASE, *SERIES, *EXTRA):
            continue
        for line in path.read_text().splitlines():
            case, least, _, temperature, mean = line.split()
            if case not in reference:
                continue
            if abs(float(temperature) / reference[case] - 1) > TOL:
                print(f"left out: {path}: {case} ends at {temperature} K, reference {reference[case]:.2f} K")
                continue
            rounds.setdefault(path.parent, {}).setdefault(series, {})[case] = float(least)
            means.setdefault(path.parent, {}).setdefault(series, {})[case] = float(mean)
    for folder, m in means.items():
        for series in m:
            for case, mean in m[series].items():
                if case in m.get(BASE, {}) and abs(mean / m[BASE][case] - 1) > TOL:
                    print(f"left out: {folder}: {case} {series} ends at a mean of {mean} K, Cantera {m[BASE][case]} K")
                    del rounds[folder][series][case]
    ratios = {}
    for series in (*SERIES, *EXTRA):
        ratios[series] = {}
        for case in reference:
            values = [t[series][case] / t[BASE][case] for t in rounds.values()
                      if case in t.get(series, {}) and case in t.get(BASE, {})]
            if values:
                ratios[series][case] = median(values)
    base = {c: min(t[BASE][c] for t in rounds.values() if c in t.get(BASE, {})) for c in reference
            if any(c in t.get(BASE, {}) for t in rounds.values())}
    return ratios, base


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("machines", nargs="*", metavar="LABEL=DIR")
    parser.add_argument("--row", action="append", metavar="TITLE=SUBDIR")
    parser.add_argument("-o", "--output", default=HERE / "../../docs/verification/images/barplot.svg")
    parser.add_argument("--csv", help="write the times to this file")
    parser.add_argument("--skip", help="leave out the cases whose name starts with this")
    args = parser.parse_args()
    machines = [m.split("=", 1) for m in args.machines] or [["", HERE]]

    names = sorted((c for c in cases() if not (args.skip and c.startswith(args.skip))), key=species)
    reference = {c: final_temperature(c) for c in names if (HERE / "reference" / f"{c}.dat").is_file()}
    rows = [r.split("=", 1) for r in args.row or ["=."]]
    data = [(title, label, *read(Path(folder) / subdir, reference)) for title, subdir in rows for label, folder in machines]
    names = [c for c in names if any(c in base for *_, base in data)]

    if args.csv:
        with open(args.csv, "w") as f:
            f.write("run,machine,case,species," + "cantera_ms," + ",".join((*SERIES, *EXTRA)) + "\n")
            for title, label, ratios, base in data:
                for c in names:
                    if c in base:
                        f.write(",".join([f'"{title}"', label, c, str(species(c)), f"{1e3 * base[c]:.4f}"] +
                                         [f"{ratios[s][c]:.3f}" if c in ratios[s] else "" for s in (*SERIES, *EXTRA)]) + "\n")

    mpl.rcParams.update({"font.size": 9, "svg.fonttype": "none", "pdf.fonttype": 42,
                         "figure.facecolor": "none", "axes.facecolor": "none", "savefig.facecolor": "none"})
    ncol = len(machines)
    height = len(rows) * (0.23 * len(names) + 0.4) + 0.8
    fig, axes = plt.subplots(len(rows), ncol, sharey=True, sharex=True, squeeze=False,
                             figsize=(2.2 + 2.0 * ncol if ncol > 1 else 6.0, height))
    for ax, (title, label, ratios, _) in zip(axes.flat, data):
        for y, c in enumerate(names):
            ax.axhline(y, color="#dddddd", lw=0.6, zorder=0)
        ax.axvline(1.0, color="#555555", lw=1.0, zorder=1)
        for series, (name, colour, marker) in SERIES.items():
            points = [(ratios[series][c], y) for y, c in enumerate(names) if c in ratios[series]]
            if not points:
                continue
            style = {"mfc": "none", "mec": colour, "ms": 4.5} if series == "canteraFor" else {"mec": "white", "mew": 0.6}
            ax.plot(*zip(*points), marker, **{"color": colour, "ms": 6, "label": name, "clip_on": False, **style})
        ax.set_xscale("log")
        ax.set_xticks([0.2, 0.5, 1, 2], ["0.2", "0.5", "1", "2"])
        ax.minorticks_off()
        ax.set_title(f"{label}\n{title}" if title else label, fontsize=9)
        ax.tick_params(length=0)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
    for row in axes:
        row[0].set_yticks(range(len(names)), [f"{c} ({species(c)})" for c in names])
    axes[0][0].invert_yaxis()
    fig.supxlabel("Time / time of Cantera's reactor (log scale)", fontsize=9)
    handles, labels = max((ax.get_legend_handles_labels() for ax in axes.flat), key=lambda x: len(x[1]))
    fig.legend(handles, labels, loc="upper center", ncol=3 if ncol > 1 else 2, frameon=False,
               fontsize=8, handletextpad=0.1, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.45 / height))
    fig.savefig(args.output, bbox_inches="tight")
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
