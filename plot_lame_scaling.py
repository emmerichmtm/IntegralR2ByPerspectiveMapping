"""Plot the recorded Lame HV/R2 scaling experiment without rerunning timings."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import numpy as np

from benchmark_lame_3d import FRONTS
from benchmark_lame_scaling import SIZES, validate_run


def plot(directory, output_stem):
    rows, _ = validate_run(directory)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 3.55), sharex=True, sharey=True)
    fig.subplots_adjust(left=.075, right=.985, bottom=.26, top=.80, wspace=.12)
    n = np.asarray(SIZES)
    colors = {"hv": "#D55E00", "r2": "#0072B2"}
    for ax, (gamma, shape) in zip(axes, FRONTS):
        group = sorted((r for r in rows if r["front"] == shape), key=lambda r: int(r["n"]))
        for indicator, label, marker in (("hv", "HV", "o"), ("r2", r"Integral $R_2$", "s")):
            median = np.array([float(r[indicator+"_median_cpu_ms"]) for r in group])
            low = np.array([float(r[indicator+"_q25_cpu_ms"]) for r in group])
            high = np.array([float(r[indicator+"_q75_cpu_ms"]) for r in group])
            ax.errorbar(n, median, yerr=np.vstack([median-low, high-median]), color=colors[indicator],
                        marker=marker, markersize=4.5, linewidth=1.6, capsize=3, label=label, zorder=3)
        hv0 = float(group[0]["hv_median_cpu_ms"])
        ax.plot(n, hv0*n*np.log2(n)/(n[0]*np.log2(n[0])), linestyle="--", linewidth=1.1,
                color="#777777", label=r"$n\log_2 n$ guide", zorder=1)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log", base=2)
        ax.set_xlim(85, 940)
        ax.xaxis.set_major_locator(FixedLocator(SIZES))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_locator(FixedLocator([1, 2, 4, 8, 16, 32, 64]))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
        ax.grid(axis="both", which="major", color="#E5E5E5", linewidth=.6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_title(f"{shape.capitalize()} ($\\gamma={gamma:g}$)", fontsize=11, pad=9)
        ax.set_xlabel("Number of points, $n$")
    values = [float(r[k]) for r in rows for k in ("hv_q25_cpu_ms", "r2_q75_cpu_ms")]
    axes[0].set_ylim(min(values)*.78, max(values)*1.25)
    axes[0].set_ylabel("Process CPU time per call (ms)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.52, 1.0), ncol=3, frameon=False)
    fig.text(.53, .035, "Points show medians. Error bars show the interquartile range of seven CPU batches.",
             ha="center", fontsize=9)
    output_stem.parent.mkdir(parents=True, exist_ok=True)
    for extension in ("pdf", "png", "svg"):
        metadata = {"Creator": "plot_lame_scaling.py"} if extension == "pdf" else None
        if extension == "pdf":
            metadata.update(CreationDate=None, ModDate=None)
        fig.savefig(output_stem.with_suffix("."+extension), dpi=220, metadata=metadata)
    plt.close(fig)
    print("Saved PDF, PNG, and SVG scaling plots.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("reproducibility/lame-scaling-20261205"))
    parser.add_argument("--output-stem", type=Path, default=Path("reproduced/lame-scaling/lame-hv-r2-scaling"))
    args = parser.parse_args()
    plot(args.data_dir, args.output_stem)
