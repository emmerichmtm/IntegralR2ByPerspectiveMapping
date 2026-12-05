"""Plot the recorded four-dimensional Lame HV/R2 scaling experiment without rerunning timings."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import numpy as np

from benchmark_lame_3d import FRONTS
from benchmark_lame_4d_scaling import SIZES, validate_run


def plot(directory, output_stem):
    rows, _ = validate_run(directory)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 3.55), sharex=True, sharey=True)
    fig.subplots_adjust(left=.085, right=.985, bottom=.26, top=.80, wspace=.12)
    n = np.asarray(SIZES)
    colors = {"hv": "#D55E00", "r2": "#0072B2"}
    for ax, (gamma, shape) in zip(axes, FRONTS):
        group = sorted((r for r in rows if r["front"] == shape), key=lambda r: int(r["n"]))
        for indicator, label, marker in (("hv", "HV", "o"), ("r2", r"Integral $R_2$", "s")):
            median = np.array([float(r[indicator+"_median_cpu_ms"])/1000 for r in group])
            low = np.array([float(r[indicator+"_q25_cpu_ms"])/1000 for r in group])
            high = np.array([float(r[indicator+"_q75_cpu_ms"])/1000 for r in group])
            ax.errorbar(n, median, yerr=np.vstack([median-low, high-median]), color=colors[indicator],
                        marker=marker, markersize=4.5, linewidth=1.6, capsize=3, label=label, zorder=3)
        hv0 = float(group[0]["hv_median_cpu_ms"])/1000
        ax.plot(n, hv0*(n/n[0])**2, linestyle="--", linewidth=1.1,
                color="#777777", label=r"$n^2$ guide", zorder=1)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log", base=10)
        ax.set_xlim(85, 940)
        ax.xaxis.set_major_locator(FixedLocator(SIZES))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_locator(FixedLocator([.005,.01,.02,.05,.1,.2,.5,1,2,5]))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.3g}"))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.grid(axis="both", which="major", color="#E5E5E5", linewidth=.6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_title(f"{shape.capitalize()} ($\\gamma={gamma:g}$)", fontsize=11, pad=9)
        ax.set_xlabel("Number of points, $n$")
    values = [float(r[k])/1000 for r in rows for k in ("hv_q25_cpu_ms", "r2_q75_cpu_ms")]
    guide_max = max(float(r["hv_median_cpu_ms"])/1000*64 for r in rows if int(r["n"]) == 100)
    axes[0].set_ylim(min(values)*.78, max(max(values), guide_max)*1.12)
    axes[0].set_ylabel("Process CPU time per call (s)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.52, 1.0), ncol=3, frameon=False)
    fig.text(.53, .035, "Points show medians. Error bars show the interquartile range of seven CPU batches.",
             ha="center", fontsize=9)
    output_stem.parent.mkdir(parents=True, exist_ok=True)
    for extension in ("pdf", "png", "svg"):
        metadata = {"Creator": "plot_lame_4d_scaling.py"} if extension == "pdf" else None
        if extension == "pdf":
            metadata.update(CreationDate=None, ModDate=None)
        fig.savefig(output_stem.with_suffix("."+extension), dpi=220, metadata=metadata)
    plt.close(fig)
    print("Saved PDF, PNG, and SVG scaling plots.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("reproducibility/lame-4d-scaling-20261205"))
    parser.add_argument("--output-stem", type=Path, default=Path("reproduced/lame-4d-scaling/lame-4d-hv-r2-scaling"))
    args = parser.parse_args()
    plot(args.data_dir, args.output_stem)
