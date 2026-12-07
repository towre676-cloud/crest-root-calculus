"""Regenerate the two-panel research figure from exact receipts (Matplotlib)."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
NAVY, TEAL, RUST, GREY = "#182f47", "#067b75", "#bb4529", "#647486"


def read(name):
    return json.loads((HERE/name).read_text())


def main():
    old = read("frozen-validation.json")
    refit = read("panel-search.json")
    bands = [read(name) for name in sorted(p.name for p in HERE.glob("band-*.json"))]
    fig, axes = plt.subplots(1, 2, figsize=(13.3, 5.35), gridspec_kw={"width_ratios": [1, 1.45]})
    fig.patch.set_facecolor("white")
    fig.subplots_adjust(left=.08, right=.98, top=.83, bottom=.23, wspace=.30)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#b5c1c8")
        ax.tick_params(colors=NAVY, labelsize=9)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e1e7eb", linewidth=.65)
    ax = axes[0]
    ax.set_title("How often does the frozen panel separate?", loc="left",
                 weight="bold", color=NAVY, pad=15, fontsize=12)
    tests = refit["out_of_range_scores"]
    nums = [old["training"]["separated"], old["holdout"]["separated"],
            sum(r["separated"]["frozen_six"] for r in tests)]
    denoms = [old["training"]["pairs"], old["holdout"]["pairs"], sum(r["pairs"] for r in tests)]
    fracs = [a/b for a, b in zip(nums, denoms)]
    ax.bar(range(3), fracs, color=[GREY, TEAL, TEAL], width=.61)
    for x, (a, b, f) in enumerate(zip(nums, denoms, fracs)):
        ax.text(x, f + .035, f"{a}/{b}", ha="center", color=NAVY, fontweight="bold")
    ax.set_xticks(range(3), ["Original\nselection", "Held-out\noriginal pairs", "New determinant\nbands"])
    ax.set_ylim(0, 1.15)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0%}"))
    ax.set_ylabel("Pairs separated", color=NAVY)

    ax = axes[1]
    ax.set_title("The first separating norm depends on the pair", loc="left",
                 weight="bold", color=NAVY, pad=15, fontsize=12)
    points = [(r["child_determinant"], r["first_difference"], r["panel_counts"]) for r in old["pairs"]]
    points += [(r["D"], r["first"], r["panel_counts"]) for band in bands for r in band["pairs"]]
    for hit, color, marker in [(True, TEAL, "o"), (False, RUST, "x")]:
        xy = [(d, n) for d, n, probe in points if any(a!=b for a, b in probe)==hit]
        ax.scatter(*zip(*xy), c=color, s=18 if hit else 26, alpha=.68 if hit else .86,
                   marker=marker, linewidths=.8, label="Frozen hit" if hit else "Frozen miss")
    xmax=max(r["upper_inclusive"] for r in tests)
    ax.plot([1440,xmax], [5,xmax/720+3], color=NAVY, linewidth=1.3, linestyle="--")
    ax.plot([16128,xmax], [17,xmax/1152+3], color=RUST, linewidth=1.35, linestyle=":")
    ax.axvline(200000, color=GREY, lw=.85, alpha=.6)
    ax.set_xlim(0, xmax*1.025)
    ax.set_ylim(0, max(max(n for d,n,p in points), xmax/720+3)*1.07)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v/1000:g}k" if v else "0"))
    ax.set_xlabel("Child Gram determinant D", color=NAVY)
    ax.set_ylabel("First differing ordinary norm", color=NAVY)
    artists, labels = ax.get_legend_handles_labels()
    artists += [Line2D([0],[0],color=NAVY,ls="--"), Line2D([0],[0],color=RUST,ls=":")]
    ax.legend(artists, labels+[r"$D/720+3$ family", r"$D/1152+3$ family"], loc="upper left",
              frameon=False, fontsize=8.5, ncol=2)
    fig.text(.08,.055,"Each point compares the ordinary counts of two lattices whose elliptic quotient counts agree in every degree.",
             fontsize=10, color=GREY)
    fig.savefig(HERE/"ordinary-discrimination.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
