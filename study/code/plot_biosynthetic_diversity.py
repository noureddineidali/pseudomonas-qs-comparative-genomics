"""Draw Figure 5 from reviewed region, pathway and five-protein block tables."""
import argparse
import csv
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch

STUDY = Path(__file__).resolve().parents[1]
TEAL, GOLD, PURPLE, GREY = "#216966", "#b17c35", "#817095", "#b8c5c8"
INK = "#1e3946"
PATHWAYS = {
    "pyoverdine": "Pyoverdine", "HCN": "Hydrogen cyanide", "phenazines": "Phenazines",
    "pyrrolnitrin": "Pyrrolnitrin", "HPR_resorcinols": "Dialkylresorcinols",
    "cyclic_lipopeptide_candidates": "Cyclic lipopeptides", "pyochelin": "Pyochelin",
}


def rows(name):
    with (STUDY / "data" / name).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def detector_counts(regions, column):
    # An interval with several partners still counts once in its own detector.
    present, shared = set(), set()
    for row in regions:
        if row[column] in {"NA", ""}:
            continue
        key = (row["strain"], row["contig"], row[column])
        present.add(key)
        if row["comparison_status"] == "overlap":
            shared.add(key)
    return len(shared), len(present - shared)


def main(output):
    regions = rows("region-overlap.tsv")
    pathways = rows("pathway_by_genome19.tsv")
    n = len({r["strain"] for r in pathways})
    supported = Counter(r["pathway"] for r in pathways if r["status"] == "supported")
    blocks = rows("five-protein-detector-overlaps.tsv")
    carriers = {r["strain"] for r in rows("block_screen19.tsv") if r["consecutive_five"] == "True"}
    if len(blocks) != len(carriers) or {r["strain"] for r in blocks} != carriers:
        raise ValueError("Block intervals must represent each reviewed carrier exactly once")
    calls = Counter((r["antismash_overlap"] != "none", r["gecco_overlap"] != "none") for r in blocks)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                         "svg.fonttype": "none", "pdf.fonttype": 42})
    fig = plt.figure(figsize=(13.2, 7.7))
    a = fig.add_axes([.16, .554, .296, .246])
    b = fig.add_axes([.629, .115, .331, .685])
    c = fig.add_axes([.16, .115, .296, .246])
    for ax, letter, title in [(a, "A", "Prediction overlap"), (b, "B", "Supported pathway families"),
                              (c, "C", "Conserved five-protein neighborhood")]:
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#dce5e6", lw=.65)
        ax.spines[["left", "right", "top"]].set_visible(False)
        ax.spines["bottom"].set_color(GREY)
        ax.tick_params(axis="y", length=0, pad=8)
        ax.annotate(letter, (0, 1), xycoords="axes fraction", xytext=(0, 15),
                    textcoords="offset points", weight="bold", fontsize=17, color=TEAL)
        ax.annotate(title, (0, 1), xycoords="axes fraction", xytext=(23, 15),
                    textcoords="offset points", weight="bold", fontsize=12)

    labels = []
    for y, (name, column, color) in enumerate([("antiSMASH", "antismash_region", GOLD),
                                              ("GECCO", "gecco_cluster_id", PURPLE)]):
        shared, only = detector_counts(regions, column)
        total = shared + only
        labels.append(f"{name} ({total})")
        left = 0
        for count, fill in [(shared, TEAL), (only, color)]:
            width = 100 * count / total
            a.barh(y, width, left=left, color=fill, height=.5)
            a.text(left + width / 2, y, f"{count}\n({width:.1f}%)", ha="center",
                   va="center", color="white", weight="bold", fontsize=10.5)
            left += width
    a.set(yticks=[0, 1], yticklabels=labels, ylim=(1.55, -.55), xlim=(0, 100))
    a.set_xticks(range(0, 101, 25), [f"{i}%" for i in range(0, 101, 25)])
    a.set_xlabel("Predictions within each tool", fontsize=10)
    a.legend(handles=[Patch(color=k, label=v) for k,v in [(TEAL,"Overlap"),(GOLD,"antiSMASH only"),
             (PURPLE,"GECCO only")]], loc="upper center", bbox_to_anchor=(.5,-.30), ncol=3,
             frameon=False, fontsize=9, handlelength=1, columnspacing=1)

    for y, key in enumerate(PATHWAYS):
        count = supported[key]
        b.barh(y, n, color="#e9eeee", height=.52)
        b.barh(y, count, color=TEAL, height=.52)
        b.text(count+.35, y, f"{count}/{n}", va="center", weight="bold")
    b.set(yticks=range(len(PATHWAYS)), yticklabels=PATHWAYS.values(), ylim=(6.65,-.65),
          xlim=(0,n+2.5), xticks=[0,5,10,15,n])
    b.set_xlabel(f"Genomes with supported assignments (n = {n})", fontsize=10)

    categories = [(False, True), (True, False), (True, True), (False, False)]
    for y, (category, color) in enumerate(zip(categories,[PURPLE,GOLD,TEAL,GREY])):
        count = calls[category]
        c.barh(y, count, color=color, height=.52)
        c.text(count+.14, y, str(count), va="center", weight="bold")
    c.set(yticks=range(4), yticklabels=["GECCO only","antiSMASH only","Both","Neither"],
          ylim=(3.55,-.55), xlim=(0,max(calls.values())+1.2), xticks=range(0,max(calls.values())+1,2))
    c.set_xlabel(f"Genomes carrying the block (n = {len(carriers)})", fontsize=10)
    fig.text(.03,.925,"Comparative biosynthetic repertoire", weight="bold", fontsize=21)
    fig.text(.03,.88,f"{n} genomes  /  genome mining and reference-guided characterization in "
                      r"$\it{Pseudomonas}$", color="#536c77")
    fig.text(.03,.025,"Overlap denotes a genomic coordinate intersection. Pathway assignments indicate "
                      "genomic potential, not measured metabolite production.", fontsize=8.5, color="#536c77")
    output.mkdir(parents=True, exist_ok=True)
    for ext in ["svg","pdf","png"]:
        fig.savefig(output / f"biosynthetic_diversity_refined.{ext}", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path.cwd())
    main(parser.parse_args().outdir)
