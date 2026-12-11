#!/usr/bin/env python3
"""Plot FastANI/ANIb heatmaps and method concordance for the 16-genome panel."""
import argparse
import csv
import os
import tempfile
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir())/'project3_matplotlib'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ADDED = ['PCL1601', 'B25', '14D6']
ORDER = ['DSM 50083', '30-84', 'S1Bt23', 'ATCC 15926', 'DSM 6698',
         'DSM 19603', 'StFRB508', 'JD37', 'DSM 21509', 'PCL1391', 'PCL1607',
         'PA23', 'PCL1606', *ADDED]
TYPES = {'chlororaphis': 'DSM 50083', 'phenazini': 'S1Bt23', 'aureofaciens': 'DSM 6698',
         'aurantiaca': 'DSM 19603', 'piscium': 'DSM 21509'}
LINEAGES = ['chlororaphis', 'phenazini', 'aureofaciens', 'aurantiaca', 'piscium', 'unresolved']
COLORS = dict(zip(LINEAGES, ['#3B756A', '#5B79A6', '#CB9A41', '#B66952', '#8672A5', '#9A9DA2']))

def fmt(v, places=5):
    return str(Decimal(str(v)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP))

def save_figure(fig, stem, output_dir):
    for ext in ['pdf', 'svg']:
        fig.savefig(output_dir / (stem + '.' + ext), facecolor='white', metadata={'Title': stem})
    fig.savefig(output_dir / (stem + '.png'), dpi=600, facecolor='white')
    fig.savefig(output_dir / (stem + '_preview.png'), dpi=150, facecolor='white')
    plt.close(fig)

def heatmap(values, metadata, method, limits, output_dir):
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'pdf.fonttype': 42,
                         'svg.fonttype': 'none', 'ps.fonttype': 42})
    size = (10.2, 9.9)
    fig = plt.figure(figsize=size, facecolor='white')
    left, bottom, width = .15, .115, .74
    height = width * size[0] / size[1]
    ax = fig.add_axes([left, bottom, width, height])
    data = np.array([[float(values[a, b]) for b in ORDER] for a in ORDER])
    norm = Normalize(*limits)
    cmap = plt.get_cmap('cividis')
    edges = np.arange(17) - .5
    im = ax.pcolormesh(edges, edges, data, cmap=cmap, norm=norm,
                       shading='flat', rasterized=False, antialiased=False)
    ax.set(xlim=(-.5, 15.5), ylim=(15.5, -.5), aspect='equal')
    labels = [s + ('$^{T}$' if s in TYPES.values() else '') for s in ORDER]
    ax.set_xticks(range(16), labels, rotation=45, ha='right', rotation_mode='anchor', fontsize=8.5)
    ax.set_yticks(range(16), labels, fontsize=8.5)
    ax.tick_params(axis='both', length=0, pad=7)
    ax.tick_params(axis='y', pad=12)
    for text, strain in zip(ax.get_xticklabels(), ORDER):
        if strain in ADDED:
            text.set_fontweight('semibold')
    for text, strain in zip(ax.get_yticklabels(), ORDER):
        if strain in ADDED:
            text.set_fontweight('semibold')
    for spine in ax.spines.values():
        spine.set_visible(False)
    for i, a in enumerate(ORDER):
        for j, b in enumerate(ORDER):
            rgb = np.array(cmap(norm(data[i, j]))[:3])
            linear = np.where(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055) ** 2.4)
            color = 'white' if linear @ np.array([.2126, .7152, .0722]) < .179 else '#161B22'
            ax.text(j, i, fmt(values[a, b], 2), ha='center', va='center', fontsize=7.5, color=color)
    groups = [metadata[s]['working_lineage'] for s in ORDER]
    for i in range(1, 16):
        if groups[i] != groups[i - 1]:
            ax.axhline(i - .5, color='white', lw=1, alpha=.85)
            ax.axvline(i - .5, color='white', lw=1, alpha=.85)
    annotation = np.array([LINEAGES.index(g) for g in groups])
    categorical = ListedColormap([COLORS[g] for g in LINEAGES])
    top = fig.add_axes([left, bottom + height + .009, width, .009])
    side = fig.add_axes([left - .013, bottom, .009, height])
    top.pcolormesh(np.arange(17), [0, 1], annotation[np.newaxis, :], cmap=categorical,
                   vmin=-.5, vmax=5.5, shading='flat', rasterized=False, antialiased=False)
    side.pcolormesh([0, 1], np.arange(17), annotation[:, np.newaxis], cmap=categorical,
                    vmin=-.5, vmax=5.5, shading='flat', rasterized=False, antialiased=False)
    side.set_ylim(16, 0)
    top.set_axis_off()
    side.set_axis_off()
    cax = fig.add_axes([.918, bottom + .15, .014, height - .30])
    cb = fig.colorbar(im, cax=cax, ticks=[84, 88, 92, 96, 100])
    cb.solids.set_rasterized(False)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2, width=.6, labelsize=8, pad=4)
    cb.ax.set_title('ANI (%)', fontsize=8.5, pad=9)
    fig.text(left, .985, 'Whole-genome nucleotide identity', fontsize=12, weight='semibold', va='top', color='#202A33')
    fig.text(left + width, .985, method, fontsize=10, weight='semibold', va='top', ha='right', color='#52616C')
    patches = [Patch(facecolor=COLORS[g], edgecolor='none', label=g if g != 'unresolved' else 'Unresolved') for g in LINEAGES]
    legend = fig.legend(handles=patches, loc='upper center', bbox_to_anchor=(.52, .948), ncol=3,
        frameon=False, handlelength=1.1, handleheight=.85, columnspacing=2.5, labelspacing=.9,
        fontsize=8.5, borderaxespad=0)
    for text, group in zip(legend.get_texts(), LINEAGES):
        if group != 'unresolved':
            text.set_fontstyle('italic')
    fig.text(left + width, .920, 'ᵀ Type strain', ha='right', va='center', fontsize=7.5, color='#5C6570')
    stem = 'figure_01_fastani_heatmap_panel16' if method == 'FastANI' else 'figure_02_anib_heatmap_panel16'
    save_figure(fig, stem, output_dir)

def comparison(pairs, stats, output_dir):
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'pdf.fonttype': 42,
                         'svg.fonttype': 'none', 'ps.fonttype': 42, 'text.color': '#25313B'})
    size = (10.6, 6.6)
    fig = plt.figure(figsize=size, facecolor='white')
    gs = fig.add_gridspec(1, 2, left=.075, right=.98, bottom=.17, top=.80, wspace=.29)
    ax, diff = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    blue, ochre, teal = '#32658C', '#B57627', '#267C78'
    for p in [ax, diff]:
        p.spines[['top', 'right']].set_visible(False)
        p.spines[['bottom', 'left']].set_color('#B9C4CB')
        p.tick_params(length=3, width=.6, color='#A8B5BF', labelsize=8.5)
        p.grid(color='#E7ECEF', lw=.65)
        p.set_axisbelow(True)
    ax.plot([84, 100], [84, 100], ls=(0, (4, 3)), color='#9AA6AE', lw=1, zorder=1)
    diff.axhline(0, ls=(0, (4, 3)), color='#9AA6AE', lw=1, zorder=1)
    diff.axhline(stats['mean_signed_difference_pp'], color='#3B756A', lw=1.2, zorder=1)
    groups = [('original_other', blue, 'o'), ('pcl1606', ochre, 'D'), ('added_other', teal, '^')]
    for group, color, marker in groups:
        subset = [r for r in pairs if r['figure_category'] == group]
        x = np.array([float(r['fastani_mean_percent']) for r in subset])
        y = np.array([float(r['anib_mean_percent']) for r in subset])
        kwargs = dict(marker=marker, s=28 if group != 'original_other' else 23, linewidths=.7,
                      facecolors='white' if group == 'added_other' else color,
                      edgecolors=color if group == 'added_other' else 'white', alpha=.9, zorder=3)
        ax.scatter(x, y, **kwargs)
        diff.scatter((x + y) / 2, y - x, **kwargs)
    ax.set(xlim=(84, 100), ylim=(84, 100), xticks=[84, 88, 92, 96, 100],
           yticks=[84, 88, 92, 96, 100], xlabel='FastANI (%)', ylabel='ANIb (%)')
    ax.set_aspect('equal', adjustable='box')
    diff.set(xlim=(84, 100), ylim=(-1.72, .20), xticks=[84, 88, 92, 96, 100],
             yticks=[-1.5, -1, -.5, 0], xlabel='Mean of the two ANI estimates (%)',
             ylabel='ANIb − FastANI (percentage points)')
    ax.set_title('A   Identity concordance', loc='left', pad=12, fontsize=11, weight='semibold')
    diff.set_title('B   Method differences', loc='left', pad=12, fontsize=11, weight='semibold')
    ax.text(.04, .95, f'Pearson r = {stats["pearson_r"]:.5f}\nSpearman ρ = {stats["spearman_rho"]:.5f}\n'
        f'MAE = {stats["mae_pp"]:.5f} pp\nRMSE = {stats["rmse_pp"]:.5f} pp',
        transform=ax.transAxes, va='top', fontsize=8.4, linespacing=1.5,
        bbox=dict(facecolor='white', edgecolor='none', pad=3))
    diff.text(.975, .055, f'Mean difference = {stats["mean_signed_difference_pp"]:+.5f} pp\n'
        f'Maximum |difference| = {stats["max_absolute_difference_pp"]:.5f} pp',
        transform=diff.transAxes, ha='right', va='bottom', fontsize=8.2, linespacing=1.6,
        bbox=dict(facecolor='white', edgecolor='none', pad=2))
    def annotate(panel, a, b, label, position):
        r = next(r for r in pairs if {r['strain_a'], r['strain_b']} == {a, b})
        x, y = float(r['fastani_mean_percent']), float(r['anib_mean_percent'])
        xy = (x, y) if panel is ax else ((x + y) / 2, y - x)
        panel.annotate(label, xy=xy, xytext=position, fontsize=7.8, color='#52616C',
          ha='left', va='center', arrowprops=dict(arrowstyle='-', color='#8B989F', lw=.7),
          bbox=dict(facecolor='white', edgecolor='none', pad=1.2), zorder=5)
    annotate(ax, 'PA23', 'DSM 6698', 'PA23 / DSM 6698', (94.2, 99.4))
    annotate(ax, 'B25', 'DSM 19603', 'B25 / DSM 19603', (90.0, 97.1))
    annotate(ax, 'PCL1606', 'PCL1601', 'PCL1606 / PCL1601', (85.4, 92.5))
    annotate(diff, 'JD37', '14D6', '14D6 / JD37\nLargest method difference', (88.0, -1.30))
    fig.text(.075, .955, 'FastANI and BLAST-based ANI', fontsize=16, weight='semibold')
    handles = [Line2D([], [], marker='o', ls='', color=blue, markersize=5, label='Original panel pairs (n = 66)'),
        Line2D([], [], marker='D', ls='', color=ochre, markersize=5, label='With PCL1606 (n = 15)'),
        Line2D([], [], marker='^', ls='', color=teal, markerfacecolor='white', markersize=5,
               label='Other added-genome pairs (n = 39)')]
    fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(.067, .905), ncol=3,
               frameon=False, handletextpad=.5, columnspacing=1.3, fontsize=8.6)
    fig.text(.075, .05, '120 unique pairs · Reciprocal means · Descriptive statistics; pairs share genomes',
             fontsize=8.5, color='#61707C')
    save_figure(fig, 'figure_03_fastani_anib_comparison_panel16', output_dir)

def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_plot_inputs():
    pairs = read_tsv(ROOT / "data/pairwise_method_comparison.tsv")
    expected_pairs = {frozenset((a, b)) for a in ORDER for b in ORDER if a != b}
    actual_pairs = [frozenset((row["strain_a"], row["strain_b"])) for row in pairs]
    if len(pairs) != 120 or set(actual_pairs) != expected_pairs:
        raise ValueError("Expected all 120 unique pairs from the 16-genome panel")

    metadata = {row["strain"]: row for row in read_tsv(ROOT.parent / "metadata/figure_annotations.tsv")}
    if not set(ORDER) <= metadata.keys():
        raise ValueError("Missing strain annotations")

    statistics = next(row for row in read_tsv(ROOT / "data/method_statistics.tsv")
                      if row["group"] == "all120")
    text_fields = {"group", "max_difference_strain_a", "max_difference_strain_b"}
    statistics = {key: value if key in text_fields else float(value)
                  for key, value in statistics.items()}

    # Reconstruct the symmetric matrices from the supplied reciprocal means.
    matrices = {method: {(strain, strain): Decimal(100) for strain in ORDER}
                for method in ("FastANI", "ANIb")}
    for row in pairs:
        strain_a, strain_b = row["strain_a"], row["strain_b"]
        for method, prefix in (("FastANI", "fastani"), ("ANIb", "anib")):
            mean = Decimal(row[prefix + "_mean_percent"])
            reciprocal_mean = (Decimal(row[prefix + "_a_to_b"]) +
                               Decimal(row[prefix + "_b_to_a"])) / 2
            if abs(mean - reciprocal_mean) >= Decimal("1e-12"):
                raise ValueError(f"Reciprocal mean mismatch: {method}, {strain_a}, {strain_b}")
            matrices[method][strain_a, strain_b] = mean
            matrices[method][strain_b, strain_a] = mean
    return pairs, metadata, statistics, matrices


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path,
                        default=ROOT / "results/figure_reproduction/ani_panel16")
    args = parser.parse_args()
    if args.outdir.exists():
        raise FileExistsError(f"Use a fresh output directory: {args.outdir}")

    pairs, metadata, statistics, matrices = load_plot_inputs()
    args.outdir.mkdir(parents=True)
    for method in ("FastANI", "ANIb"):
        heatmap(matrices[method], metadata, method, (84, 100), args.outdir)
    comparison(pairs, statistics, args.outdir)
    print(f"Figures written to {args.outdir}")


if __name__ == "__main__":
    main()
