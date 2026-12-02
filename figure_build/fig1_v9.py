#!/usr/bin/env python
"""Fig. 1 v9: one typography for every panel, authored at its final width.

Each panel is drawn at the width it will occupy on the 183 mm plate, with a
single font set (labels 7 pt, ticks 6.2 pt, legend 6 pt, panel titles 6.5 pt).
Because the physical width is fixed here, the composer only pastes and never
rescales, so the type size is identical across panels.

Panel letters are added by the composer, not here.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager as _fm
from matplotlib.patches import Rectangle, FancyBboxPatch

ROOT = os.environ.get("LNCPROT_DIR",
                      os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "figure_build", "work", "panels_v9")
os.makedirs(OUT, exist_ok=True)
MM = 1 / 25.4

for p in ("/usr/share/fonts/liberation-sans/LiberationSans-Regular.ttf",
          "/usr/share/fonts/liberation-sans/LiberationSans-Bold.ttf"):
    _fm.fontManager.addfont(p)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 6.5,
    "xtick.labelsize": 6.2, "ytick.labelsize": 6.2, "legend.fontsize": 6,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "legend.frameon": False,
})
C = {"PCG": "#4A6FA5", "divergent": "#E69F00", "antisense": "#009E73",
     "intronic": "#5D3A9B", "sense_overlapping": "#CC79A7",
     "intergenic": "#56B4E9"}
LBL = {"PCG": "PCG", "divergent": "Divergent", "antisense": "Antisense",
       "intronic": "Intronic", "sense_overlapping": "Sense-overlap",
       "intergenic": "Intergenic"}
SHORT = ["PCG", "Div", "Anti", "Intro", "Sense", "Inter"]
LNC = ["divergent", "antisense", "intronic", "sense_overlapping", "intergenic"]
ORDER = ["PCG"] + LNC

# final widths on the 183 mm plate
W = {"A": 70, "B": 55, "C": 58, "D": 183, "E": 61, "F": 61, "G": 61}
H = {"A": 44, "B": 44, "C": 44, "D": 30, "E": 40, "F": 40, "G": 40}


PUB = None


def star(feat, cls):
    global PUB
    if PUB is None:
        PUB = pd.read_csv(os.path.join(ROOT, "results", "pub_stats.tsv"), sep="\t")
    r = PUB[(PUB.feature == feat) & (PUB.cls == cls)]
    if not len(r):
        return ""
    f = float(r.fdr.iloc[0])
    return "***" if f < 1e-3 else ("**" if f < 1e-2 else ("*" if f < 0.05 else "ns"))


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".eps"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=600)
    plt.close(fig)
    print("saved", name, f"{fig.get_size_inches()[0]*25.4:.1f} mm")


def schematic():
    fig, ax = plt.subplots(figsize=(W["A"] * MM, H["A"] * MM))
    ax.set_xlim(-0.9, 7.4); ax.set_ylim(-0.7, 5.6); ax.axis("off")
    ax.set_position([0, 0, 1, 1])
    rows = [("Divergent", "divergent", "div"), ("Antisense", "antisense", "anti"),
            ("Intronic", "intronic", "intro"),
            ("Sense-overlap", "sense_overlapping", "sense"),
            ("Intergenic", "intergenic", "inter")]
    for i, (name, cls, kind) in enumerate(rows):
        y = 4.3 - i * 1.0
        ax.text(0.05, y + 0.24, name, fontsize=5.8, fontweight="bold",
                color=C[cls], va="center")
        lnc_y = y - 0.32
        if kind == "intro":
            # Host coding gene with standard Exon 1 - Intron - Exon 2 structure
            ax.add_patch(Rectangle((2.4, y + 0.02), 0.8, 0.24, facecolor=C["PCG"], edgecolor="none"))
            ax.plot([3.2, 5.0], [y + 0.14, y + 0.14], color=C["PCG"], lw=1.2)
            ax.annotate("", xy=(4.2, y + 0.14), xytext=(4.0, y + 0.14),
                        arrowprops=dict(arrowstyle="->", lw=1.0, color=C["PCG"]))
            ax.add_patch(Rectangle((5.0, y + 0.02), 0.8, 0.24, facecolor=C["PCG"], edgecolor="none"))
            ax.plot([2.4], [y + 0.14], marker="|", color="k", ms=6)
            ax.annotate("", xy=(6.0, y + 0.14), xytext=(5.8, y + 0.14),
                        arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
            # lncRNA nested strictly within the intron
            ax.add_patch(Rectangle((3.5, lnc_y), 1.2, 0.22, facecolor=C[cls], edgecolor="none"))
            ax.plot([3.5], [lnc_y + 0.11], marker="|", color="k", ms=5)
            ax.annotate("", xy=(4.9, lnc_y + 0.11), xytext=(4.7, lnc_y + 0.11),
                        arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
        elif kind == "sense":
            # Host coding gene with Exon 1 - Intron - Exon 2 structure
            ax.add_patch(Rectangle((2.4, y + 0.02), 1.0, 0.24, facecolor=C["PCG"], edgecolor="none"))
            ax.plot([3.4, 4.4], [y + 0.14, y + 0.14], color=C["PCG"], lw=1.2)
            ax.annotate("", xy=(4.0, y + 0.14), xytext=(3.8, y + 0.14),
                        arrowprops=dict(arrowstyle="->", lw=1.0, color=C["PCG"]))
            ax.add_patch(Rectangle((4.4, y + 0.02), 1.4, 0.24, facecolor=C["PCG"], edgecolor="none"))
            ax.plot([2.4], [y + 0.14], marker="|", color="k", ms=6)
            # Sense-overlapping lncRNA overlaps coding exon on same strand
            ax.add_patch(Rectangle((2.8, lnc_y), 2.4, 0.22, facecolor=C[cls], edgecolor="none"))
            ax.plot([2.8], [lnc_y + 0.11], marker="|", color="k", ms=5)
            ax.annotate("", xy=(5.4, lnc_y + 0.11), xytext=(5.1, lnc_y + 0.11),
                        arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
        else:
            ax.plot([2.0, 7.1], [y + 0.14, y + 0.14], color="#cccccc", lw=0.8, zorder=0)
            if kind != "inter":
                ax.add_patch(Rectangle((2.4, y + 0.02), 3.2, 0.24,
                                       facecolor=C["PCG"], edgecolor="none"))
                ax.plot([2.4], [y + 0.14], marker="|", color="k", ms=6)
                ax.annotate("", xy=(5.8, y + 0.14), xytext=(5.5, y + 0.14),
                            arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
            lnc_y = y - 0.32
            if kind == "div":
                # The class includes both head-to-head and tail-to-tail pairs.
                centre = 2.45
                ax.plot([centre], [y + 0.14], marker="|", color="k", ms=6)
                ax.annotate("", xy=(5.8, y + 0.14), xytext=(centre, y + 0.14),
                            arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
                ax.add_patch(Rectangle((centre - 3.0, lnc_y), 2.95, 0.22,
                                       facecolor=C[cls], edgecolor="none"))
                ax.plot([centre], [lnc_y + 0.11], marker="|", color="k", ms=6)
                ax.annotate("", xy=(centre - 3.3, lnc_y + 0.11),
                            xytext=(centre, lnc_y + 0.11),
                            arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
                ax.text(6.75, y + 0.34, "head-to-head example",
                        ha="right", fontsize=5.5, color="#555555")
            elif kind == "anti":
                ax.add_patch(Rectangle((2.9, lnc_y), 2.6, 0.22, facecolor=C[cls],
                                       edgecolor="none"))
                ax.annotate("", xy=(2.55, lnc_y + 0.11), xytext=(2.9, lnc_y + 0.11),
                            arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
                ax.plot([5.5], [lnc_y + 0.11], marker="|", color="k", ms=5)
                ax.annotate("", xy=(5.8, y + 0.14), xytext=(5.5, y + 0.14),
                            arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
            else: # intergenic: separate genes, with a clean gap on both tracks
                ax.add_patch(Rectangle((2.4, y + 0.02), 0.9, 0.24,
                                       facecolor=C["PCG"], edgecolor="none"))
                ax.add_patch(Rectangle((5.6, y + 0.02), 0.9, 0.24,
                                       facecolor=C["PCG"], edgecolor="none"))
                ax.plot([2.4], [y + 0.14], marker="|", color="k", ms=6)
                ax.annotate("", xy=(3.5, y + 0.14), xytext=(3.3, y + 0.14),
                            arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
                ax.plot([5.6], [y + 0.14], marker="|", color="k", ms=6)
                ax.annotate("", xy=(6.7, y + 0.14), xytext=(6.5, y + 0.14),
                            arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
                ax.add_patch(Rectangle((3.55, lnc_y), 1.55, 0.22, facecolor=C[cls],
                                       edgecolor="none"))
                ax.plot([3.55], [lnc_y + 0.11], marker="|", color="k", ms=5)
                ax.annotate("", xy=(4.85, lnc_y + 0.11), xytext=(4.6, lnc_y + 0.11),
                            arrowprops=dict(arrowstyle="->", lw=0.7, color="k"))
    # Compact two-line key stays inside the authored panel boundary.
    ax.plot([2.4], [5.28], marker="s", color=C["PCG"], ms=3)
    ax.text(2.6, 5.28, "coding gene", fontsize=6, va="center")
    ax.plot([4.8], [5.28], marker="s", color=C["divergent"], ms=3)
    ax.text(5.0, 5.28, "lncRNA", fontsize=6, va="center")
    ax.text(2.4, 4.93, "| TSS; arrow = transcription direction",
            fontsize=5.5, va="center", ha="left")
    save(fig, "F1A_schematic")


def counts():
    gm = pd.read_csv(os.path.join(ROOT, "results", "gene_master_table.tsv"),
                     sep="\t", low_memory=False)
    g = gm[gm.group == "lnc"]
    n = g.cls.value_counts().reindex(LNC)
    ref = g[g.cage_refined == 1].cls.value_counts().reindex(LNC).fillna(0)
    fig, ax = plt.subplots(figsize=(W["B"] * MM, H["B"] * MM))
    ax.barh(range(len(LNC)), n.values, color=[C[c] for c in LNC],
            height=0.62, edgecolor="white", linewidth=0.4, alpha=0.30,
            label="All lncRNAs")
    # overlay the CAGE-refined subset in the same colour at full opacity
    ax.barh(range(len(LNC)), ref.values, color=[C[c] for c in LNC],
            height=0.62, edgecolor="white", linewidth=0.4,
            label="CAGE-refined TSS")
    for i, (v, r) in enumerate(zip(n.values, ref.values)):
        ax.text(v + 180, i - 0.24, f"{v:,}", va="center", fontsize=5.6)
        ax.text(v + 180, i + 0.24, f"{r / v:.0%} refined", va="center",
                fontsize=5.5, color="#555555")
    ax.set_yticks(range(len(LNC)))
    ax.set_yticklabels([LBL[c] for c in LNC])
    ax.invert_yaxis()
    ax.set_xlabel("lncRNA genes")
    ax.set_xlim(0, 16500)
    ax.set_xticks([0, 5000, 10000])
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(facecolor="#888888", alpha=0.30,
                              label="all genes"),
                        Patch(facecolor="#888888", label="CAGE-refined")],
               loc="upper center", bbox_to_anchor=(0.57, 0.98), ncol=2,
               frameon=False, fontsize=5.5, handlelength=0.9,
               columnspacing=1.0, handletextpad=0.3)
    fig.subplots_adjust(left=0.34, right=0.98, top=0.78, bottom=0.26)
    save(fig, "F1B_counts")


def species():
    tax = pd.read_csv(os.path.join(ROOT, "results", "cross_species",
                                   "taxonomy_summary.tsv"), sep="\t")
    tax = tax[tax.species != "mouse"]
    # Use the saved CAGE-refined human/mouse taxonomy, not module 59's
    # coordinate-only mouse control. Remaining species use module 59.
    hm = pd.read_csv(os.path.join(ROOT, "results", "mouse_taxonomy",
                                 "cross_species_class_counts_long.tsv"), sep="\t")
    rows = []
    for sp in ("human", "mouse"):
        sub = hm[hm.species == sp].set_index("cls")["n"]
        rows.append((sp.capitalize(), int(sub["TOTAL_LNC"]),
                     {cls: int(sub[cls]) for cls in LNC}))
    for r in tax.itertuples():
        rows.append((r.species.capitalize(), int(r.lnc),
                     {"divergent": int(r.divergent), "antisense": int(r.antisense),
                      "intronic": int(r.intronic),
                      "sense_overlapping": int(r.sense_overlapping),
                      "intergenic": int(r.intergenic)}))
    fig, ax = plt.subplots(figsize=(W["C"] * MM, H["C"] * MM))
    x = np.arange(len(rows)); bottom = np.zeros(len(rows))
    for cls in ["intergenic", "intronic", "sense_overlapping", "antisense",
                "divergent"]:
        vals = np.array([r[2].get(cls, 0) / r[1] * 100 for r in rows])
        ax.bar(x, vals, bottom=bottom, width=0.66, color=C[cls],
               edgecolor="white", linewidth=0.4, label=LBL[cls])
        bottom += vals
    for xi, (_, nn, _) in enumerate(rows):
        ax.text(xi, 102, f"{nn:,}", ha="center", va="bottom", fontsize=5.5)
    ax.set_xticks(x)
    ax.set_xticklabels([r[0] + ("†" if i >= 2 else "")
                        for i, r in enumerate(rows)], rotation=45, ha="right")
    ax.set_ylabel("Class share (%)")
    ax.set_ylim(0, 112)
    ax.set_yticks([0, 50, 100])
    fig.text(0.60, 0.79, "n = lncRNA genes", ha="center", fontsize=5.5)
    fig.text(0.60, 0.025, "† Annotation-limited species", ha="center",
             fontsize=5.5)
    fig.legend(*ax.get_legend_handles_labels(), loc="upper center",
               bbox_to_anchor=(0.58, 1.01), ncol=2, fontsize=5.5,
               handlelength=0.9, columnspacing=0.8, labelspacing=0.2,
               handletextpad=0.35)
    fig.subplots_adjust(left=0.23, right=0.98, top=0.76, bottom=0.34)
    save(fig, "F1C_species")


def gradient():
    seq = pd.read_csv(os.path.join(ROOT, "results", "seq_features_by_class.tsv"),
                      sep="\t", index_col=0)
    ch = pd.read_csv(os.path.join(ROOT, "results", "chromhmm_by_class.tsv"),
                     sep="\t", index_col=0)
    pl = ch[[c for c in ch.columns if c.endswith("_prom_like")]].mean(axis=1)
    te = pd.read_csv(os.path.join(ROOT, "results", "te_promoter_stats.tsv"),
                     sep="\t", index_col=0, low_memory=False)
    cov = te.groupby("cls").te_cov.mean()
    cons = pd.read_csv(os.path.join(ROOT, "results", "conservation.tsv"),
                       sep="\t", low_memory=True).groupby("cls").phast_mean.mean()
    act = pd.read_csv(os.path.join(ROOT, "results", "mouse_taxonomy",
                                   "cross_species_activity_comparison.tsv"),
                      sep="\t")
    act = act[act.species.isin(["human", ""])].set_index("cls").active_frac
    traits = [("High-CpG (%)", [seq.loc[c, "HCP"] * 100 for c in ORDER]),
              ("Promoter chromatin (%)", [pl[c] * 100 for c in ORDER]),
              ("CAGE-active (%)", [act[c] * 100 for c in ORDER]),
              ("phastCons", [cons[c] for c in ORDER]),
              ("TE coverage (%)", [cov[c] * 100 for c in ORDER])]
    fig, axes = plt.subplots(1, 5, figsize=(W["D"] * MM, H["D"] * MM),
                             gridspec_kw={"wspace": 0.6})
    fig.subplots_adjust(left=0.055, right=0.995, top=0.72, bottom=0.32)
    for ax, (title, vals) in zip(axes, traits):
        v = np.asarray(vals, float)
        # Independent points on each trait's native scale. Nominal categories
        # are deliberately unconnected and do not imply an evolutionary path.
        for i, value in enumerate(v):
            ax.plot([i], [value], "o", ms=3.2, color=C[ORDER[i]], zorder=3,
                    mec="white", mew=0.4)
        ax.set_xticks(range(6))
        ax.set_xticklabels(SHORT, rotation=45, ha="right")
        ax.set_title(title, pad=3)
        ax.set_ylim(0, v.max() * 1.12)
        ax.set_yticks([0, v.max() / 2, v.max()])
        ax.set_yticklabels(["0", f"{v.max()/2:.3g}", f"{v.max():.3g}"])
        ax.set_xlim(-0.5, 5.5)
    save(fig, "F1D_gradient")


def violins():
    sf = pd.read_csv(os.path.join(ROOT, "results", "seq_features.tsv"),
                     sep="\t", low_memory=False)
    for col, name, ylab in [("gc", "F1E_gc", "GC content"),
                            ("cpg_oe", "F1F_cpgoe", "CpG observed/expected")]:
        data = [sf.loc[sf.cls == c, col].dropna().values for c in ORDER]
        key = "E" if name.startswith("F1E") else "F"
        fig, ax = plt.subplots(figsize=(W[key] * MM, H[key] * MM))
        parts = ax.violinplot(data, positions=range(len(ORDER)), widths=0.75,
                              showextrema=False, showmedians=False)
        for b, c in zip(parts["bodies"], ORDER):
            b.set_facecolor(C[c]); b.set_alpha(0.55); b.set_edgecolor("none")
        ax.scatter(range(len(ORDER)), [np.median(d) for d in data], s=7,
                   color="white", edgecolor="k", linewidth=0.4, zorder=3)
        ax.set_xticks(range(len(ORDER)))
        ax.set_xticklabels(SHORT, rotation=45, ha="right")
        ax.set_ylabel(ylab)
        ax.set_xlim(-0.6, 5.6)
        feat = "GC content" if name.startswith("F1E") else "CpG obs/exp"
        top = max(np.max(d) for d in data)
        for i, c in enumerate(ORDER):
            s = star(feat, c)
            if s and c != "PCG":
                ax.text(i, top * 1.02, s, ha="center", va="bottom", fontsize=5.5)
        ax.set_ylim(top=ax.get_ylim()[1] * 1.08)
        fig.subplots_adjust(left=0.26, right=0.98, top=0.97, bottom=0.28)
        save(fig, name)


def tata():
    sf = pd.read_csv(os.path.join(ROOT, "results", "seq_features.tsv"),
                     sep="\t", low_memory=False)
    fig, ax = plt.subplots(figsize=(W["G"] * MM, H["G"] * MM))
    fr, lo, hi = [], [], []
    for c in ORDER:
        d = sf.loc[sf.cls == c, "TATA"].dropna()
        p = d.mean(); n = len(d); z = 1.96
        den = 1 + z * z / n
        centre = (p + z * z / (2 * n)) / den
        half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
        fr.append(p * 100); lo.append(max(0, (centre - half) * 100))
        hi.append((centre + half) * 100)
    ax.bar(range(len(ORDER)), fr, color=[C[c] for c in ORDER], width=0.62,
           edgecolor="white", linewidth=0.4)
    ax.errorbar(range(len(ORDER)), fr,
                yerr=[np.array(fr) - np.array(lo), np.array(hi) - np.array(fr)],
                fmt="none", ecolor="#333", lw=0.7, capsize=1.5)
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels(SHORT, rotation=45, ha="right")
    ax.set_ylabel("TATA-box promoters (%)")
    ax.set_xlim(-0.6, 5.6)
    top = max(hi)
    for i, c in enumerate(ORDER):
        s = star("TATA box", c)
        if s and c != "PCG":
            ax.text(i, hi[i] + 0.15, s, ha="center", va="bottom", fontsize=5.5)
    ax.set_ylim(0, top * 1.25)
    fig.subplots_adjust(left=0.24, right=0.98, top=0.97, bottom=0.28)
    save(fig, "F1G_tata")


if __name__ == "__main__":
    schematic(); counts(); species(); gradient(); violins(); tata()
