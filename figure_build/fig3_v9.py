#!/usr/bin/env python
"""Fig. 3 v9: six panels authored at their final width, one type scale."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager as _fm

ROOT = os.environ.get("LNCPROT_DIR",
                      os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "results")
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
     "intergenic": "#56B4E9", "pseudogene": "#999999"}
LBL = {"PCG": "PCG", "divergent": "Divergent", "antisense": "Antisense",
       "intronic": "Intronic", "sense_overlapping": "Sense-overlap",
       "intergenic": "Intergenic", "pseudogene": "Pseudogene"}
LNC = ["divergent", "antisense", "intronic", "sense_overlapping", "intergenic"]
ORDER = ["PCG"] + LNC
SHORT = ["PCG", "Div", "Anti", "Intro", "Sense", "Inter"]

W = {"A": 60, "B": 60, "C": 63, "D": 60, "E": 60, "F": 63}
H = {"A": 44, "B": 44, "C": 44, "D": 46, "E": 46, "F": 46}


def align_axes(fig, panel):
    # Equal physical left/right margins and row-specific plotting heights.
    fig.subplots_adjust(left=15 / W[panel], right=1 - 1.5 / W[panel],
                        top=0.74, bottom=0.28 if panel in "ABC" else 0.32)


def load(name, **kw):
    return pd.read_csv(os.path.join(RES, name), sep="\t", **kw)


def wilson(frac, n, z=1.96):
    p = np.asarray(frac, float); n = np.asarray(n, float)
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return np.clip(centre - half, 0, 1), np.clip(centre + half, 0, 1)


def stars(p):
    return "***" if p < 1e-3 else ("**" if p < 1e-2 else ("*" if p < 0.05 else "ns"))


PUB = None


def star(feat, cls):
    global PUB
    if PUB is None:
        PUB = pd.read_csv(os.path.join(RES, "pub_stats.tsv"), sep="\t")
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


def te_coverage():
    by = load("te_by_class.tsv").set_index("cls")
    vals = np.array([by.loc[c, "te_cov"] * 100 for c in ORDER], float)
    fig, ax = plt.subplots(figsize=(W["A"] * MM, H["A"] * MM))
    ax.bar(np.arange(len(ORDER)), vals, color=[C[c] for c in ORDER], width=0.68)
    ax.set_xticks(np.arange(len(ORDER)))
    ax.set_xticklabels(SHORT, rotation=45, ha="right")
    ax.set_ylabel("Promoter TE coverage (%)")
    for i, c in enumerate(ORDER):
        s = star("TE coverage", c)
        if s and c != "PCG":
            ax.text(i, vals[i] + 1.2, s, ha="center", va="bottom", fontsize=5.5)
    ax.set_ylim(0, max(vals) * 1.25)
    fig.text(0.61, 0.88, "Promoter window −500/+200 bp", ha="center",
             fontsize=5.7)
    align_axes(fig, "A")
    save(fig, "F3A_te_coverage")


def te_tss():
    by = load("te_by_class.tsv").set_index("cls")
    n = np.array([by.loc[c, "n"] for c in ORDER], float)
    fig, ax = plt.subplots(figsize=(W["B"] * MM, H["B"] * MM))
    x = np.arange(len(ORDER)); w = 0.38
    for off, col, lab, hue in [(-w / 2, "tss_in_ltr", "TSS inside LTR", "#D55E00"),
                               (w / 2, "tss_in_te", "TSS inside any TE", "#56B4E9")]:
        v = np.array([by.loc[c, col] for c in ORDER], float)
        lo, hi = wilson(v, n)
        ax.bar(x + off, v, w, color=hue, label=lab,
               yerr=np.vstack([v - lo, hi - v]), capsize=1.4,
               error_kw=dict(elinewidth=0.6, ecolor="#333333"))
    ax.set_xticks(x)
    ax.set_xticklabels(SHORT, rotation=45, ha="right")
    ax.set_ylabel("Fraction of TSSs")
    vmax = 0
    for off, col, lab, hue in [(-w / 2, "tss_in_ltr", "TSS inside LTR", "#D55E00"),
                               (w / 2, "tss_in_te", "TSS inside any TE", "#56B4E9")]:
        v = np.array([by.loc[c, col] for c in ORDER], float)
        _, hi = wilson(v, n)
        vmax = max(vmax, hi.max())
        feat = "TSS inside LTR/ERV" if col == "tss_in_ltr" else "TSS inside any TE"
        for i, c in enumerate(ORDER):
            s = star(feat, c)
            if s and c != "PCG":
                ax.text(i + off, hi[i] + 0.012, s, ha="center", va="bottom",
                        fontsize=5.5)
    ax.set_ylim(0, vmax * 1.35)
    fig.legend(*ax.get_legend_handles_labels(), loc="upper center",
               bbox_to_anchor=(0.61, 1.0), ncol=1,
               handlelength=0.9, labelspacing=0.2, fontsize=5.6)
    fig.text(0.61, 0.79, "TSS point overlap; LTR is a TE subset", ha="center",
             fontsize=5.5)
    align_axes(fig, "B")
    save(fig, "F3B_te_tss")


def te_age():
    from scipy import stats
    age = load("te_age_by_class.tsv").set_index("cls")
    order = ["PCG"] + LNC + ["pseudogene"]
    n = age.loc[order, "n_TSS_in_TE"].astype(float)
    young = (age.loc[order, "young"] / n).values
    old = (age.loc[order, "old"] / n).values
    anc = (age.loc[order, "ancient"] / n).values
    unc = (age.loc[order, "unclass"] / n).values
    fig, ax = plt.subplots(figsize=(W["C"] * MM, H["C"] * MM))
    x = np.arange(len(order))
    ax.bar(x, young, color="#8C2D04", label="primate-young")
    ax.bar(x, old, bottom=young, color="#E69F00", label="primate-old")
    ax.bar(x, anc, bottom=young + old, color="#999999", label="ancient")
    ax.bar(x, unc, bottom=young + old + anc, color="#E8E8E8",
           edgecolor="#BBBBBB", linewidth=0.3, label="unclassified")
    # Fisher tests compare young versus all other donor-age categories to PCG.
    # This stacked composition has no interval marks.
    pcg_y = int(age.loc["PCG", "young"])
    pcg_n = int(age.loc["PCG", "n_TSS_in_TE"])
    for xi, cls in enumerate(order):
        k = int(age.loc[cls, "young"])
        nn = int(age.loc[cls, "n_TSS_in_TE"])
        if cls == "PCG" or nn < 20:
            continue
        _, p = stats.fisher_exact([[k, nn - k], [pcg_y, pcg_n - pcg_y]])
        star = "***" if p < 1e-3 else ("**" if p < 1e-2 else
                                       ("*" if p < 0.05 else "ns"))
        if star != "ns":
            ax.text(xi, young[xi] + 0.015, star, ha="center", va="bottom",
                    fontsize=5.5)
    # n above each bar
    for xi, cls in enumerate(order):
        ax.text(xi, 1.02, f"{int(age.loc[cls, 'n_TSS_in_TE']):,}",
                ha="center", va="bottom", fontsize=5.5, color="#666666")
    # Keep the null result outside the bars and their donor-count labels.
    fig.text(0.60, 0.79, "Young vs PCG, all ns (Fisher); n = TE donors",
             fontsize=5.5, va="center", ha="center", color="#333333")
    ax.set_xticks(x)
    ax.set_xticklabels(["PCG", "Div", "Anti", "Intro", "Sense", "Inter", "Pseudo"],
                       rotation=45, ha="right")
    ax.set_ylabel("Fraction of TSS-donating TEs")
    ax.set_ylim(0, 1.10)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(facecolor="#8C2D04", label="primate-young"),
                        Patch(facecolor="#E69F00", label="primate-old"),
                        Patch(facecolor="#999999", label="ancient"),
                        Patch(facecolor="#E8E8E8", edgecolor="#BBBBBB",
                              linewidth=0.3, label="unclassified")],
               loc="upper center", bbox_to_anchor=(0.59, 1.0), ncol=2,
               frameon=False, fontsize=5.5, handlelength=0.8,
               columnspacing=0.9, handletextpad=0.3, labelspacing=0.2)
    align_axes(fig, "C")
    save(fig, "F3C_te_age")


def perturb():
    pt = load("perturb/perturb_tests.tsv")
    pt = pt[pt.contrast == "LTR_lnc_vs_other"]
    order = ["GSE85461_iDUX4_fastq", "GSE85461_lentiDUX4_14h",
             "GSE56787_FSHD_vs_ctrl", "GSE337536_decitabine",
             "GSE305426_DNMTi_vs_DMSO"]
    labels = ["iDUX4", "lenti-DUX4", "FSHD", "decitabine", "DAC/AZA"]
    pt = pt.set_index("dataset").reindex(order)
    from scipy.stats import false_discovery_control
    valid = pt.pval.notna()
    pt["p_bh"] = np.nan
    pt.loc[valid, "p_bh"] = false_discovery_control(
        pt.loc[valid, "pval"].to_numpy(), method="bh")
    fig, ax = plt.subplots(figsize=(W["D"] * MM, H["D"] * MM))
    x = np.arange(len(order))
    cols = ["#D55E00", "#E69F00", "#999999", "#0072B2", "#56B4E9"]
    ax.bar(x, pt.cliffs.values, width=0.64, color=cols)
    ax.axhline(0, color="k", lw=0.6)
    # The saved median table records exactly the nonmissing response counts
    # used by the gene-level test. Check sums rather than infer denominators.
    counts = load("perturb/response_medians.tsv")
    counts = counts[counts.group.isin(["LTR_lnc", "lnc_other"])].pivot(
        index="dataset", columns="group", values="n").reindex(order)
    assert np.array_equal(counts.sum(axis=1).to_numpy(), pt.n.to_numpy())
    for xi, (d, pv, nn) in enumerate(zip(pt.cliffs, pt.p_bh, pt.n)):
        s = stars(pv) if np.isfinite(pv) else "not tested"
        ax.text(xi, d + 0.008, f"{int(nn):,}\n{s}", ha="center", va="bottom",
                fontsize=5.5, linespacing=1.05)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=40, ha="right", rotation_mode="anchor")
    ax.set_ylabel("Cliff's δ")
    fig.text(0.60, 0.97,
             "Gene-level MWU; BH across 5 datasets\n"
             "n = tested lncRNA genes, not replicates\n"
             "LTR-TSS vs other lncRNAs",
             ha="center", va="top", fontsize=5.5, linespacing=1.2)
    vals = pt.cliffs.to_numpy()
    lower = np.nanmin(vals)
    ax.set_ylim(lower - 0.03 if lower < 0 else 0, np.nanmax(vals) + 0.09)
    align_axes(fig, "D")
    save(fig, "F3D_perturb")


def chromhmm():
    ch = load("chromhmm_by_class.tsv").set_index("cls")
    order = [c for c in ORDER if c in ch.index]
    pc_like = ch[[c for c in ch.columns if c.endswith("_prom_like")]].mean(axis=1)
    en_like = ch[[c for c in ch.columns if c.endswith("_enh_like")]].mean(axis=1)
    fig, ax = plt.subplots(figsize=(W["E"] * MM, H["E"] * MM))
    x = np.arange(len(order)); w = 0.38
    ax.bar(x - w / 2, [pc_like[c] for c in order], w, color="#0072B2",
           label="promoter-like")
    ax.bar(x + w / 2, [en_like[c] for c in order], w, color="#E69F00",
           label="enhancer-like")
    ax.set_xticks(x)
    ax.set_xticklabels(SHORT[:len(order)], rotation=45, ha="right")
    ax.set_ylabel("Mean fraction of TSSs")
    ax.set_ylim(0, 0.9)
    fig.legend(*ax.get_legend_handles_labels(), loc="upper center",
               bbox_to_anchor=(0.61, 0.99), ncol=1,
               handlelength=0.9, labelspacing=0.2, fontsize=5.7)
    fig.text(0.61, 0.79, "ChromHMM mean across 5 cell types", ha="center",
             fontsize=5.5)
    align_axes(fig, "E")
    save(fig, "F3E_chromhmm")


def tf_ltr():
    d = load("final_gaps/tf_ltr_null_v47.tsv")
    d = d[d.bound_lnc >= 50]
    dux = float(d.loc[d.tf == "DUX4", "OR"].iloc[0])
    rank = int((d.OR > dux).sum()) + 1
    rank_fraction = rank / len(d)
    fig, ax = plt.subplots(figsize=(W["F"] * MM, H["F"] * MM))
    # A symlog axis retains exact zero ORs, which a log axis would hide.
    # The first bin holds zeros and small positive ORs; remaining bins are log-spaced.
    bins = np.concatenate([[0], np.geomspace(0.05, 2.2, 27)])
    ax.hist(d.OR, bins=bins, color="#BBBBBB", edgecolor="white", linewidth=0.4)
    ax.set_xscale("symlog", linthresh=0.05, linscale=0.4)
    ax.axvline(dux, color="#D55E00", lw=1.0, label=f"DUX4, OR {dux:.2f}")
    second = float(d[d.tf != "DUX4"].OR.max())
    ax.axvline(second, color="#0072B2", lw=0.7, ls=":",
               label=f"Next-highest, OR {second:.2f}")
    ax.set_xlabel("LTR preference, odds ratio")
    ax.set_ylabel("Factors")
    ax.set_xlim(0, 2.2)
    ax.set_xticks([0, 0.05, 0.2, 1, 2])
    ax.set_xticklabels(["0", "0.05", "0.2", "1", "2"])
    fig.legend(*ax.get_legend_handles_labels(), loc="upper center",
               bbox_to_anchor=(0.61, 0.99), ncol=1, fontsize=5.6,
               handlelength=1.4, labelspacing=0.15)
    fig.text(0.61, 0.79, f"Rank fraction {rank}/{len(d):,} = {rank_fraction:.2g}",
             ha="center", fontsize=5.5)
    align_axes(fig, "F")
    save(fig, "F3F_tf_ltr")


if __name__ == "__main__":
    te_coverage(); te_tss(); te_age(); perturb(); chromhmm(); tf_ltr()
