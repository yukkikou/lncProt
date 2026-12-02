#!/usr/bin/env python
"""Functional-annotation-by-class figure (module 91 companion, v3).

2x2 quantitative layout (183 mm total width, ~100 mm total height):
  Row 1:
    A (91 mm): Fraction of genes with curated records across four independent databases (heatmap).
    B (92 mm): Cancer-associated share among annotated lncRNAs across three databases,
               testing whether functional balance (cancer vs physiology) tracks class.
  Row 2:
    C (105 mm): Jointly matched odds ratios (intronic vs comparators, divergent vs intergenic) (forest plot).
    D (78 mm): Molecular mechanism breakdown across classes (EVLncRNAs 3.0 curated mechanisms).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as _fm
from matplotlib.lines import Line2D

ROOT = os.environ.get("LNCPROT_DIR",
                      os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "results", "func_annot")
OUT = os.path.join(ROOT, "figure_build", "work", "panels_v9")
os.makedirs(OUT, exist_ok=True)
MM = 1 / 25.4

for p in ("/usr/share/fonts/liberation-sans/LiberationSans-Regular.ttf",
          "/usr/share/fonts/liberation-sans/LiberationSans-Bold.ttf"):
    if os.path.exists(p):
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
LNC = ["divergent", "antisense", "intronic", "sense_overlapping", "intergenic"]
SHORT = {"divergent": "Div", "antisense": "Anti", "intronic": "Intro",
         "sense_overlapping": "Sense", "intergenic": "Inter"}

d = pd.read_csv(os.path.join(RES, "lnc_functional_annotation.tsv"), sep="\t")
sens = pd.read_csv(os.path.join(RES, "corrected_SF5C_primary_v46.tsv"), sep="\t")
bal = pd.read_csv(os.path.join(RES, "cancer_balance.tsv"), sep="\t")
mech = pd.read_csv(os.path.join(RES, "mechanism_by_class.tsv"), sep="\t")

def wilson(frac, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    den = 1 + z * z / n
    c = (frac + z * z / (2 * n)) / den
    h = z * np.sqrt(frac * (1 - frac) / n + z * z / (4 * n * n)) / den
    return max(0, c - h), min(1, c + h)

def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=600)
    plt.close(fig)
    print("saved", name)

# ---- Panel A: annotation rate per database (heatmap, 91 mm x 45 mm)
def panel_a():
    dbs = [("evl3_entry", "EVLncRNAs"),
           ("ld3_rows", "LncRNADisease"),
           ("l2c_rows", "lnc2Cancer"),
           ("rd4exp_rows", "RNADisease")]
    M = np.zeros((len(LNC), len(dbs)))
    for i, cls in enumerate(LNC):
        s = d[d.cls == cls]
        for j, (col, _) in enumerate(dbs):
            M[i, j] = (s[col] > 0).mean() * 100

    fig, ax = plt.subplots(figsize=(91 * MM, 45 * MM))
    im = ax.imshow(M, aspect="auto", cmap="PuBu", vmin=0, vmax=M.max() * 1.05)
    ax.set_xticks(range(len(dbs)))
    ax.set_xticklabels([n for _, n in dbs], rotation=30, ha="right")
    ax.set_yticks(range(len(LNC)))
    ax.set_yticklabels([SHORT[c] for c in LNC])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, f"{M[i, j]:.1f}", ha="center", va="center",
                    fontsize=5.6,
                    color="white" if M[i, j] > M.max() * 0.55 else "#333")
    cb = fig.colorbar(im, ax=ax, shrink=0.9, pad=0.02, fraction=0.05)
    cb.set_label("Annotated genes (%)")
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(width=0.4, length=2)
    fig.subplots_adjust(left=0.16, right=0.86, top=0.88, bottom=0.28)
    save(fig, "S5A_func_tiers")

# ---- Panel B: cancer-associated share among annotated lncRNAs (92 mm x 45 mm)
def panel_b():
    srcs = [("EVLncRNAs3", "EVLncRNAs 3.0", "#E69F00"),
            ("LncRNADisease3", "LncRNADisease 3.0", "#009E73"),
            ("RNADisease4", "RNADisease 4.0", "#0072B2")]
    fig, ax = plt.subplots(figsize=(92 * MM, 45 * MM))
    x = np.arange(len(LNC))
    w = 0.26
    for k, (src, label, col) in enumerate(srcs):
        vals, lo, hi = [], [], []
        for cls in LNC:
            r = bal[(bal.source == src) & (bal.cls == cls)].iloc[0]
            vals.append(r.cancer_share * 100)
            a, b = wilson(r.cancer_share, int(r.n_annotated))
            lo.append(vals[-1] - a * 100)
            hi.append(b * 100 - vals[-1])
        ax.bar(x + (k - 1) * w, vals, w, color=col, label=label,
               edgecolor="white", linewidth=0.3)
        ax.errorbar(x + (k - 1) * w, vals, yerr=[lo, hi], fmt="none",
                    ecolor="#333", lw=0.6, capsize=1, capthick=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels([SHORT[c] for c in LNC])
    ax.set_ylabel("Cancer-associated share\n(% of annotated genes)")
    ax.set_ylim(0, 108)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.15), ncol=3,
              handlelength=0.8, columnspacing=0.8, handletextpad=0.3,
              fontsize=5.5)
    fig.subplots_adjust(left=0.22, right=0.98, top=0.84, bottom=0.18)
    save(fig, "S5B_cancer_share")

# ---- Panel C: tau-matched OR forest (compact, 91 mm x 48 mm)
def panel_c():
    tiers = [("evl3_any", "EVLncRNAs 3.0\nCurated function", "#E69F00"),
             ("ld3_cancer", "LncRNADisease 3.0\nCancer association", "#009E73"),
             ("rd4exp_cancer", "RNADisease 4.0\nExperimental cancer assoc.", "#0072B2")]
    rows_lab = [("intronic_vs_divergent", "Intro vs Div"),
                ("intronic_vs_antisense", "Intro vs Anti"),
                ("intronic_vs_intergenic", "Intro vs Inter"),
                ("div_vs_inter", "Div vs Inter")]
    fig, ax = plt.subplots(figsize=(105 * MM, 50 * MM))
    ybase = {r: len(rows_lab) - 1 - i for i, (r, _) in enumerate(rows_lab)}
    offs = {t: (k - 1) * 0.22 for k, (t, _, _) in enumerate(tiers)}
    for r, _ in rows_lab:
        ax.axhline(ybase[r], color="#EEEEEE", lw=0.6, zorder=0)
    for t, lab, col in tiers:
        for r, _ in rows_lab:
            row = sens[(sens.comparison == r) & (sens.covariate == "joint_log_expression_tau_genomic_span")
                       & (sens.tier == t)]
            if row.empty:
                continue
            row = row.iloc[0]
            y = ybase[r] + offs[t]
            ax.plot([row.lo, row.hi], [y, y], color=col, lw=0.9)
            ax.plot([row.OR], [y], "o", color=col, ms=3.0)
    ax.axvline(1, color="#999", ls=":", lw=0.8)
    ax.set_xscale("log")
    ax.set_xticks([0.3, 0.5, 1.0, 1.5])
    ax.set_xticklabels(["0.3", "0.5", "1", "1.5"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    assert sens.lo.min() >= 0.3 and sens.hi.max() <= 1.8
    ax.set_yticks([ybase[r] for r, _ in rows_lab])
    ax.set_yticklabels([lab for _, lab in rows_lab])
    ax.set_ylim(-0.7, len(rows_lab) - 0.3)
    ax.set_xlabel("Odds ratio (jointly matched)")
    ax.set_xlim(0.3, 1.8)
    ax.legend(handles=[Line2D([], [], color=c, marker="o", ms=3.0, lw=0.9,
                              label=l) for _, l, c in tiers],
              loc="upper center", bbox_to_anchor=(0.5, 1.36), ncol=3,
              handlelength=0.9, columnspacing=0.8, handletextpad=0.3,
              fontsize=5.5)
    fig.subplots_adjust(left=0.24, right=0.98, top=0.74, bottom=0.22)
    save(fig, "S5C_matched_OR")

# EVLncRNAs gene-level marginal mechanism rates are non-exclusive.
# Counts and Wilson intervals describe curation records, not functional prevalence.
def panel_d():
    fig, ax = plt.subplots(figsize=(78 * MM, 50 * MM))
    x = np.arange(len(LNC))
    w = 0.36
    ns = mech.groupby('cls')['n'].first().reindex(LNC).astype(int)
    piv = mech.pivot(index='cls', columns='mechanism', values='frac').reindex(LNC)
    for offset, key, colour, label, hatch in [
            (-w / 2, 'interaction', '#0072B2', 'Intermolecular interaction', ''),
            (w / 2, 'expression', '#D95F02', 'Expression regulation', '//')]:
        vals = piv[key].to_numpy() * 100
        bounds = np.array([wilson(f, int(n)) for f, n in zip(piv[key], ns)]) * 100
        ax.bar(x + offset, vals, w, color=colour, label=label,
               edgecolor='white', linewidth=0.4, hatch=hatch)
        ax.errorbar(x + offset, vals,
                    yerr=[vals - bounds[:, 0], bounds[:, 1] - vals],
                    fmt='none', ecolor='#333333', lw=0.6, capsize=1)
    ax.set_xticks(x)
    ax.set_xticklabels([f'{SHORT[c]}\n(n = {ns[c]})' for c in LNC], fontsize=5.5)
    ax.set_ylabel('Curated lncRNAs (%)')
    ax.set_ylim(0, 103)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, 1.53), ncol=1,
              handlelength=0.8, columnspacing=0.8, handletextpad=0.3,
              fontsize=5.5)
    fig.subplots_adjust(left=0.19, right=0.98, top=0.70, bottom=0.25)
    save(fig, 'S5D_mechanism')

if __name__ == "__main__":
    panel_a()
    panel_b()
    panel_c()
    panel_d()
