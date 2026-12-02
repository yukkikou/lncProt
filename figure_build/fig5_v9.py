#!/usr/bin/env python
"""Fig. 5 v47: five final-size panels plus two supplementary companions.

Conclusion: coordinate classes differ in detection and specificity, while
selected divergent pairs share cell-type programmes relative to three controls.
Quantitative grid, with matched pair programme replication as the main endpoint.
Python only; fixed-size PDF/EPS and 600-dpi PNG working exports, no plate assembly.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager as _fm

ROOT = os.environ.get("LNCPROT_DIR",
                      os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("LNCPROT_EXPRESSION_RESULTS")
if not RES:
    raise RuntimeError("Set LNCPROT_EXPRESSION_RESULTS to the corrected v46 expression results root")
OUT = os.path.join(ROOT, "figure_build", "work", "panels_v9")
os.makedirs(OUT, exist_ok=True)
MM = 1 / 25.4

for p in ("/usr/share/fonts/liberation-sans/LiberationSans-Regular.ttf",
          "/usr/share/fonts/liberation-sans/LiberationSans-Bold.ttf"):
    _fm.fontManager.addfont(p)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 6.5,
    "xtick.labelsize": 6.2, "ytick.labelsize": 6.2, "legend.fontsize": 6,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "legend.frameon": False,
})
C = {"PCG": "#466FA9", "divergent": "#E69F00", "antisense": "#009E73",
     "intronic": "#5D3A9B", "sense_overlapping": "#CC79A7",
     "intergenic": "#56B4E9"}
LBL = {"PCG": "PCG", "divergent": "Divergent", "antisense": "Antisense",
       "intronic": "Intronic", "sense_overlapping": "Sense-overlap",
       "intergenic": "Intergenic"}
LNC = ["divergent", "antisense", "intronic", "sense_overlapping", "intergenic"]
W = {"A": 80, "B": 50, "C": 53, "D": 90, "E": 93}
H = {"A": 62, "B": 62, "C": 62, "D": 50, "E": 50}
PROGRAM_CONTROLS = [
    ("partner vs distance-matched neighbour", "rho_neighbour",
     "Distance-matched\nPCG neighbour"),
    ("partner vs rate-matched PCG", "rho_pcg_control",
     "Detection-matched\nother PCG"),
    ("partner vs rate-matched lncRNA", "rho_lnc_control",
     "Detection-matched\nlncRNA (same PCG)"),
]
PROGRAM_COHORTS = [
    ("Glioma (16 types)", "sc_atlas/pair_celltype_program_tests.tsv",
     "sc_atlas/pair_celltype_program.tsv", "strict", "o", "#466FA9", -0.14),
    ("scBaseCount (42 types)", "scbasecount/pair_program_tests.tsv",
     "scbasecount/pair_program.tsv", "scBaseCount 42", "s", "#D55E00", 0.14),
]


def load(name, **kw):
    if name.startswith("tissue_disease/tables/"):
        path = os.path.join(RES, "tables", name.rsplit("/", 1)[1])
    elif name.startswith("final_gaps/"):
        path = os.path.join(RES, name)
    else:
        path = os.path.join(ROOT, "results", name)
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Required figure input is missing: {path}")
    return pd.read_csv(path, sep="\t", **kw)


def require_classes(actual, expected=LNC):
    missing = set(expected) - set(actual)
    if missing:
        raise ValueError(f"Required figure classes are missing: {sorted(missing)}")


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".eps"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=600)
    plt.close(fig)
    print("saved", name, "x".join(f"{v * 25.4:.1f}" for v in fig.get_size_inches()), "mm")


def gtex_shares():
    # Corrected GTEx counts, selected by detected lncRNA count, never by class share.
    t = load("tissue_disease/tables/gtex_class_by_tissue.tsv")
    t = t.sort_values(["n_lnc_expressed", "tissue"], ascending=[False, True]).head(15)
    shares = t[[f"share_{c}" for c in LNC]].to_numpy()
    if not np.isfinite(shares).all() or not np.allclose(shares.sum(axis=1), 1):
        raise ValueError("GTEx class count shares must be finite and sum to one")
    fig, ax = plt.subplots(figsize=(W["A"] * MM, H["A"] * MM))
    y = np.arange(len(t))[::-1]
    left = np.zeros(len(t))
    for c in LNC:
        ax.barh(y, t[f"share_{c}"], left=left, color=C[c], label=LBL[c],
                height=0.76, edgecolor="white", linewidth=0.2)
        left += t[f"share_{c}"].values
    short = {"Skin - Sun Exposed (Lower leg)": "Skin, sun-exposed",
             "Skin - Not Sun Exposed (Suprapubic)": "Skin, not exposed",
             "Brain - Cerebellum": "Cerebellum",
             "Brain - Cerebellar Hemisphere": "Cerebellar hem.",
             "Brain - Cortex": "Cortex", "Breast - Mammary Tissue": "Breast",
             "Adipose - Subcutaneous": "Adipose, subcut.",
             "Artery - Tibial": "Artery, tibial", "Artery - Aorta": "Aorta",
             "Nerve - Tibial": "Nerve, tibial"}
    ax.set_yticks(y, [short.get(s, s) for s in t.tissue], fontsize=5.8)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Share of detected lncRNA genes", fontsize=6.5)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_ylim(-0.7, len(t) - 0.3)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=C[c], label=LBL[c]) for c in LNC],
               loc="upper center", bbox_to_anchor=(0.55, 1.0), ncol=3,
               fontsize=5.5, handlelength=0.8, columnspacing=0.85,
               handletextpad=0.3, labelspacing=0.3)
    fig.subplots_adjust(left=0.31, right=0.97, top=0.82, bottom=0.17)
    save(fig, "F5A_gtex_share")


def tcga_heat():
    # Corrected per-cancer upregulated / detected gene fractions, all five classes.
    de = load("tissue_disease/tables/tcga_class_de_per_cancer.tsv")
    de = de[(de.n_normal >= 5) & (de.n_tumor >= 20)]
    piv = de.pivot(index="cancer", columns="cls", values="frac_up")
    require_classes(piv.columns)
    piv = piv[LNC]
    if not np.isfinite(piv.to_numpy()).all():
        raise ValueError("TCGA class heatmap contains missing or nonfinite fractions")
    piv = piv.loc[piv.mean(axis=1).sort_values(ascending=False).index]
    if piv.to_numpy().max() > 0.25:
        raise ValueError("TCGA heatmap values exceed the fixed colour scale")
    fig, ax = plt.subplots(figsize=(W["B"] * MM, H["B"] * MM))
    im = ax.imshow(piv.values, aspect="auto", cmap="Blues", vmin=0, vmax=0.25)
    ax.set_xticks(range(len(LNC)), [LBL[c] for c in LNC], rotation=55,
                  ha="right", fontsize=5.6)
    ax.set_yticks(range(len(piv)), [c.replace("TCGA-", "") for c in piv.index],
                  fontsize=5.8)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cb = fig.colorbar(im, ax=ax, shrink=0.9, pad=0.04, fraction=0.08)
    cb.set_label("Fraction upregulated", fontsize=6, labelpad=2)
    cb.set_ticks([0, 0.1, 0.2, 0.25])
    cb.ax.tick_params(labelsize=5.5, width=0.4, length=2)
    cb.outline.set_linewidth(0.4)
    fig.subplots_adjust(left=0.18, right=0.76, top=0.96, bottom=0.27)
    save(fig, "F5B_tcga_up")


def ltr_derep():
    # Descriptive difference of gene-level median tumour-normal changes, unmatched.
    lt = load("tissue_disease/tables/tcga_ltr_derepression.tsv").sort_values("diff")
    fig, ax = plt.subplots(figsize=(W["C"] * MM, H["C"] * MM))
    y = np.arange(len(lt))
    ax.barh(y, lt["diff"], color=C["PCG"], height=0.7)
    ax.axvline(0, color="#555555", lw=0.6)
    ax.set_yticks(y, [c.replace("TCGA-", "") for c in lt.cancer], fontsize=5.8)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Median Δ log$_2$(TPM+1)\nLTR − other lncRNAs (unmatched)", fontsize=6)
    ax.ticklabel_format(axis="x", style="plain", useOffset=False)
    fig.subplots_adjust(left=0.22, right=0.97, top=0.96, bottom=0.24)
    save(fig, "F5C_ltr_derep")


def specificity():
    # Corrected expression-matched gene pairs. This is a paired difference, not a residual.
    tm = load("tissue_disease/tables/tau_matched_pairs.tsv")
    require_classes(tm.cls)
    data = []
    for c in LNC:
        d = tm.loc[tm.cls == c, "tau_lnc"] - tm.loc[tm.cls == c, "tau_pcg"]
        if not len(d) or not np.isfinite(d).all():
            raise ValueError(f"Invalid matched tau differences for {c}")
        data.append(d.to_numpy())
    fig, ax = plt.subplots(figsize=(W["D"] * MM, H["D"] * MM))
    bp = ax.boxplot(data, vert=False, showfliers=False, widths=0.6,
                    patch_artist=True, whis=(5, 95),
                    medianprops=dict(color="black", linewidth=1),
                    whiskerprops=dict(linewidth=0.7), capprops=dict(linewidth=0.7),
                    boxprops=dict(linewidth=0.7))
    for patch, c in zip(bp["boxes"], LNC):
        patch.set_facecolor(C[c])
    ax.axvline(0, color="#999999", linewidth=0.7, zorder=0)
    ax.set_yticks(range(1, len(LNC) + 1), [LBL[c] for c in LNC])
    ax.invert_yaxis()
    ax.set_xlabel("Paired GTEx τ difference\nlncRNA − expression-matched PCG", fontsize=6.5)
    ax.tick_params(axis="y", length=0)
    for i, d in enumerate(data, 1):
        ax.text(1.025, i, f"{len(d):,}", transform=ax.get_yaxis_transform(),
                ha="left", va="center", fontsize=5.8)
    ax.text(1.025, 1.02, "n pairs", transform=ax.transAxes, fontsize=5.5, ha="left")
    fig.subplots_adjust(left=0.255, right=0.85, top=0.90, bottom=0.25)
    save(fig, "F5D_specificity")


def pair_programme():
    # Existing bootstrap summaries, verified using finite matched per-pair deltas.
    fig, ax = plt.subplots(figsize=(W["E"] * MM, H["E"] * MM))
    for label, testfile, pairfile, run, marker, colour, offset in PROGRAM_COHORTS:
        tests = load(testfile)
        records = load(pairfile)
        if run == "strict":
            coverage = sorted(records.cell_types.unique())
            if coverage != [16, 17]:
                raise ValueError(f"Unexpected glioma profile dimensions: {coverage}")
            records = records[records.cell_types == 16].copy()
        else:
            cov = load("scbasecount/pair_program_coverage.tsv")
            if int((cov.n_samples >= 20).sum()) != 42:
                raise ValueError("Expected 42 scBaseCount cell-type programmes")
        if records.pair.duplicated().any():
            raise ValueError(f"Duplicate programme pair records in {run}")
        for i, (comparison, field, _) in enumerate(PROGRAM_CONTROLS):
            found = tests[(tests.run == run) & (tests.comparison == comparison)]
            if len(found) != 1:
                raise ValueError(f"Expected one deposited summary for {run}, {comparison}")
            row = found.iloc[0]
            pairvals = records[["rho_partner", field]].to_numpy(float)
            delta = pairvals[np.isfinite(pairvals).all(axis=1)]
            delta = delta[:, 0] - delta[:, 1]
            if len(delta) != int(row.n) or not np.isclose(np.median(delta), row.median_diff):
                raise ValueError(f"Paired programme summary disagrees with records: {run}, {comparison}")
            if not np.isfinite([row.ci_low, row.median_diff, row.ci_high]).all() or not (
                    row.ci_low <= row.median_diff <= row.ci_high):
                raise ValueError("Invalid deposited programme interval")
            x, y = float(row.median_diff), i + offset
            ax.errorbar(x, y, xerr=[[x - row.ci_low], [row.ci_high - x]],
                        fmt=marker, ms=3.5, color=colour, ecolor=colour,
                        elinewidth=0.9, capsize=2, markeredgecolor="white",
                        markeredgewidth=0.35, label=label if i == 0 else None)
            ax.text(1.025, y, str(int(row.n)), transform=ax.get_yaxis_transform(),
                    fontsize=5.8, va="center")
            print(f"F5E {run}: {comparison}; n={int(row.n)}; median paired delta={x:.9f}; "
                  f"95% CI=[{row.ci_low:.9f}, {row.ci_high:.9f}]")
    ax.axvline(0, color="#999999", lw=0.7, zorder=0)
    ax.set_yticks(range(3), [x[2] for x in PROGRAM_CONTROLS], fontsize=6)
    ax.set_ylim(2.5, -0.55)
    ax.set_xlim(-0.025, 0.45)
    ax.set_xticks([0, 0.2, 0.4])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Median paired Δ Spearman ρ\npartner − control (95% bootstrap CI)", fontsize=6.3)
    ax.text(1.025, 1.02, "n pairs", transform=ax.transAxes, fontsize=5.5, ha="left")
    ax.legend(loc="lower left", bbox_to_anchor=(-0.56, 1.02), fontsize=5.8,
              borderaxespad=0, handlelength=1.5, labelspacing=0.4)
    fig.subplots_adjust(left=0.38, right=0.89, top=0.76, bottom=0.25)
    save(fig, "F5E_pair_programme")


def tau_concordance():
    """Standalone companion for S3C. Does not compose or edit supplements."""
    # Corrected gene-level paired RNA/CAGE tau, complete cases of six shown classes.
    tg = load("final_gaps/fantom_vs_gtex_tau_genes.tsv")
    require_classes(tg.cls, ["PCG"] + LNC)
    tg = tg[tg.cls.isin(["PCG"] + LNC)].copy()
    tg = tg[np.isfinite(tg.tau_rna) & np.isfinite(tg.tau_cage)]
    require_classes(tg.cls, ["PCG"] + LNC)
    from scipy.stats import spearmanr
    rho = float(spearmanr(tg.tau_rna, tg.tau_cage).statistic)
    if not np.isfinite(rho):
        raise ValueError("Corrected tau correlation is undefined")
    fig, ax = plt.subplots(figsize=(91 * MM, 48 * MM))
    for c in ["PCG"] + LNC:
        d = tg[tg.cls == c]
        col = "#999999" if c == "PCG" else C[c]
        ax.scatter(d.tau_rna, d.tau_cage, s=1, alpha=0.35, color=col,
                   linewidths=0, rasterized=True, label=LBL[c])
    ax.plot([0, 1.05], [0, 1.05], color="#777777", lw=0.6, zorder=0)
    ax.set_xlim(0, 1.05)
    ax.set_ylim(0.60, 1.02)
    ax.set_xlabel("RNA-seq τ (GTEx)")
    ax.set_ylabel("CAGE τ (FANTOM5)")
    ax.text(0.03, 0.06, f"Spearman ρ = {rho:.2f}\nn = {len(tg):,}",
            transform=ax.transAxes, fontsize=6, va="bottom")
    leg = fig.legend(*ax.get_legend_handles_labels(), loc="upper center", ncol=3,
                     bbox_to_anchor=(0.55, 1.0), fontsize=5.5,
                     markerscale=3, handlelength=0.7, columnspacing=1.0)
    for handle in leg.legend_handles:
        handle.set_alpha(1)
    fig.subplots_adjust(left=0.17, right=0.97, top=0.78, bottom=0.23)
    print(f"S3C corrected tau: n={len(tg):,}, Spearman rho={rho:.10f}")
    save(fig, "S3C_tau_concordance")


def detection_rank():
    """Optional S3E raw-rank companion. Preserved helper, excluded from default build."""
    d = load("sc_atlas/class_by_celltype.tsv").set_index("cell_type")
    order = ["PCG"] + LNC
    cols = [f"{c}_det" for c in order]
    if not np.isfinite(d[cols].to_numpy()).all():
        raise ValueError("Raw cell-type detection ranks require all six classes")
    ranks = d[cols].rank(axis=1, ascending=False)
    ranks.columns = order
    fig, ax = plt.subplots(figsize=(183 * MM, 38 * MM))
    rng = np.random.default_rng(3)
    for i, c in enumerate(order, 1):
        v = ranks[c].to_numpy()
        jitter = rng.uniform(-0.16, 0.16, len(v))
        ax.scatter(i + jitter, v, s=7, color=C[c], alpha=0.7,
                   edgecolors="white", linewidths=0.2, zorder=2)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([i - 0.23, i + 0.23], [med, med], color="black", lw=1, zorder=4)
        ax.plot([i, i], [q1, q3], color="black", lw=0.7, zorder=4)
    ax.set_xticks(range(1, len(order) + 1), [LBL[c] for c in order],
                  rotation=35, ha="right", fontsize=5.8)
    ax.set_ylabel("Detection rank\nwithin cell type (1 = highest)", fontsize=6.3)
    ax.set_yticks(range(1, 7))
    ax.set_xlim(0.4, len(order) + 0.6)
    ax.set_ylim(6.6, 0.4)
    ax.text(0.98, 0.04, f"n = {len(d)} cell types", transform=ax.transAxes,
            fontsize=6, ha="right", va="bottom")
    fig.subplots_adjust(left=0.20, right=0.98, top=0.96, bottom=0.30)
    save(fig, "S3E_celltype_detection")


if __name__ == "__main__":
    gtex_shares()
    tcga_heat()
    ltr_derep()
    specificity()
    pair_programme()
    tau_concordance()
