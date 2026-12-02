#!/usr/bin/env python
"""Fig. 6 v9: panels authored at their final width, one type scale.

A confusion matrix, B sequence ROC, C stratified/chromosome F1 comparison,
D conditional annotation agreement. The fixed-gene-set expression score is
exported separately for Supplementary Figure 4D.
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

W = {"A": 91, "B": 92, "C": 91, "D": 92}
H = {"A": 52, "B": 52, "C": 52, "D": 52}


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=600)
    plt.close(fig)
    print("saved", name, f"{fig.get_size_inches()[0]*25.4:.1f} mm")


def confusion():
    d = pd.read_csv(os.path.join(RES, "ml", "A_confusion.tsv"), sep="\t",
                    index_col=0)
    m = d.values.astype(float)
    m = m / m.sum(axis=1, keepdims=True)
    fig, ax = plt.subplots(figsize=(W["A"] * MM, H["A"] * MM))
    im = ax.imshow(m, cmap="Blues", vmin=0, vmax=1)
    ax.set_xticks(range(m.shape[1]))
    ax.set_xticklabels(["Div", "Anti", "Intro", "Sense", "Inter"],
                       rotation=45, ha="right")
    ax.set_yticks(range(m.shape[0]))
    supports = d.sum(axis=1).to_numpy(int)
    ax.set_yticklabels([f'{lab} (n={n:,})' for lab, n in zip(
        ["Div", "Anti", "Intro", "Sense", "Inter"], supports)], fontsize=5.8)
    metrics = pd.read_csv(os.path.join(RES, 'ml', 'A_v46_metrics.tsv'), sep='\t').set_index('metric').value
    ax.set_title(f'Accuracy {metrics.top1_accuracy:.1%}; macro-F1 {metrics.macro_f1:.3f}', fontsize=6.5)
    ax.set_xlabel("Predicted class")
    ax.set_ylabel("True class")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            ax.text(j, i, f"{m[i, j]:.2f}", ha="center", va="center",
                    fontsize=5.5, color="white" if m[i, j] > 0.5 else "#333")
    cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.03, fraction=0.06)
    cb.set_label("Row fraction")
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(width=0.4, length=2)
    fig.subplots_adjust(left=0.28, right=0.85, top=0.89, bottom=0.22)
    save(fig, "F6A_confusion")


def ltr_score():
    # v46 scores require a correctly decoded, isolated expression cache.
    expr_root = os.environ.get("LNCPROT_EXPRESSION_RESULTS")
    if not expr_root:
        raise RuntimeError("LNCPROT_EXPRESSION_RESULTS must point to corrected v46 data")
    d = pd.read_csv(os.path.join(expr_root, "ml", "C_ltr_score_samples.tsv"), sep="\t")
    d = d[d.condition.isin(["tumor", "normal"])].copy()
    d["short"] = d.cancer.str.replace("TCGA-", "", regex=False)
    cond = [("tumor", "#D55E00", "tumour"), ("normal", "#56B4E9", "normal")]
    layout = {"LGG": [0.0, 0.62], "GBM": [1.55, 2.17]}
    centres = {"LGG": 0.31, "GBM": 1.86}
    rng = np.random.default_rng(7)
    fig, ax = plt.subplots(figsize=(92 * MM, 48 * MM))
    positions, data, colours = [], [], []
    for cohort in ("LGG", "GBM"):
        for k, (c, col, lab) in enumerate(cond):
            v = d[(d.short == cohort) & (d.condition == c)].score.dropna().values
            if not len(v):
                continue
            positions.append(layout[cohort][k]); data.append(v); colours.append(col)
            if cohort == "LGG" and c == "normal":
                raise AssertionError("No LGG normal group is expected; do not fabricate it")
    # small groups cannot support a box, so draw every sample and mark the
    # median only, which is honest for the five GBM normals
    for p_, v, col in zip(positions, data, colours):
        if len(v) >= 20:
            q1, med, q3 = np.percentile(v, [25, 50, 75])
            ax.bar([p_], [q3 - q1], bottom=q1, width=0.34, color=col,
                   alpha=0.45, edgecolor=col, linewidth=0.5, zorder=2)
            ax.plot([p_ - 0.17, p_ + 0.17], [med, med], color="k", lw=0.9,
                    zorder=4)
            jit = rng.uniform(-0.11, 0.11, len(v))
            ax.scatter(p_ + jit, v, s=1.0, color=col, alpha=0.28,
                       linewidths=0, rasterized=True, zorder=1)
        else:
            # every individual value is visible, offset a little to separate
            jit = rng.uniform(-0.13, 0.13, len(v))
            ax.scatter(p_ + jit, v, s=9, color=col, alpha=0.9, linewidths=0,
                       zorder=3)
            ax.plot([p_ - 0.17, p_ + 0.17], [np.median(v)] * 2, color="k",
                    lw=0.9, zorder=4)
        n_lab = f"n={len(v)}" if len(v) > 4 else f"n={len(v)} (all shown)"
        ax.annotate(n_lab, xy=(p_, 0), xycoords=("data", "axes fraction"),
                    xytext=(0, -13), textcoords="offset points", ha="center",
                    va="top", fontsize=5.0, annotation_clip=False)
    ax.axhline(0, color="#999999", lw=0.6, ls=":")
    ax.set_xticks(list(centres.values()))
    ax.set_xticklabels(list(centres.keys()))
    ax.set_xlim(-0.4, 2.6)
    all_scores = np.concatenate(data)
    span = max(float(np.ptp(all_scores)), 0.01)
    ax.set_ylim(float(all_scores.min()) - 0.08 * span,
                float(all_scores.max()) + 0.08 * span)
    ax.set_ylabel("Fixed-gene-set LTR score")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=c, label=l, alpha=0.55) for _, c, l in cond],
              loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2,
              fontsize=5.6, handlelength=1.0, columnspacing=1.2)
    fig.subplots_adjust(left=0.22, right=0.97, top=0.84, bottom=0.24)
    save(fig, "S3D_ltr_score")


def roc():
    cur = pd.read_csv(os.path.join(RES, "ml", "B_roc_curves.tsv"), sep="\t")
    auc = pd.read_csv(os.path.join(RES, "ml", "B_auc_summary.tsv"), sep="\t")
    rows = auc.set_index("model")
    grid = np.linspace(0, 1, 101)
    fig, ax = plt.subplots(figsize=(W["B"] * MM, H["B"] * MM))
    ax.plot([0, 1], [0, 1], ls="--", color="#BBBBBB", lw=0.7, zorder=1)
    styles = {"6-mer": "#D55E00", "LTR-masked": "#0072B2"}
    for model, col in styles.items():
        d = cur[cur.model == model]
        if d.empty:
            continue
        folds = []
        for _, g in d.groupby("fold"):
            g = g.sort_values("fpr")
            folds.append(np.interp(grid, g.fpr, g.tpr))
        folds = np.vstack(folds)
        ax.fill_between(grid, folds.min(axis=0), folds.max(axis=0),
                        color=col, alpha=0.15, linewidth=0, zorder=2)
        ax.plot(grid, folds.mean(axis=0), color=col, lw=1.1, zorder=3,
                label=(f"{model}, AUROC {rows.loc[model,'auroc']:.2f} "
                       f"(95% CI {rows.loc[model,'lo']:.2f}–{rows.loc[model,'hi']:.2f})"))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel("False positive rate")
    ax.set_ylabel("True positive rate")
    ax.legend(loc="lower right", fontsize=5.6, handlelength=1.4,
              borderaxespad=0.3, labelspacing=0.35)
    fig.subplots_adjust(left=0.16, right=0.97, top=0.96, bottom=0.20)
    save(fig, "F6B_roc")


def validation_comparison():
    # Validated pooled OOF estimates; no model retraining or invented intervals.
    a = pd.read_csv(os.path.join(RES, 'ml', 'A_per_class.tsv'), sep='\t').set_index('class')
    b = pd.read_csv(os.path.join(RES, 'revision_checks', 'E_ml_chrom_per_class.tsv'), sep='\t').set_index('cls')
    order = ['divergent', 'antisense', 'intronic', 'sense_overlapping', 'intergenic']
    fig, ax = plt.subplots(figsize=(91 * MM, 52 * MM))
    y = np.arange(5)[::-1]
    ax.scatter(a.loc[order, 'f1'], y + .10, color='#0072B2', marker='o', s=22, label='Stratified folds')
    ax.scatter(b.loc[order, 'f1'], y - .10, color='#D95F02', marker='s', s=19, label='Chromosome folds')
    ax.set_yticks(y); ax.set_yticklabels(['Div', 'Anti', 'Intro', 'Sense', 'Inter'])
    ax.set_xlim(-0.02, 0.82); ax.set_xlabel('Pooled out-of-fold F1')
    ax.set_ylim(-0.75,4.55)
    ax.legend(loc='lower center', bbox_to_anchor=(.5, 1.01), ncol=2, fontsize=5.8, handlelength=1, columnspacing=.7)
    fig.text(.98,.96,'Accuracy 60.9% / 60.6%; baseline 52.1%', ha='right', va='top', fontsize=5.6)
    fig.subplots_adjust(left=.18, right=.97, top=.82, bottom=.20)
    save(fig, 'F6C_validation')


def liftover():
    # Report whole-input coverage separately from conditional class agreement.
    import json
    st = json.load(open(os.path.join(RES, 'chm13', '_stats.json')))
    d = pd.read_csv(os.path.join(RES, 'chm13', 'chm13_class_concordance.tsv'), sep='\t', index_col=0)
    classes = ['divergent', 'antisense', 'intronic', 'sense_overlapping', 'intergenic']
    d = d.loc[classes, classes]
    k = d.to_numpy().diagonal(); n = d.sum(axis=1).to_numpy()
    overall = k.sum()/n.sum()
    z = 1.96; p = k/n; den = 1+z*z/n
    centre = (p+z*z/(2*n))/den
    half = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    fig, ax = plt.subplots(figsize=(92 * MM, 52 * MM))
    y = np.arange(5)[::-1]
    ax.errorbar(p*100, y, xerr=np.array([p-centre+half, centre+half-p])*100, fmt='o', color='#0072B2', ms=3.5, capsize=1.5, lw=.8)
    ax.set_yticks(y); ax.set_yticklabels([f'{l} (n={int(v):,})' for l,v in zip(['Div','Anti','Intro','Sense','Inter'],n)], fontsize=5.8)
    ax.axvline(overall*100, color='#D95F02', ls='--', lw=.8)
    ax.set_xlim(70, 101); ax.set_xticks([70,80,90,100])
    ax.set_xlabel('Class agreement within annotation matches (%)', fontsize=6)
    fig.text(.28,.97,f'Coordinate lifts {st["lift"]["lnc_lifted"]:,}/19,258\nSame-biotype matches {st["class_n"]:,}/19,258',fontsize=5.8,va='top')
    ax.set_ylim(-.6,4.6)
    ax.text(.02,.02,f'Conditional overall {overall:.1%}', transform=ax.transAxes,fontsize=5.8)
    fig.subplots_adjust(left=.28, right=.97, top=.78, bottom=.22)
    save(fig, 'F6D_liftover')


if __name__ == "__main__":
    confusion(); roc(); validation_comparison(); liftover(); ltr_score()
