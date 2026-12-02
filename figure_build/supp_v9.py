#!/usr/bin/env python
"""v47 supplementary panels at native final size; plate assembly is separate."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager as _fm
from matplotlib.patches import Patch
from scipy import stats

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
     "intergenic": "#56B4E9", "pseudogene": "#999999",
     "transcribed_pseudogene": "#666666"}


def load(name, **kw):
    if name.startswith('tissue_disease/tables/'):
        # Isolated corrected expression output; never fall back to old caches.
        path = os.path.join(RES, 'expression_v46', 'tables', os.path.basename(name))
    else:
        path = os.path.join(RES, name)
    return pd.read_csv(path, sep="\t", **kw)


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=600)
    plt.close(fig)
    print("saved", name, f"{fig.get_size_inches()[0]*25.4:.1f} mm")


def sf1a():
    """SF3A: origin subtypes stratified by annotation transcription status."""
    d = load("revision_checks/J_pseudogene_subtypes.tsv")
    origins = ["processed", "duplicated", "unitary", "other"]
    fig, ax = plt.subplots(figsize=(91 * MM, 46 * MM))
    for status, marker, colour, offset in [
            ("untranscribed", "o", "#888888", -0.10),
            ("transcribed", "s", "#0072B2", 0.10)]:
        rows = d[d.subset.str.startswith(status + " ")].copy()
        rows["origin"] = rows.subset.str.removeprefix(status + " ")
        y = [origins.index(v) + offset for v in rows.origin]
        ax.scatter(rows.frac_cage_active * 100, y, marker=marker,
                   color=colour, s=18, label=status.capitalize())
    ax.set_yticks(range(4)); ax.set_yticklabels([s.capitalize() for s in origins])
    ax.invert_yaxis()
    ax.set_xlabel("CAGE-active promoters (%)")
    ax.set_xlim(0, 25)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2,
              fontsize=5.5, handlelength=0.8, columnspacing=1.0)
    fig.subplots_adjust(left=0.23, right=0.98, top=0.81, bottom=0.24)
    save(fig, "S1A_decayed")


def sf1b():
    d = load("promoter_ext/E_erna_overlap.tsv").set_index("cls")
    order = ["antisense", "intronic", "intergenic"]
    lab = ["Antisense", "Intronic", "Intergenic"]
    fig, ax = plt.subplots(figsize=(92 * MM, 46 * MM))
    x = np.arange(len(order)); w = 0.36
    ax.bar(x - w / 2, [d.loc[c, "observed_frac"] for c in order], w,
           color="#0072B2", label="observed")
    ax.bar(x + w / 2, [d.loc[c, "local_null_frac"] for c in order], w,
           color="#BBBBBB", label="local null")
    for i, c in enumerate(order):
        ax.text(i, max(d.loc[c, "observed_frac"], d.loc[c, "local_null_frac"]) + 0.02,
                f"FDR {d.loc[c, 'local_fdr']:.0e}".replace("e-15", r"$\times$10$^{-15}$")
                .replace("e-14", r"$\times$10$^{-14}$"),
                ha="center", fontsize=5.5)
    ax.set_xticks(x); ax.set_xticklabels([f"{l}\n(n={int(d.loc[c, 'n']):,})" for c, l in zip(order, lab)])
    ax.set_ylabel("eRNA overlap fraction")
    ax.set_ylim(0, 0.9)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.14), ncol=2,
              handlelength=0.9, columnspacing=1.4)
    fig.subplots_adjust(left=0.13, right=0.98, top=0.81, bottom=0.24)
    save(fig, "S1B_erna")


def sf1c():
    strict = load('chromatin_tumour/meth_pancancer_cohorts.tsv')
    strict = strict[strict.window_set == 'strict'].set_index('cohort')
    rematched = load('review_p1/P1_3_methylation_cpg_matched.tsv').set_index('cohort')
    raw = load('chromatin_tumour/meth_pancancer_per_window.tsv.gz')
    raw = raw[raw.window_set == 'strict']
    ltr = raw[raw.is_ltr == 1].set_index(['cohort', 'pair_id'])
    ctl = raw[raw.is_matched_ctrl == 1].set_index(['cohort', 'pair_id'])
    assert ltr.index.is_unique and ctl.index.is_unique
    paired = ltr.dTumNorm - ctl.dTumNorm
    reconstructed = paired.groupby(level=0).mean().reindex(strict.index)
    assert np.allclose(reconstructed, strict.did_mean, atol=3e-8, rtol=0)
    assert (strict.n_pairs == 86).all() and (strict.n_chromosomes == 19).all()
    assert set(strict.index) == set(rematched.index)
    d = strict.join(rematched[['did_cpg_matched']]).sort_values('did_mean')
    d['ltr_change'] = d.ltr_beta_tum - d.ltr_beta_norm
    d['control_change'] = d.ctrl_beta_tum - d.ctrl_beta_norm
    assert np.allclose(d.ltr_change - d.control_change, d.did_mean, atol=2e-7)
    fig, (left, right) = plt.subplots(1, 2, figsize=(183 * MM, 65 * MM))
    y = np.arange(len(d))[::-1]
    left.axvline(0, color='#999999', lw=0.6)
    for yi, a, b in zip(y, d.ltr_change, d.control_change):
        left.plot([a, b], [yi, yi], color='#BBBBBB', lw=0.9, zorder=1)
    left.scatter(d.ltr_change, y, color='#0072B2', marker='o', s=14,
                 label='LTR promoters', zorder=3)
    left.scatter(d.control_change, y, color='#D95F02', marker='s', s=14,
                 label='Matched controls', zorder=3)
    left.set_yticks(y); left.set_yticklabels(d.index)
    left.set_xlim(-0.165, 0.025)
    left.set_xlabel('Mean tumour − normal methylation β', fontsize=6.5)
    left.set_title('Component changes in strict matched pairs', fontsize=6.5)
    left.legend(loc='lower left', bbox_to_anchor=(0, 1.10), ncol=2,
                fontsize=5.8, handletextpad=0.3, columnspacing=1.0)
    right.axvline(0, color='#999999', lw=0.6)
    right.errorbar(d.did_mean, y, xerr=[d.did_mean-d.did_ci_low,
                   d.did_ci_high-d.did_mean], fmt='o', color='#0072B2',
                   ms=3.1, lw=0.85, capsize=1.7,
                   label='Strict matching, 95% CI', zorder=3)
    right.scatter(d.did_cpg_matched, y + 0.18, facecolors='white',
                  edgecolors='#D95F02', marker='D', s=15, linewidths=0.85,
                  label='Additional CpG matching, point only', zorder=4)
    right.set_xlim(-0.12, 0.04)
    right.set_yticks(y); right.set_yticklabels([]); right.tick_params(axis='y', length=0)
    right.set_xlabel('Difference-in-differences in methylation β', fontsize=6.5)
    right.set_title('LTR change minus control change', fontsize=6.5)
    handles, labels = right.get_legend_handles_labels()
    right.legend([handles[i] for i in [1, 0]], [labels[i] for i in [1, 0]],
                 loc='lower left', bbox_to_anchor=(-0.02, 1.10),
                 fontsize=5.8, handletextpad=0.3, labelspacing=0.35)
    for ax in (left, right):
        ax.set_ylim(-0.65, len(d)-0.35)
        ax.grid(axis='y', color='#EEEEEE', lw=0.4, zorder=0)
    fig.text(0.54, 0.03, '86 promoter pairs per cohort; strict CI from 2,000 chromosome-block resamples',
             ha='center', fontsize=5.8)
    fig.subplots_adjust(left=0.085, right=0.98, top=0.76, bottom=0.18, wspace=0.25)
    audit = os.path.join(ROOT, 'figure_build', 'work', 'revision_v49')
    os.makedirs(audit, exist_ok=True)
    d.to_csv(os.path.join(audit, 'SF3C_methylation_source.tsv'), sep='\t')
    save(fig, 'S1C_methylation')


def sf2a():
    sp = [("Human", os.path.join(RES, "divergent_pairs.tsv")),
          ("Mouse", os.path.join(RES, "mouse_taxonomy", "divergent_pairs.tsv")),
          ("Macaque", os.path.join(RES, "cross_species", "macaque", "divergent_pairs.tsv")),
          ("Rat", os.path.join(RES, "cross_species", "rat", "divergent_pairs.tsv")),
          ("Rabbit", os.path.join(RES, "cross_species", "rabbit", "divergent_pairs.tsv")),
          ("Opossum", os.path.join(RES, "cross_species", "opossum", "divergent_pairs.tsv"))]
    med, lo, hi, ns = [], [], [], []
    for _, f in sp:
        v = pd.read_csv(f, sep="\t")["distance"].dropna().values
        ns.append(len(v))
        med.append(np.median(v)); lo.append(np.percentile(v, 25)); hi.append(np.percentile(v, 75))
    fig, ax = plt.subplots(figsize=(55 * MM, 46 * MM))
    y = np.arange(len(sp))[::-1]
    ax.errorbar(med, y, xerr=[np.array(med) - lo, np.array(hi) - med],
                fmt="o", color="#4A6FA5", ms=3, capsize=1.5, lw=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{name} ({n:,})" for (name, _), n in zip(sp, ns)], fontsize=5.5)
    ax.set_xlabel("TSS spacing (bp)", fontsize=6)
    ax.set_xlim(0, max(hi) * 1.06)
    ax.set_xticks([0, 200, 400])
    ax.text(0.5, 1.03, "Median and IQR; pair n in labels", transform=ax.transAxes,
            ha="center", fontsize=5.5)
    fig.subplots_adjust(left=0.43, right=0.98, top=0.81, bottom=0.24)
    save(fig, "S2A_spacing")


def sf2b():
    d = pd.read_csv(os.path.join(RES, "partner_paired", "tss_spacing_raw.tsv.gz"),
                    sep="\t")
    a = d.loc[d.group == "divergent", "spacing"].values
    b = d.loc[d.group == "pcg_null", "spacing"].values
    grid = np.arange(0, 801, 5.0)
    sa, sb = np.sort(a), np.sort(b)

    def cum(v, s):
        return np.searchsorted(s, v, side="right") / len(s) * 100

    diff = cum(grid, sa) - cum(grid, sb)
    rng = np.random.default_rng(5)
    boots = np.empty((600, len(grid)))
    for i in range(600):
        boots[i] = (cum(grid, np.sort(rng.choice(a, len(a), True)))
                    - cum(grid, np.sort(rng.choice(b, len(b), True))))
    lo, hi = np.percentile(boots, [2.5, 97.5], axis=0)
    fig, ax = plt.subplots(figsize=(75 * MM, 46 * MM))
    ax.fill_between(grid, lo, hi, color="#CCCCCC", alpha=0.65, linewidth=0,
                    label="95% pointwise bootstrap")
    ax.plot(grid, diff, color="#0072B2", lw=1.2,
            label="Divergent − coding null (unsmoothed)")
    ax.axhline(0, color="k", lw=0.7)
    for thr in (100, 250):
        ax.axvline(thr, color="#999999", ls=":", lw=0.7)
    for thr, dy in ((100, -1.0), (250, -1.0)):
        v = (np.searchsorted(sa, thr, side="right") / len(a)
             - np.searchsorted(sb, thr, side="right") / len(b)) * 100
        ax.plot([thr], [v], "o", color="#0072B2", ms=3, zorder=4)
        ax.annotate(f"{v:+.1f} pp", xy=(thr, v), xytext=(thr + 8, v + dy),
                    fontsize=5.5, color="#333333", va="top")
    ax.set_xlim(0, 812)
    ax.set_xticks([0, 200, 400, 600, 800])
    ymin = 2 * np.floor(min(lo.min(), diff.min(), 0) / 2)
    ymax = 2 * np.ceil(max(hi.max(), diff.max(), 0) / 2)
    ax.set_ylim(ymin, ymax)
    ax.set_yticks(np.arange(ymin, ymax + 0.1, 2))
    ax.set_xlabel("TSS-to-TSS spacing (bp)")
    ax.set_ylabel("Δ cumulative fraction (pp)")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.01),
              fontsize=5.5, handlelength=1.4, labelspacing=0.3,
              borderaxespad=0.2)
    fig.subplots_adjust(left=0.18, right=0.98, top=0.81, bottom=0.24)
    save(fig, "S2B_within100")


def sf2c():
    hu = pd.read_csv(os.path.join(RES, "partner_paired", "cage.tsv"), sep="\t").iloc[0]
    mo = pd.read_csv(os.path.join(RES, "partner_paired", "cage_mouse.tsv"), sep="\t").iloc[0]
    cats = [("both", "Both active", "#0072B2"),
            ("partner_only", "Partner only", "#56B4E9"),
            ("lnc_only", "lncRNA only", "#E69F00"),
            ("neither", "Neither", "#DDDDDD")]
    fig, ax = plt.subplots(figsize=(53 * MM, 46 * MM))
    rows = [("Human", hu), ("Mouse", mo)]
    y = np.arange(len(rows))[::-1]
    left = np.zeros(len(rows))
    for key, lab, col in cats:
        vals = np.array([100 * r[1][key] / r[1]["n_pairs"] for r in rows])
        ax.barh(y, vals, left=left, color=col, height=0.72, label=lab)
        for yi, x0, v in zip(y, left, vals):
            if v > 6:
                ax.text(x0 + v / 2, yi, f"{v:.0f}", ha="center", va="center",
                        fontsize=5.5, color="white" if col != "#DDDDDD" else "#333")
        left += vals
    ax.set_yticks(y); ax.set_yticklabels([f"{r[0]}\n(n={int(r[1]['n_pairs']):,})" for r in rows], fontsize=5.5)
    ax.set_xlim(0, 100); ax.set_ylim(-0.48, 1.48)
    ax.set_xlabel("Pairs (%)")
    handles = [Patch(facecolor=c, label=l) for _, l, c in cats]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.57, 0.99),
               ncol=2, fontsize=5.5, handlelength=0.65, columnspacing=0.8,
               handletextpad=0.3, frameon=False)
    fig.subplots_adjust(left=0.26, right=0.94, top=0.81, bottom=0.24)
    save(fig, "S2C_mouse_active")


def sf3a():
    t = load("tissue_disease/tables/gtex_class_by_tissue.tsv")
    t = t.sort_values("share_LTR", ascending=False).head(25)
    short = {
        "Testis": "Testis", "Nerve - Tibial": "Nerve: tibial", "Lung": "Lung",
        "Adipose - Subcutaneous": "Adipose: subcut.",
        "Skin - Sun Exposed (Lower leg)": "Skin: sun-exposed",
        "Breast - Mammary Tissue": "Breast",
        "Cells - EBV-transformed lymphocytes": "EBV lymphocytes",
        "Adipose - Visceral (Omentum)": "Adipose: visceral",
        "Brain - Nucleus accumbens (basal ganglia)": "Brain: accumbens",
        "Small Intestine - Terminal Ileum": "Ileum",
        "Skin - Not Sun Exposed (Suprapubic)": "Skin: unexposed",
        "Brain - Spinal cord (cervical c-1)": "Spinal cord",
        "Muscle - Skeletal": "Skeletal muscle",
    }
    fig, axes = plt.subplots(1, 2, figsize=(115 * MM, 56 * MM))
    # Preserve the selected 25 tissues while avoiding illegible 25-row text.
    for ax, rows in zip(axes, [t.iloc[:13], t.iloc[13:]]):
        y = np.arange(len(rows))[::-1]
        labels = [short.get(v, v.split(" (")[0].replace(" - ", ": ")) for v in rows.tissue]
        ax.barh(y, rows.share_LTR * 100,
                color=["#D55E00" if v == "Testis" else "#4A6FA5" for v in rows.tissue],
                height=0.67)
        ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=5.5)
        ax.tick_params(axis="y", length=0)
        ax.set_xlim(0, 12); ax.set_xticks([0, 4, 8, 12])
        ax.set_xticklabels(["0%", "4%", "8%", "12%"])
        ax.set_ylim(-0.6, 12.6)
    axes[0].set_position([0.24, 0.20, 0.25, 0.61])
    axes[1].set_position([0.75, 0.20, 0.21, 0.61])
    fig.text(0.58, 0.93, "Top 25 of 49 tissues by LTR count share", ha="center", fontsize=5.5)
    fig.text(0.58, 0.06, "LTR count share among expressed lncRNAs (%)", ha="center", fontsize=7)
    save(fig, "S3A_ltr_tissue")


def sf3b():
    det = ["PCG_det", "divergent_det", "intergenic_det"]
    lab = ["PCG", "Divergent", "Intergenic"]
    col = ["#0072B2", "#E69F00", "#56B4E9"]
    hu = load("scbasecount/sample_class_detection.tsv")
    mo = load("scbasecount/mouse_sample_detection_all.tsv")
    fig, ax = plt.subplots(figsize=(68 * MM, 56 * MM))
    ticks, labels = [], []
    pos = 0
    # three of the six classes are constant or near-constant in rank, so a box
    # degenerates into a line. A bubble strip keeps every class comparable by
    # showing how the samples distribute across ranks.
    for name, df in [("Human", hu), ("Mouse", mo)]:
        all_det = ["PCG_det", "divergent_det", "antisense_det", "intronic_det",
                   "sense_overlapping_det", "intergenic_det", "pseudogene_det"]
        ranks = df[all_det].rank(axis=1, ascending=False)
        for c, cc, ll in zip(det, col, lab):
            v = ranks[c].dropna().values
            vals, cnt = np.unique(v, return_counts=True)
            fractions = cnt / cnt.sum()
            ax.scatter(np.full(len(vals), pos), vals,
                       s=95 * fractions, color=cc,
                       linewidths=0, zorder=3)
            ticks.append(pos); labels.append(ll); pos += 1
        pos += 1
    ax.set_xticks(ticks); ax.set_xticklabels(labels, rotation=45, ha="right")
    ax.set_ylabel("Detection rank (1 = highest)")
    ax.set_yticks(range(1, 8))
    ax.set_ylim(7.9, 0.4)
    ax.set_xlim(-0.6, pos - 0.4)
    ax.text(1, 1.03, f"Human (n={len(hu)})", ha="center",
            transform=ax.get_xaxis_transform(), fontsize=5.5)
    ax.text(5, 1.03, f"Mouse (n={len(mo)})", ha="center",
            transform=ax.get_xaxis_transform(), fontsize=5.5)
    legend_sizes = [0.05, 0.25, 1.00]
    handles = [ax.scatter([], [], s=95 * f, color="#888888", linewidths=0,
                          label=f"{f:.0%}") for f in legend_sizes]
    fig.legend(handles=handles, title="Samples at rank (area)", loc="upper center",
               bbox_to_anchor=(0.60, 0.995), ncol=3, fontsize=5.5,
               title_fontsize=5.5, handletextpad=0.4, columnspacing=0.7,
               scatterpoints=1, frameon=False)
    ax.set_ylabel("Rank among 7 classes (1 = highest)", fontsize=6)
    ax.set_yticks(range(1, 8)); ax.set_ylim(7.5, 0.5)
    fig.subplots_adjust(left=0.23, right=0.98, top=0.81, bottom=0.28)
    save(fig, "S3B_rank")




def sf4():
    g = load("gene_master_table_merged.tsv", low_memory=False)
    lnc = g[g.group == "lnc"].copy()
    order = ["divergent", "antisense", "intronic", "sense_overlapping", "intergenic"]
    lab = ["Divergent", "Antisense", "Intronic", "Sense-overlap", "Intergenic"]
    lnc["ref"] = lnc.cage_refined.fillna(0).astype(int)
    tab = pd.crosstab(lnc.cls, lnc.ref).reindex(order)
    allsh = tab.sum(axis=1) / tab.values.sum() * 100
    refsh = tab[1] / tab[1].sum() * 100
    fig, ax = plt.subplots(figsize=(82 * MM, 56 * MM))
    y = np.arange(len(order))[::-1]
    h = 0.34
    ax.barh(y + h / 2, allsh.values, h, color="#BBBBBB",
            label=f"All lncRNAs (n = {int(tab.values.sum()):,})")
    ax.barh(y - h / 2, refsh.values, h, color="#0072B2",
            label=f"CAGE-refined (n = {int(tab[1].sum()):,})")
    for yi, a, b in zip(y, allsh.values, refsh.values):
        ax.text(max(a, b) + 0.6, yi, f"{b - a:+.1f}", va="center", fontsize=5.6, color="#333333")
    ax.set_yticks(y); ax.set_yticklabels(lab)
    ax.set_xlabel("Class share among lncRNAs (%)")
    ax.set_xlim(0, 62)
    ax.set_xticks([0, 20, 40, 60])
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), fontsize=5.8, handlelength=1.0)
    fig.subplots_adjust(left=0.29, right=0.98, top=0.82, bottom=0.25)
    save(fig, "S4A_refined_subset")




def sf4b():
    sf = load("seq_features.tsv", low_memory=False)
    sf["cage_refined"] = pd.to_numeric(sf.cage_refined, errors="coerce").fillna(0)
    order = ["PCG", "divergent", "antisense", "intronic", "sense_overlapping", "intergenic"]
    lab = ["PCG", "Div", "Anti", "Intro", "Sense", "Inter"]
    traits = [("gc", "GC content"), ("cpg_oe", "CpG observed/expected")]
    fig, axes = plt.subplots(1, 2, figsize=(101 * MM, 56 * MM),
                             gridspec_kw={"wspace": 0.42})
    x = np.arange(len(order))
    for ax, (col, ylab) in zip(axes, traits):
        full = np.array([sf.loc[sf.cls == c, col].dropna().mean() for c in order])
        sub = np.array([sf.loc[(sf.cls == c) & (sf.cage_refined == 1), col]
                        .dropna().mean() for c in order])
        ax.plot(x, full, "o", ms=3.0, color="#888888", label="All genes")
        ax.plot(x, sub, "o", ms=3.0, color="#0072B2", label="CAGE-refined")
        for xi, a, b in zip(x, full, sub):
            ax.plot([xi, xi], [a, b], color="#777777", lw=0.8)
        ax.set_xticks(x); ax.set_xticklabels(lab, rotation=45, ha="right")
        ax.set_ylabel(ylab)
        ax.margins(y=0.16)
    axes[0].legend(loc="upper left", bbox_to_anchor=(-0.05, 1.22), ncol=2,
                   fontsize=5.5, handlelength=0.7, columnspacing=0.7,
                   handletextpad=0.3)
    fig.subplots_adjust(left=0.13, right=0.98, top=0.82, bottom=0.25)
    save(fig, "S4B_trait_order")


if __name__ == "__main__":
    sf1a(); sf1b(); sf1c(); sf2a(); sf2b(); sf2c(); sf3a(); sf3b(); sf4(); sf4b()
