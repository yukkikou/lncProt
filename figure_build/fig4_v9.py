#!/usr/bin/env python
"""Fig. 4 v47: source-derived context, constraint and genetic evidence.

Quantitative grid. Cross-species annotation and shared-window constraint do not
establish transcript identity or excess genetic coupling. Panel dimensions are
70/55/58 mm (top) and 85/98 mm (bottom); no assembly or results are modified.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager as _fm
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
C = {"PCG": "#426EAE", "divergent": "#E69F00", "antisense": "#009E73",
     "intronic": "#5D3A9B", "sense_overlapping": "#CC79A7",
     "intergenic": "#56B4E9"}
LBL = {"PCG": "PCG", "divergent": "Divergent", "antisense": "Antisense",
       "intronic": "Intronic", "sense_overlapping": "Sense-overlap",
       "intergenic": "Intergenic"}
LNC = ["divergent", "antisense", "intronic", "sense_overlapping", "intergenic"]
ORDER = ["PCG"] + LNC
SHORT = ["PCG", "Div", "Anti", "Intro", "Sense", "Inter"]

W = {"A": 70, "B": 55, "C": 58, "D": 85, "E": 98}
H = {"A": 48, "B": 48, "C": 48, "D": 52, "E": 52}
AUDIT = os.path.join(ROOT, "figure_build", "work", "revision_v47")
os.makedirs(AUDIT, exist_ok=True)


def load(name, **kw):
    return pd.read_csv(os.path.join(RES, name), sep="\t", **kw)


def wilson(frac, n, z=1.96):
    p = np.asarray(frac, float); n = np.asarray(n, float)
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return np.clip(centre - half, 0, 1), np.clip(centre + half, 0, 1)


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=600)
    plt.close(fig)
    print("saved", name, f"{fig.get_size_inches()[0]*25.4:.1f} mm")


def age():
    # Corrected source-strand-aware cross-species annotation detection.
    # A nearby target annotation is positional evidence, not transcript birth age.
    comp = load('comparative/age_method_comparison.tsv')
    comp = comp[comp.method.eq('same_strand')].set_index('cls').loc[LNC]
    fig, ax = plt.subplots(figsize=(W['A'] * MM, H['A'] * MM))
    y = np.arange(len(LNC))[::-1]
    for offset, field, colour, marker, label in [
            (0.11, 'detected_fraction', '#0072B2', 'o', 'Any annotation'),
            (-0.11, 'any_lncrna_fraction', '#D95F02', 's', 'lncRNA annotation')]:
        vals = comp[field].to_numpy(float)
        n = comp['n'].to_numpy(float)
        lo, hi = wilson(vals, n)
        ax.errorbar(vals * 100, y + offset,
                    xerr=np.array([vals - lo, hi - vals]) * 100,
                    fmt=marker, color=colour, ms=3.2, lw=0.7, capsize=1,
                    label=label)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{lab} ({int(n):,})" for lab, n in
                        zip(['Div', 'Anti', 'Intro', 'Sense', 'Inter'], comp.n)],
                       fontsize=5.8)
    ax.set_xlabel('Cross-species detection (%)')
    ax.set_xlim(0, 55)
    ax.set_xticks([0, 25, 50])
    ax.set_ylim(-0.6, len(LNC) - 0.4)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, 1.25),
              fontsize=5.5, handlelength=1.0, labelspacing=0.2)
    fig.subplots_adjust(left=0.34, right=0.97, top=0.76, bottom=0.24)
    save(fig, 'F4A_age')


def phylop():
    pp = load("phylop/partial_corr_phylop.tsv")
    fig, ax = plt.subplots(figsize=(W["B"] * MM, H["B"] * MM))
    y = np.arange(len(pp))[::-1]
    for yi, r in zip(y, pp.itertuples()):
        ax.plot([r.rho_raw, r.rho_GC_controlled], [yi, yi],
                color="#BBBBBB", lw=1.0, zorder=1)
    ax.scatter(pp.rho_raw, y, s=16, color="#0072B2", zorder=3, label="raw")
    ax.scatter(pp.rho_GC_controlled, y, s=16, facecolor="white",
               edgecolor="#0072B2", linewidth=0.9, zorder=3, label="GC-controlled")
    ax.axvline(0, color="k", lw=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(["Div", "Anti", "Intro", "Sense", "Inter"])
    ax.set_xlabel("ρ with phyloP (class vs PCG)", fontsize=6.4)
    ax.set_xlim(-0.45, 0.06)
    ax.set_xticks([-0.4, -0.2, 0])
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2,
              handletextpad=0.2, columnspacing=0.5, fontsize=5.5)
    fig.subplots_adjust(left=0.30, right=0.98, top=0.82, bottom=0.24)
    save(fig, "F4B_phylop")


def cliff(a, b):
    """P(a>b)-P(a<b), including ties, without a quadratic comparison matrix."""
    u = stats.mannwhitneyu(a, b, alternative="two-sided",
                           method="asymptotic").statistic
    return 2 * u / (len(a) * len(b)) - 1


def substitutions():
    sub = load("comparative/G_promoter_substitution.tsv", index_col=0)
    meta = load("gene_master_table.tsv", index_col=0, low_memory=False)[["cls", "group"]]
    te = load("te_promoter_stats.tsv", index_col=0, low_memory=False)[["tss_in_ltr"]]
    sub = sub.join(meta).join(te)
    boxes = [sub[sub.group == "pcg"].rate_non.dropna().values] + \
            [sub[sub.cls == c].rate_non.dropna().values for c in LNC]
    labs = SHORT
    cols = [C["PCG"]] + [C[c] for c in LNC]
    boxes.append(sub[(sub.cls == "intergenic") & (sub.tss_in_ltr == 1)].rate_non.dropna().values)
    labs = labs + ["Inter-\nLTR"]
    cols = cols + ["#D55E00"]
    fig, ax = plt.subplots(figsize=(W["C"] * MM, H["C"] * MM))
    bp = ax.boxplot(boxes, patch_artist=True, showfliers=False, widths=0.6,
                    medianprops=dict(color="k", lw=0.8))
    for patch, c in zip(bp["boxes"], cols):
        patch.set_facecolor(c); patch.set_alpha(0.75); patch.set_linewidth(0.5)
    ax.set_xticks(range(1, len(boxes) + 1))
    ax.set_xticklabels(labs, rotation=45, ha="right")
    cl = pd.read_csv(os.path.join(RES, "fig4_v9", "C_cliffs.tsv"), sep="\t").set_index("cls")
    pcg_v = sub.loc[sub.group == "pcg", "rate_non"].dropna().values
    ltr_v = sub.loc[(sub.cls == "intergenic") & (sub.tss_in_ltr == 1),
                    "rate_non"].dropna().values
    ltr_delta = cliff(ltr_v, pcg_v)
    lo, hi = ax.get_ylim()
    band = hi + (hi - lo) * 0.16
    ax.set_ylim(lo, band * 1.06)
    ax.plot([0.5, len(boxes) - 0.5], [band, band], color="#CCCCCC", lw=0.6)
    # bootstrap the Cliff's delta for every box against the PCG reference
    rng = np.random.default_rng(11)

    def cliff_ci(a, b, n_boot=400):
        obs = cliff(a, b)
        boots = []
        for _ in range(n_boot):
            ai = rng.choice(a, len(a), replace=True)
            bi = rng.choice(b, len(b), replace=True)
            boots.append(cliff(ai, bi))
        return obs, np.percentile(boots, 2.5), np.percentile(boots, 97.5)

    deltas = [None]
    cis = [None]
    for c in LNC:
        v = sub.loc[sub.cls == c, "rate_non"].dropna().values
        saved = float(cl.loc[c, "cliffs_delta"])
        if not np.isclose(saved, cliff(v, pcg_v), rtol=0, atol=1e-12):
            raise ValueError(f"Saved Cliff's delta disagrees with per-gene rates: {c}")
        deltas.append(saved)
        cis.append(cliff_ci(v, pcg_v)[1:] if len(v) > 5 else None)
    deltas.append(float(ltr_delta))
    cis.append(cliff_ci(ltr_v, pcg_v)[1:] if len(ltr_v) > 5 else None)
    source = []
    for i, (dv, ci) in enumerate(zip(deltas, cis), start=1):
        if dv is None:
            continue
        source.append(dict(group=labs[i - 1].replace("\n", ""),
                           n=len(boxes[i - 1]), cliffs_delta=dv,
                           ci_lo=ci[0], ci_hi=ci[1]))
        txt = f"{dv:+.2f}"
        if ci is not None:
            # show the interval only when it crosses zero, to keep it legible
            if ci[0] <= 0 <= ci[1]:
                txt += "\n(ns)"
        ax.text(i, band + (hi - lo) * 0.03, txt, ha="center",
                va="bottom", fontsize=5.5, linespacing=1.15)
    ax.set_ylabel("Substitutions/site\n(non-CpG)")
    ax.set_title("Cliff's δ vs PCG", fontsize=6.3, pad=18)
    pd.DataFrame(source).to_csv(os.path.join(AUDIT, "F4C_substitutions_source.tsv"),
                                sep="\t", index=False)
    fig.subplots_adjust(left=0.27, right=0.99, top=0.76, bottom=0.28)
    save(fig, "F4C_substitutions")


def coloc():
    # Saved binomial GLMs, outcome H4>0.8, divergent relative to same-strand
    # controls. These CIs use covariance clustered by pair across tissues.
    tests = ["logistic_adjusted::H4>0.8", "logistic_adjusted_full::H4>0.8"]
    d = load("coloc/summary_tests.tsv").set_index("test").loc[tests]
    pairs = load("coloc/tables/coloc_pair_level.tsv")
    counts = pairs.groupby("group").pair_id.nunique()
    fig, ax = plt.subplots(figsize=(W["D"] * MM, H["D"] * MM))
    y = np.array([1, 0])
    for yi, r, marker in zip(y, d.itertuples(), ["o", "s"]):
        ax.errorbar(r.OR, yi, xerr=[[r.OR-r.CI_lo], [r.CI_hi-r.OR]],
                    fmt=marker, ms=4, color="#0072B2", lw=1, capsize=2)
        ax.text(1.24, yi, f"{r.OR:.2f} [{r.CI_lo:.2f}, {r.CI_hi:.2f}]\nP = {r.p:.3f}",
                va="center", fontsize=5.9)
    ax.axvline(1, color="#777777", lw=0.7)
    ax.set_xscale("log")
    ax.set_xlim(0.19, 2.8)
    ax.set_xticks([0.25, 0.5, 1, 2])
    ax.set_xticklabels(["0.25", "0.5", "1", "2"])
    ax.set_yticks(y)
    ax.set_yticklabels(["Primary\nDistance + expression",
                        "Full\n+ eGene breadth"], fontsize=6)
    ax.set_ylim(-0.75, 1.75)
    ax.set_xlabel("Adjusted OR for H4 > 0.8", fontsize=6.6)
    ax.set_title("Divergent vs same-strand controls", fontsize=6.5, pad=7)
    r = d.iloc[0]
    fig.text(0.5, 0.05,
             f"{int(r.n_div):,}/{int(r.n_ctl):,} pair–tissues; "
             f"{counts['divergent']:,}/{counts['control']:,} pairs\n"
             "95% CI, clustered by pair", ha="center", fontsize=5.9)
    fig.subplots_adjust(left=0.34, right=0.98, top=0.82, bottom=0.34)
    d.reset_index().to_csv(os.path.join(AUDIT, "F4D_coloc_source.tsv"),
                           sep="\t", index=False)
    save(fig, "F4D_coloc")


def promoter_body():
    # Same per-gene phyloP contrast as scripts/43_constraint_structure.py.
    # The historical 2,414/278 split was distance <=700/>700 bp, NOT actual
    # strand-aware promoter BED intersection. Label the estimand explicitly.
    raw = load("constraint_structure/gene_profiles_raw.tsv", index_col=0)
    meta = load("gene_master_table.tsv", index_col=0, low_memory=False)
    pairs = load("divergent_pairs.tsv")
    delta = raw.prom_phylop - raw.body_phylop
    signed = (meta.tss.reindex(pairs.lnc_gid).to_numpy() -
              meta.tss.reindex(pairs.pcg_gid).to_numpy())
    h2h = np.where(pairs.lnc_strand.eq("+"), signed > 0, signed < 0)
    ids = [pairs.loc[pairs.distance.le(700), "lnc_gid"],
           meta.index[meta.group.eq("pcg")],
           pairs.loc[pairs.distance.gt(700), "lnc_gid"],
           pairs.loc[pairs.distance.gt(700) & h2h, "lnc_gid"]]
    names = ["Divergent ≤700 bp", "PCGs", "Divergent >700 bp", "H2H >700 bp"]
    markers = ["o", "s", "o", "D"]
    colours = [C["divergent"], C["PCG"], "#777777", "#777777"]
    rng = np.random.default_rng(47)
    rows, selected = [], []
    fig, ax = plt.subplots(figsize=(W["E"] * MM, H["E"] * MM))
    for yi, (name, genes, colour, marker) in enumerate(zip(names, ids, colours, markers)):
        v = delta.reindex(genes).dropna()
        if not v.index.is_unique:
            raise ValueError("Promoter/body bootstrap requires unique genes")
        # Gene sampling uncertainty, not biological replicate uncertainty.
        boots = np.empty(2000)
        for j in range(0, len(boots), 50):
            boots[j:j+50] = np.median(rng.choice(v.to_numpy(), size=(50, len(v))), axis=1)
        lo, hi = np.percentile(boots, [2.5, 97.5])
        med = float(v.median())
        y = len(names) - 1 - yi
        ax.errorbar(med, y, xerr=[[med-lo], [hi-med]], fmt=marker,
                    color=colour, ms=4, capsize=2, lw=1)
        ax.text(0.78, y, f"{med:+.2f} [{lo:+.2f}, {hi:+.2f}]",
                va="center", fontsize=6)
        rows.append(dict(group=name, n_total=len(genes), n_valid=len(v),
                         median=med, ci_lo=lo, ci_hi=hi))
        selected.extend(dict(group=name, gene=gene, delta=value) for gene, value in v.items())
    ax.axvline(0, color="#AAAAAA", lw=0.6, zorder=0)
    ax.set_yticks(np.arange(4)[::-1])
    ax.set_yticklabels([f"{r['group']}\nn = {r['n_valid']:,}" for r in rows], fontsize=6)
    ax.set_xlim(-0.2, 1.45)
    ax.set_xticks([0, 0.25, 0.5, 0.75])
    ax.set_ylim(-0.65, 3.65)
    ax.set_xlabel("Promoter − body phyloP", fontsize=6.6)
    ax.set_title("Median and gene-bootstrap 95% CI", fontsize=6.5, pad=7)
    fig.subplots_adjust(left=0.36, right=0.98, top=0.82, bottom=0.23)
    pd.DataFrame(rows).to_csv(os.path.join(AUDIT, "F4E_prom_body_source.tsv"),
                              sep="\t", index=False)
    pd.DataFrame(selected).to_csv(os.path.join(AUDIT, "F4E_prom_body_selected.tsv"),
                                  sep="\t", index=False)
    save(fig, "F4E_prom_body")


if __name__ == "__main__":
    age(); phylop(); substitutions(); coloc(); promoter_body()
