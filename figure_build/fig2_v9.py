#!/usr/bin/env python
"""Fig. 2 v47: 2 x 3 quantitative grid, 61 x 48 mm panel cells.

Coding-adjacent promoters share regulatory architecture without equivalent output.
A illustrative joint motif/binding factors, B CAGE refinement, C promoter output,
D pair-correlation control, E paired nascent shape, F GC-sensitive conservation.
Source summaries are written only under figure_build/work/revision_v47.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager as _fm
from matplotlib.colors import to_rgb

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

W = dict.fromkeys("ABCDEF", 61)
H = dict.fromkeys("ABCDEF", 48)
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
    fig.savefig(os.path.join(OUT, name + ".eps"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=600)
    plt.close(fig)
    print("saved", name, f"{fig.get_size_inches()[0]*25.4:.1f} mm")


def motifs():
    candidates = load("candidate_TFs.tsv")
    selected = ["CTCF", "MAZ", "REST", "E2F6", "ETS1", "ZBTB7A"]
    d = candidates[(candidates.cls == "divergent") &
                   candidates.tf.isin(selected)].set_index("tf").reindex(selected)
    if d.evidence.ne("motif+binding").any() or d.isna().any().any():
        raise ValueError("Selected Fig. 2A factors must have joint motif and binding evidence")
    cols = ["Motif", "Binding"]
    vals = d[["log2OR_motif", "log2OR_binding"]].to_numpy(float)
    fig, ax = plt.subplots(figsize=(W["A"] * MM, H["A"] * MM))
    im = ax.imshow(vals, aspect="auto", cmap="OrRd", vmin=0, vmax=2.3)
    ax.set_xticks(range(2))
    ax.set_xticklabels(cols)
    ax.set_yticks(range(len(selected)))
    ax.set_yticklabels(selected)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    for i in range(vals.shape[0]):
        for j in range(vals.shape[1]):
            ax.text(j, i, f"{vals[i, j]:.2f}", ha="center", va="center",
                    fontsize=6, color="white" if vals[i, j] > 1.25 else "#333333")
    cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.02, fraction=0.05)
    cb.set_label("log$_2$OR vs PCG")
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(width=0.4, length=2)
    ax.set_title("Selected divergent factors", fontsize=6.5)
    fig.subplots_adjust(left=0.25, right=0.85, top=0.86, bottom=0.18)
    save(fig, "F2A_motifs")


def cage_fraction():
    by = load("cage_activity_by_class.tsv").set_index("cls")
    vals = np.array([by.loc[c, "active_frac"] for c in ORDER], float)
    ns = np.array([by.loc[c, "n"] for c in ORDER], float)
    lo, hi = wilson(vals, ns)
    fig, ax = plt.subplots(figsize=(W["B"] * MM, H["B"] * MM))
    partner = pd.read_csv(os.path.join(RES, "partner_paired", "cage.tsv"),
                          sep="\t").iloc[0]
    x = np.arange(len(ORDER)).astype(float)
    x[ORDER.index("divergent")] -= 0.17
    ax.bar(x, vals, color=[C[c] for c in ORDER], width=0.42,
           yerr=np.vstack([vals - lo, hi - vals]), capsize=1.4,
           error_kw=dict(elinewidth=0.6, ecolor="#333333"))
    xd = x[ORDER.index("divergent")] + 0.34
    plo, phi = wilson([partner.frac_partner], [partner.n_pairs])
    ax.bar([xd], [partner.frac_partner], width=0.42, color="white",
           edgecolor="#426EAE", hatch="////", linewidth=0.7,
           yerr=[[partner.frac_partner - plo[0]], [phi[0] - partner.frac_partner]],
           capsize=1.4, error_kw=dict(elinewidth=0.6, ecolor="#333333"),
           label="coding partner")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=1,
              fontsize=5.5, handlelength=1.2, frameon=False)
    ax.set_xticks(np.arange(len(ORDER)))
    ax.set_xticklabels(SHORT, rotation=45, ha="right")
    ax.set_ylabel("CAGE-refined fraction")
    ax.set_ylim(0, 1.12)
    ax.set_yticks([0, 0.5, 1.0])
    fig.subplots_adjust(left=0.24, right=0.97, top=0.84, bottom=0.26)
    save(fig, "F2B_cage_fraction")


def output():
    by = load("cage_activity_by_class.tsv").set_index("cls")
    cg = load("cage_activity.tsv", low_memory=False)
    vals = np.array([by.loc[c, "log10_maxtpm"] for c in ORDER], float)
    x = np.log10(cg["max_tpm"].fillna(0) + 1)
    sem = np.array([x[cg["cls"] == c].dropna().sem() for c in ORDER])
    fig, ax = plt.subplots(figsize=(W["C"] * MM, H["C"] * MM))
    ax.bar(np.arange(len(ORDER)), vals, color=[C[c] for c in ORDER],
           width=0.68, yerr=1.96 * sem, capsize=1.6,
           error_kw=dict(elinewidth=0.6, ecolor="#333333"))
    ax.set_xticks(np.arange(len(ORDER)))
    ax.set_xticklabels(SHORT, rotation=45, ha="right")
    ax.set_ylabel("Mean log$_{10}$(max TPM + 1)")
    ax.set_yticks([0, 0.5, 1.0, 1.5])
    fig.subplots_adjust(left=0.24, right=0.97, top=0.84, bottom=0.26)
    save(fig, "F2C_output")


def pair_rho():
    # scripts/09_cage_activity.py writes independently accumulated lists.
    # Table row indices do NOT identify matched divergent/control observations.
    d = load("divergent_pairs_activity.tsv")
    fig, ax = plt.subplots(figsize=(W["D"] * MM, H["D"] * MM))
    rows = []
    for col, label, colour, style in [
            ("rho_divergent", "Divergent", C["divergent"], "-"),
            ("rho_control_same_strand", "Nearby control", C["PCG"], "--")]:
        v = np.sort(d[col].dropna().to_numpy())
        ax.step(v, np.arange(1, len(v)+1)/len(v), where="post",
                color=colour, ls=style, lw=1, label=f"{label}, n = {len(v):,}")
        rows.append(dict(group=label, n=len(v), median=float(np.median(v))))
    diff = rows[0]["median"] - rows[1]["median"]
    ax.text(0.04, 0.93, f"Δ medians = {diff:+.3f}", transform=ax.transAxes,
            fontsize=5.8, va="top")
    ax.set_xlim(-1, 1); ax.set_ylim(0, 1.03)
    ax.set_xticks([-1, 0, 1]); ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel("CAGE profile Spearman ρ")
    ax.set_ylabel("Cumulative fraction")
    ax.legend(loc="upper left", bbox_to_anchor=(0, 0.83),
              fontsize=5.5, handlelength=1.4)
    fig.subplots_adjust(left=0.24, right=0.97, top=0.91, bottom=0.25)
    pd.DataFrame(rows).to_csv(os.path.join(AUDIT, "F2D_pair_rho_source.tsv"),
                              sep="\t", index=False)
    save(fig, "F2D_pair_rho")


def nascent():
    # body_bins.py already orders same-strand bin means 5' to 3', but retains
    # negative bigWig signs. Restore magnitude using the saved input strand.
    bins = [f"v{i}" for i in range(1, 6)]
    keys = ["pair_id", "role", "geom", "gene"]
    d = load("proseq/body_bins_HCT116_r1.tsv").merge(
        load("proseq/body_bins_input.tsv"), on=keys, validate="one_to_one")
    v = d[bins].to_numpy(float) * np.where(d.strand.eq("-"), -1, 1)[:, None]
    if not np.isfinite(v).all() or (v < 0).any():
        raise ValueError("Unexpected PRO-seq sign or non-finite bin signal")
    if not np.all((d.end - d.start) >= 1000):
        raise ValueError("Body bins require gene bodies >=1 kb")
    if not np.allclose(v.mean(axis=1), d.mean5.abs()):
        raise ValueError("Saved bin mean disagrees with strand-corrected bins")
    # Shape estimand: each gene divided by its own five-bin mean, no pseudocount.
    # Require both roles and nonzero body signal, retaining paired selection.
    keep = v.mean(axis=1) > 0
    d = d.loc[keep].copy()
    d[bins] = v[keep] / v[keep].mean(axis=1)[:, None]
    # Main interpretation is head-to-head architecture, not the convergent subset.
    d = d[d.geom.eq("head_to_head")].copy()
    wide = d.pivot(index="pair_id", columns="role", values=bins).dropna()
    a = np.stack([wide.xs(role, axis=1, level="role")[bins].to_numpy()
                  for role in ["lnc", "pcg"]], axis=1)
    selected = d[d.pair_id.isin(wide.index)]
    # A coding gene can recur in multiple pairs. Bootstrap connected gene-pair
    # clusters, preserving both roles and all appearances of a reused coding partner.
    coding_partner = selected[selected.role.eq("pcg")].set_index("pair_id").gene.reindex(wide.index)
    cluster, unique = pd.factorize(coding_partner, sort=True)
    sums = np.zeros((len(unique), 2, 5))
    np.add.at(sums, cluster, a)
    sizes = np.bincount(cluster)
    rng = np.random.default_rng(47)
    boots = np.empty((2000, 2, 5))
    for i in range(len(boots)):
        idx = rng.integers(len(unique), size=len(unique))
        boots[i] = sums[idx].sum(axis=0) / sizes[idx].sum()
    lo, hi = np.percentile(boots, [2.5, 97.5], axis=0)
    means = a.mean(axis=0)
    rows = []
    fig, ax = plt.subplots(figsize=(W["E"] * MM, H["E"] * MM))
    x = np.arange(1, 6)
    for j, (role, label, colour, marker) in enumerate([
            ("lnc", "lncRNA", C["divergent"], "o"),
            ("pcg", "Coding partner", C["PCG"], "s")]):
        ax.plot(x, means[j], marker=marker, ms=3, lw=1, color=colour, label=label)
        pale = tuple(0.16 * c + 0.84 for c in to_rgb(colour))
        ax.fill_between(x, lo[j], hi[j], color=pale, linewidth=0, zorder=1)
        for k in range(5):
            rows.append(dict(role=role, bin=k + 1, mean=means[j, k],
                             ci_lo=lo[j, k], ci_hi=hi[j, k], n_pairs=len(a),
                             n_coding_partner_clusters=len(unique)))
    ax.axhline(1, color="#BBBBBB", lw=0.6, zorder=0)
    ax.set_xticks(x)
    ax.set_xlabel("Gene-body bin (5′ → 3′)")
    ax.set_ylabel("Signal / gene's five-bin mean")
    ax.set_ylim(0.55, 1.78)
    ax.set_yticks([0.6, 1.0, 1.4])
    ax.legend(loc="upper right", fontsize=5.6, handlelength=1.5)
    ax.text(0.97, 0.40, f"HCT116, replicate 1\nn = {len(a):,} H2H pairs",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=5.7)
    fig.subplots_adjust(left=0.25, right=0.97, top=0.91, bottom=0.25)
    pd.DataFrame(rows).to_csv(os.path.join(AUDIT, "F2E_nascent_source.tsv"),
                              sep="\t", index=False)
    selected[keys + ["strand"] + bins].to_csv(
        os.path.join(AUDIT, "F2E_nascent_selected.tsv"), sep="\t", index=False)
    save(fig, "F2E_nascent")


def conservation():
    pc = load("robustness_partial_corr.tsv")
    fig, ax = plt.subplots(figsize=(W["F"] * MM, H["F"] * MM))
    y = np.arange(len(pc))[::-1]
    for yi, r in zip(y, pc.itertuples()):
        ax.plot([r.rho_raw, r.rho_GC_controlled], [yi, yi],
                color="#BBBBBB", lw=1.0, zorder=1)
    ax.scatter(pc.rho_raw, y, s=16, color="#0072B2", zorder=3, label="raw")
    ax.scatter(pc.rho_GC_controlled, y, s=16, facecolor="white",
               edgecolor="#0072B2", linewidth=0.9, zorder=3,
               label="GC-controlled")
    ax.axvline(0, color="k", lw=0.6)
    ax.set_yticks(y)
    abbrev = dict(zip(ORDER, SHORT))
    ax.set_yticklabels([f"{abbrev[c]}, {int(n):,}" for c, n in zip(pc.cls, pc.n)],
                       fontsize=5.8)
    ax.set_xlabel("ρ with phastCons")
    ax.set_title("Class vs PCG, n total", fontsize=6.3, pad=20)
    ax.set_xlim(-0.46, 0.07)
    ax.set_xticks([-0.4, -0.2, 0])
    ax.legend(loc="lower center", bbox_to_anchor=(0.43, 1.01), ncol=2,
              handletextpad=0.2, columnspacing=0.5, fontsize=5.5)
    fig.subplots_adjust(left=0.39, right=0.97, top=0.75, bottom=0.25)
    save(fig, "F2F_conservation")


if __name__ == "__main__":
    motifs(); cage_fraction(); output(); pair_rho(); nascent(); conservation()
