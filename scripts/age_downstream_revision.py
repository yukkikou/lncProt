#!/usr/bin/env python
"""Age-only derived updates from existing tables; no raw expression reruns.

Called by downstream scripts for --evidence-only or their normal evidence
summary. Nonessential age-adjusted claims are retired, not renamed as ages.
"""
import importlib.util
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, binomtest, fisher_exact

from pylib import age_evidence as ae
from pylib.progress import WORKDIR, safe_write_path

ROOT = Path(WORKDIR)
RES = ROOT / "results"
EVIDENCE_FIELDS = ["evidence_level", "evidence_class", "lncrna_evidence_level",
                   "rodent_detected", "n_species_assessable", "orthology_status"]
SPECIES_FIELDS = [s + "_" + f for s in ae.SPECIES_NAMES
                  for f in ("mapped", "assessable", "status", "detected", "lncrna", "coding")]
JOIN_FIELDS = EVIDENCE_FIELDS + SPECIES_FIELDS


def load_evidence(base=False):
    ev = pd.read_csv(RES / "comparative/E_transcript_age.tsv", sep="\t", index_col=0,
                     usecols=lambda c: c in JOIN_FIELDS or c == "gene_id", low_memory=False)
    if base:
        ev.index = ev.index.astype(str).str.split(".").str[0]
        ev = ev[~ev.index.duplicated()]
    return ev


def read(rel, **kwargs):
    return pd.read_csv(RES / rel, sep="\t", low_memory=False, **kwargs)


def write(frame, rel, index=False):
    frame.to_csv(safe_write_path(RES / rel), sep="\t", index=index)


def breadth_evidence(h=None):
    if h is None:
        h = read("developmental/human_by_gene.tsv")
    ev = load_evidence(base=True)
    h = h.set_index("base").join(ev)
    rows = []
    for group, sub in [("all_available_genes", h), ("lncRNA", h[h.group == "lnc"])]:
        for feature in ("breadth_frac", "organ_breadth", "stage_breadth", "tau"):
            for score in ("evidence_level", "lncrna_evidence_level"):
                ok = sub[[score, feature]].dropna()
                rho, p = spearmanr(ok[score], ok[feature])
                rows.append(dict(population=group, feature=feature, score=score,
                                 n=len(ok), rho=rho, pval=p,
                                 interpretation="annotation detectability association; not transcript age"))
    result = pd.DataFrame(rows)
    write(result, "developmental/annotation_evidence_vs_breadth.tsv")
    return result


def sensitivity_evidence():
    meta = read("gene_master_table.tsv", index_col=0)
    ph = read("phylop/phylop_per_gene.tsv", index_col=0)
    d = meta[["group", "cage_refined"]].join(load_evidence()).join(ph[["phylop_mean"]])
    d = d[d.group == "lnc"]
    rows = []
    for label, sub in [("all_lnc", d), ("highconf_lnc", d[d.cage_refined == 1])]:
        row = dict(group=label, n=len(sub), interpretation="annotation evidence, not birth age")
        for category in ae.EVIDENCE_CLASSES:
            row[category + "_n"] = int((sub.evidence_class == category).sum())
            row[category + "_fraction"] = float((sub.evidence_class == category).mean())
        for score in ("evidence_level", "lncrna_evidence_level"):
            ok = sub[[score, "phylop_mean"]].dropna()
            rho, p = spearmanr(ok[score], ok.phylop_mean)
            row[score + "_rho_phylop"], row[score + "_pval"], row[score + "_n_corr"] = rho, p, len(ok)
        rows.append(row)
    result = pd.DataFrame(rows)
    write(result, "evo_sensitivity/annotation_evidence_sensitivity.tsv")
    return result


def retire_bootstrap():
    result = read("evo_boot/bootstrap.tsv")
    result = result[~result.statistic.str.contains("age", case=False)].copy()
    write(result, "evo_boot/bootstrap.tsv")
    return result


def strand_evidence():
    meta = read("gene_master_table.tsv", index_col=0)
    d = meta[["strand", "chrom", "group"]].join(load_evidence())
    pcg = d[d.group == "pcg"]
    pp, pn = (int((pcg.strand == s).sum()) for s in ("+", "-"))
    rows = []
    for category in ae.EVIDENCE_CLASSES:
        sub = d[(d.group == "lnc") & (d.evidence_class == category)]
        pos, neg = (int((sub.strand == s).sum()) for s in ("+", "-"))
        n = pos + neg
        if n < 20:
            continue
        z = 1.96
        frac = pos / n
        centre = frac + z*z/(2*n)
        half = z*np.sqrt(frac*(1-frac)/n + z*z/(4*n*n))
        denom = 1 + z*z/n
        from scipy.stats import chi2_contingency
        tab = pd.crosstab(sub.chrom, sub.strand)
        rows.append(dict(source="evidence_" + category, n=n, plus=pos, minus=neg,
                         plus_frac=frac, ci_low=(centre-half)/denom, ci_high=(centre+half)/denom,
                         p_vs_half=binomtest(pos,n,0.5).pvalue,
                         p_vs_PCG=fisher_exact([[pos,neg],[pp,pn]])[1],
                         chrom_het_p=chi2_contingency(tab.values)[1]))
    old = read("strand_controls/S_sources.tsv")
    old = old[~old.source.str.startswith(("age_", "evidence_"))].copy()
    result = pd.concat([old, pd.DataFrame(rows)], ignore_index=True)
    for pcol, fcol in (("p_vs_half", "fdr_vs_half"), ("p_vs_PCG", "fdr_vs_PCG")):
        result[fcol] = bh(result[pcol])
    write(result, "strand_controls/S_sources.tsv")
    return result


def bh(values):
    from scipy.stats import false_discovery_control
    return false_discovery_control(np.asarray(values, float))


def refresh_specificity():
    v = read("sc_atlas/gene_celltype_specificity.tsv", index_col=0)
    v = v.drop(columns=[c for c in ["age_level", "age_class"] + JOIN_FIELDS if c in v])
    v = v.join(load_evidence(base=True))
    write(v, "sc_atlas/gene_celltype_specificity.tsv", index=True)
    tests = read("sc_atlas/cross_system_specificity_tests.tsv")
    tests = tests[~tests.test.str.contains("age level|transcript age", case=False, regex=True)].copy()
    for family, sub in tests.groupby("family"):
        tests.loc[sub.index, "fdr"] = bh(sub.pval)
    write(tests, "sc_atlas/cross_system_specificity_tests.tsv")
    return tests


def retire_census_age():
    tests = read("cosmic/cgc_hallmark_host_tests.tsv")
    tests = tests[tests.family != "age"].copy()
    write(tests, "cosmic/cgc_hallmark_host_tests.tsv")
    return tests


def pair_evidence(dp=None):
    if dp is None:
        dp = read("review_p0/P2_pair_table.tsv.gz")
    ev = load_evidence()
    dp = dp.drop(columns=[c for c in ["age_level", "age_class", "mouse", "mouse_present",
                                     "older_than_mouse"] + JOIN_FIELDS if c in dp])
    for col in JOIN_FIELDS:
        dp[col] = dp.lnc_gid.map(ev[col])
    write(dp, "review_p0/P2_pair_table.tsv.gz")
    stats = read("review_p0/P2_pair_stats_by_orientation.tsv")
    stats = stats.drop(columns=[c for c in ("mouse_present", "older_than_mouse") if c in stats])
    h2h = dp.h2h if dp.h2h.dtype == bool else dp.h2h.astype(str).str.lower().eq("true")
    for label, sub in (("head_to_head", dp[h2h]), ("convergent", dp[~h2h])):
        mask = stats.subset == label
        stats.loc[mask, "mouse_annotation_fraction"] = sub.mouse_detected.mean()
        stats.loc[mask, "rodent_annotation_fraction"] = sub.rodent_detected.mean()
        stats.loc[mask, "mouse_assessable_fraction"] = sub.mouse_assessable.mean()
        stats.loc[mask, "any_annotation_fraction"] = (sub.evidence_level.fillna(0) > 0).mean()
    write(stats, "review_p0/P2_pair_stats_by_orientation.tsv")
    return stats


if __name__ == "__main__":
    import sys
    modes = {"38": breadth_evidence, "44": sensitivity_evidence, "45": retire_bootstrap,
             "47": strand_evidence, "72": refresh_specificity, "77": retire_census_age,
             "90p2": pair_evidence}
    for key in (sys.argv[1:] or list(modes)):
        result = modes[key]()
        print(key, "updated rows", len(result), flush=True)
