#!/usr/bin/env python
"""Focused age correction checks and reproducible numerical diagnostics.

--unit runs small synthetic strand, terminal-block, coordinate and equivalent
rodent tests. Default summarizes completed 34E/48 outputs and compares the
frozen pre-v46 outputs, without running other modules or producing figures.
"""
import argparse
import importlib.util
import json
import os
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, spearmanr, mannwhitneyu

from pylib import age_evidence as ae
from pylib.progress import WORKDIR, safe_write_path

ROOT = Path(WORKDIR)
OUT = ROOT / "results/comparative"
BACKUP = ROOT / "backup/revision_v46_20261130_222608/comparative"
FILES = {"same_strand": "E_transcript_age.tsv",
         "either_strand": "E_transcript_age_either.tsv",
         "syntenic": "E_transcript_age_synteny.tsv"}


def load_body_module():
    spec = importlib.util.spec_from_file_location("age_body", ROOT / "scripts/48_age_synteny.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def unit_checks():
    import gzip
    body = load_body_module()
    count = 0
    with tempfile.TemporaryDirectory(dir=ROOT / "data") as tmp:
        p = Path(tmp)
        # A terminal-only forward block, and a reverse chain with a gap.
        chain = ("chain 100 chr1 1000 + 100 110 chrA 2000 + 500 510 1\n10\n\n"
                 "chain 100 chr2 1000 + 100 125 chrB 2000 - 500 525 2\n10 5 5\n10\n\n")
        (p / "test.chain").write_text(chain)
        db = ae.AgeChainDB(p / "test.chain")
        expected = {("+", "+"): "+", ("-", "+"): "-",
                    ("+", "-"): "-", ("-", "-"): "+"}
        for key, value in expected.items():
            assert ae.target_strand(*key) == value
            count += 1
        assert ae.lift_point(db, "1", 100) == ("chrA", 500, "+")
        assert ae.lift_point(db, "1", 109) == ("chrA", 509, "+")
        assert ae.lift_point(db, "1", 110) is None
        assert ae.lift_point(db, "2", 115) == ("chrB", 1484, "-")
        assert ae.lift_point(db, "2", 110) is None
        assert body.lift_interval(db, "2", 100, 125) == dict(
            chrom="chrB", start=1475, end=1500, orientation="-")
        count += 6
        # Test actual GTF decoding and all four strand transformations.
        lines = []
        for chrom, tss0 in (("A", 500), ("B", 1499)):
            for strand in ("+", "-"):
                start, end = ((tss0 + 1, tss0 + 10) if strand == "+" else
                              (tss0 - 8, tss0 + 1))
                attr = 'gene_id "g{0}{1}"; transcript_id "t{0}{1}"; gene_biotype "lncRNA";'.format(chrom, strand)
                lines.append("\t".join(map(str, (chrom, "test", "transcript", start,
                                                 end, ".", strand, ".", attr))))
        with gzip.open(p / "test.gtf.gz", "wt") as fh:
            fh.write("\n".join(lines) + "\n")
        tss = ae.load_tss(p / "test.gtf.gz")
        for chrom in ("1", "2"):
            qname, qpos, orientation = ae.lift_point(db, chrom, 100)
            for strand in ("+", "-"):
                target = ae.target_strand(strand, orientation)
                hits = ae.tss_matches(tss, qname, qpos, target, win=0)
                assert len(hits) == 1 and hits[0]["strand"] == target
                count += 1
        assert len(ae.tss_matches(tss, "A", 1500, "+", win=1000)) == 1
        assert not ae.tss_matches(tss, "A", 1501, "+", win=1000)
        count += 2
        # Enumerate all presence patterns and require mouse-rat symmetry.
        rows = []
        for macaque in (0, 1):
            for mouse in (0, 1):
                for rat in (0, 1):
                    r = {}
                    for sp, hit in zip(ae.SPECIES_NAMES, (macaque, mouse, rat)):
                        r.update({sp: hit, sp + "_assessable": 1, sp + "_lncrna": hit})
                    rows.append(r)
        frame = ae.classify_evidence(pd.DataFrame(rows))
        for r in frame.itertuples():
            wanted = 2 if r.mouse or r.rat else (1 if r.macaque else 0)
            assert r.evidence_level == wanted
            swapped = frame[(frame.macaque == r.macaque) &
                            (frame.mouse == r.rat) & (frame.rat == r.mouse)].iloc[0]
            assert r.evidence_class == swapped.evidence_class
            count += 1
        for status in ("mapping_failed", "invalid_source", "mapped_span_filtered"):
            r = pd.DataFrame(index=["g"])
            for sp in ae.SPECIES_NAMES:
                ae.add_species(r, sp, [ae.empty_record(status)])
            ae.classify_evidence(r)
            assert r.at["g", "evidence_class"] == "mapping_unresolved"
            assert pd.isna(r.at["g", "age_level"])
            count += 1
        r = pd.DataFrame(index=["g"])
        for i, sp in enumerate(ae.SPECIES_NAMES):
            rec = ae.empty_record("mapping_failed")
            if i == 0:
                rec["mapped"] = 1
                ae.annotate_record(rec, [])
            ae.add_species(r, sp, [rec])
        ae.classify_evidence(r)
        assert r.at["g", "evidence_class"] == "partial_mapping_no_annotation"
        count += 1
        # Reciprocal interval coverage, with coding and lnc matches kept apart.
        target = {"A": ([(0, 100, "lnc", "lncRNA", "+"),
                         (0, 100, "pcg", "protein_coding", "-")], {0: [0, 1]})}
        hits = body.body_matches(target, "chrA", 50, 150)
        assert len(hits) == 2
        rec = ae.annotate_record(ae.empty_record(""), hits)
        assert rec["lncrna"] == rec["coding"] == 1
        assert not body.body_matches(target, "A", 51, 151)
        count += 3
    print("Focused synthetic checks passed:", count, flush=True)
    return count


def summarize():
    meta = pd.read_csv(ROOT / "results/gene_master_table.tsv", sep="\t", index_col=0,
                       low_memory=False)
    ph = pd.read_csv(ROOT / "results/phylop/phylop_per_gene.tsv", sep="\t", index_col=0)
    te = pd.read_csv(ROOT / "results/te_promoter_stats.tsv", sep="\t", index_col=0,
                     low_memory=False)
    comparisons, strands, species_rows, transitions, stats_rows = [], [], [], [], []
    data_checks = {}
    for method, name in FILES.items():
        res = pd.read_csv(OUT / name, sep="\t", index_col=0, low_memory=False)
        old = pd.read_csv(BACKUP / name, sep="\t", index_col=0)
        assert res.index.is_unique
        assert set(res.index) == (set(meta.index[meta.group == "lnc"]) if method == "syntenic" else set(meta.index))
        assert not res.age_class.isin(["human_specific", "primate", "mammalian", "eutherian"]).any()
        assert res.age_level.dropna().isin([0, 1, 2]).all()
        swap = res.copy()
        for suffix in ("", "_assessable", "_lncrna"):
            swap["mouse" + suffix], swap["rat" + suffix] = res["rat" + suffix], res["mouse" + suffix]
        ae.classify_evidence(swap)
        assert res.evidence_class.equals(swap.evidence_class)
        assert res.evidence_level.equals(swap.evidence_level)
        # Retained IDs/biotypes and detected flags must agree for every species.
        for sp in ae.SPECIES_NAMES:
            assert ((res[sp] == 1) == res[sp + "_target_gene_ids"].notna()).all()
            assert (res[sp] <= res[sp + "_assessable"]).all()
        if method in ("same_strand", "either_strand"):
            for sp in ae.SPECIES_NAMES:
                mapped = res[sp + "_mapped"] == 1
                source = meta.loc[res.index[mapped], "strand"]
                orientation = res.loc[mapped, sp + "_chain_orientation"]
                expected = np.where(orientation == "+", source,
                                    np.where(source == "+", "-", "+"))
                assert (res.loc[mapped, sp + "_target_strand"] == expected).all()
                if method == "same_strand":
                    for row in res.loc[res[sp] == 1].to_dict("records"):
                        hits = json.loads(row[sp + "_target_hits"])
                        assert all(h["strand"] == row[sp + "_target_strand"] and
                                   h["distance_bp"] <= 1000 for h in hits)
        if method == "syntenic":
            for sp in ae.SPECIES_NAMES:
                for encoded in res.loc[res[sp] == 1, sp + "_target_hits"]:
                    assert all(h["mapped_fraction"] >= 0.5 and h["target_fraction"] >= 0.5
                               for h in json.loads(encoded))
        if method == "same_strand":
            same_flags = res[ae.SPECIES_NAMES + [s + "_mapped" for s in ae.SPECIES_NAMES]].copy()
        elif method == "either_strand":
            assert (same_flags[ae.SPECIES_NAMES] <= res[ae.SPECIES_NAMES]).all().all()
            for sp in ae.SPECIES_NAMES:
                assert same_flags[sp + "_mapped"].equals(res[sp + "_mapped"])
        data_checks[method] = {"rows": len(res), "mouse_rat_swap_identical": True,
                               "ids_flags_consistent": True,
                               "mapped_strands_and_match_windows_checked": method != "syntenic",
                               "body_overlap_fractions_checked": method == "syntenic"}
        m = meta[["cls", "group", "strand"]].join(res, how="inner")
        m = m.join(ph[["phylop_mean"]]).join(te[["tss_in_ltr"]])
        ln = m[m.group == "lnc"]
        for label, subset in [("lncRNA", ln), ("PCG", m[m.group == "pcg"])] + [
                (c, ln[ln.cls == c]) for c in ("divergent", "antisense", "intronic",
                                               "sense_overlapping", "intergenic")]:
            if len(subset) == 0:
                continue
            oldsub = old.reindex(subset.index)
            row = dict(method=method, cls=label, n=len(subset),
                       detected_n=int((subset.macaque | subset.mouse | subset.rat).sum()),
                       detected_fraction=float(((subset.macaque | subset.mouse | subset.rat) == 1).mean()),
                       old_human_specific_fraction=float((oldsub.age_class == "human_specific").mean()),
                       any_lncrna_fraction=float((subset.lncrna_evidence_level.fillna(0) > 0).mean()),
                       coding_only_fraction=float(((subset.macaque | subset.mouse | subset.rat) &
                           (subset.lncrna_evidence_level.fillna(0) == 0) &
                           ((subset.macaque_coding | subset.mouse_coding | subset.rat_coding) == 1)).mean()))
            for category in ae.EVIDENCE_CLASSES:
                row[category + "_n"] = int((subset.evidence_class == category).sum())
                row[category + "_fraction"] = float((subset.evidence_class == category).mean())
            comparisons.append(row)
        for sp in ae.SPECIES_NAMES:
            for population, subset in [("lncRNA", ln), ("PCG", m[m.group == "pcg"])]:
                if not len(subset):
                    continue
                a, b = (subset[subset.strand == s] for s in ("+", "-"))
                table = [[a[sp].sum(), len(a) - a[sp].sum()],
                         [b[sp].sum(), len(b) - b[sp].sum()]]
                _, p, _, _ = chi2_contingency(table)
                ma, mb = a[a[sp + "_assessable"] == 1], b[b[sp + "_assessable"] == 1]
                strands.append(dict(method=method, species=sp, population=population,
                    n_plus=len(a), n_minus=len(b), plus=a[sp].mean(), minus=b[sp].mean(), pval=p,
                    plus_mapped=a[sp + "_mapped"].mean(), minus_mapped=b[sp + "_mapped"].mean(),
                    plus_assessable_n=len(ma), minus_assessable_n=len(mb),
                    plus_conditional=ma[sp].mean(), minus_conditional=mb[sp].mean()))
            for cls, subset in [("lncRNA", ln)] + [(c, ln[ln.cls == c]) for c in sorted(ln.cls.unique())]:
                hits = subset[sp] == 1
                species_rows.append(dict(method=method, species=sp, cls=cls, n=len(subset),
                    mapped_n=int(subset[sp + "_mapped"].sum()),
                    assessable_n=int(subset[sp + "_assessable"].sum()), detected_n=int(hits.sum()),
                    lncrna_n=int(subset[sp + "_lncrna"].sum()),
                    coding_n=int(subset[sp + "_coding"].sum()), other_n=int(subset[sp + "_other"].sum()),
                    coding_only_n=int((hits & (subset[sp + "_coding"] == 1) &
                                             (subset[sp + "_lncrna"] == 0)).sum()),
                    mapping_failed_n=int((subset[sp + "_status"] == "mapping_failed").sum()),
                    span_filtered_n=int((subset[sp + "_status"] == "mapped_span_filtered").sum()),
                    mapped_no_annotation_n=int((subset[sp + "_status"] == "mapped_no_annotation").sum()),
                    invalid_source_n=int((subset[sp + "_status"] == "invalid_source").sum())))
        oldln = old.reindex(ln.index)
        trans = pd.crosstab(oldln.age_class.rename("old_class"), ln.evidence_class.rename("new_class"))
        for old_label, r in trans.iterrows():
            for new_label, n in r.items():
                transitions.append(dict(method=method, old_class=old_label, new_class=new_label, n=int(n)))
        for pop, subset in [("all_available_genes", m), ("lncRNA", ln)]:
            for score in ("evidence_level", "lncrna_evidence_level"):
                ok = subset[[score, "phylop_mean"]].dropna()
                rho, p = spearmanr(ok[score], ok.phylop_mean)
                stats_rows.append(dict(method=method, population=pop, test="spearman_vs_phylop",
                    score=score, n=len(ok), statistic=rho, pval=p,
                    interpretation="annotation evidence score, not transcript age"))
        ig = ln[ln.cls == "intergenic"]
        a = ig.loc[ig.tss_in_ltr == 1, "evidence_level"].dropna()
        b = ig.loc[ig.tss_in_ltr == 0, "evidence_level"].dropna()
        u, p = mannwhitneyu(a, b)
        stats_rows.append(dict(method=method, population="intergenic_LTR_vs_nonLTR",
            test="cliffs_delta", score="evidence_level", n=len(a) + len(b),
            n_ltr=len(a), n_nonltr=len(b), statistic=2 * u / (len(a) * len(b)) - 1,
            pval=p, interpretation="nondetection is zero; wholly unresolved excluded"))
    for name, rows in [("age_method_comparison.tsv", comparisons),
                       ("age_method_strand_diagnostics.tsv", strands),
                       ("age_species_diagnostics.tsv", species_rows),
                       ("age_old_new_transitions.tsv", transitions),
                       ("age_evidence_statistics.tsv", stats_rows)]:
        pd.DataFrame(rows).to_csv(safe_write_path(OUT / name), sep="\t", index=False)
    with open(safe_write_path(OUT / "age_revision_checks.json"), "w") as fh:
        json.dump(dict(synthetic_checks=unit_checks(), data_checks=data_checks), fh, indent=2)
    print(pd.DataFrame(comparisons)[["method", "cls", "n", "detected_fraction",
                                   "any_lncrna_fraction", "coding_only_fraction"]].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--unit", action="store_true")
    args = parser.parse_args()
    if args.unit:
        unit_checks()
    else:
        summarize()
