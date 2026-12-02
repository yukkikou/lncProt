#!/usr/bin/env python
"""48: strand-agnostic annotation-supported syntenic gene-body detection.

Lift human lncRNA endpoints through one chain. Require target span >= half
source length and >=50% overlap of both mapped and annotated intervals.
Retain all accepted gene IDs and biotypes. This is interval overlap, not
reciprocal-best orthology. Mouse and rat provide equivalent ancestral evidence.
"""
import os
import sys
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pylib.progress import step, safe_write_path, df_to_md, WORKDIR
from pylib import age_evidence as ae

RES = os.path.join(WORKDIR, "results")
CMP = os.path.join(WORKDIR, "data", "comparative")
OUT = os.path.join(RES, "comparative")
SPECIES = ae.SPECIES


def load_genes(gtf):
    data = defaultdict(list)
    import gzip
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            a = ae.attrs(f[8])
            data[ae.canon(f[0])].append((int(f[3]) - 1, int(f[4]),
                a.get("gene_id", ""), a.get("gene_biotype", a.get("gene_type", "")), f[6]))
    out = {}
    for chrom, rows in data.items():
        bins = defaultdict(list)
        for i, r in enumerate(rows):
            for bn in range(r[0] // 1000000, (r[1] - 1) // 1000000 + 1):
                bins[bn].append(i)
        out[chrom] = rows, bins
    return out


def lift_interval(db, chrom, start, end):
    for ch in ae.candidates(db, chrom, start, end):
        qs, qe = db._lift_pos(ch, start), db._lift_pos(ch, end - 1)
        if qs is None or qe is None:
            continue
        if ch.q_strand == "+":
            return dict(chrom=ch.q_name, start=qs, end=qe + 1, orientation="+")
        return dict(chrom=ch.q_name, start=ch.q_size - qe - 1,
                    end=ch.q_size - qs, orientation="-")
    return None


def body_matches(target, chrom, start, end):
    entry = target.get(ae.canon(chrom))
    if entry is None:
        return []
    rows, bins = entry
    candidates = set()
    for bn in range(start // 1000000, (end - 1) // 1000000 + 1):
        candidates.update(bins.get(bn, []))
    matches = []
    for k in sorted(candidates):
        s, e, gid, bt, strand = rows[k]
        ov = min(e, end) - max(s, start)
        if ov > 0 and ov >= 0.5 * (end - start) and ov >= 0.5 * (e - s):
            matches.append(dict(gene_id=gid, biotype=bt, strand=strand,
                                overlap_bp=ov, mapped_fraction=ov / (end - start),
                                target_fraction=ov / (e - s)))
    return sorted(matches, key=lambda r: r["gene_id"])


def main():
    with step("48_age_synteny") as st:
        meta = pd.read_csv(os.path.join(RES, "gene_master_table.tsv"),
                           sep="\t", index_col=0, low_memory=False)
        genes = pd.read_csv(os.path.join(WORKDIR, "data", "genes", "genes.tsv"),
                            sep="\t", low_memory=False).set_index("gene_id")
        g = genes.reindex(meta.index[meta.group == "lnc"])
        res = pd.DataFrame(index=g.index)
        for sp, _, chain_rel, gtf_rel in SPECIES:
            db = ae.AgeChainDB(os.path.join(CMP, chain_rel))
            target = load_genes(os.path.join(CMP, gtf_rel))
            records = []
            for r in g.itertuples():
                valid = (pd.notna(r.chr) and pd.notna(r.start) and pd.notna(r.end)
                         and r.start >= 1 and r.end >= r.start)
                rec = ae.empty_record("mapping_failed" if valid else "invalid_source")
                lf = lift_interval(db, str(r.chr), int(r.start) - 1, int(r.end)) if valid else None
                if lf is not None:
                    qs, qe = lf["start"], lf["end"]
                    rec.update(mapped=1, target_chrom=lf["chrom"], target_start0=qs,
                               target_end0=qe, chain_orientation=lf["orientation"])
                    # An endpoint-mapped envelope can span unaligned gaps. This
                    # legacy span gate is not a minimum aligned-base fraction.
                    if qe - qs < 0.5 * (r.end - r.start + 1):
                        rec["status"] = "mapped_span_filtered"
                    else:
                        ae.annotate_record(rec, body_matches(target, lf["chrom"], qs, qe))
                records.append(rec)
            ae.add_species(res, sp, records)
            st.note("{}: detected={}/{} mapped={} assessable={}".format(
                sp, int(res[sp].sum()), len(res), int(res[sp + "_mapped"].sum()),
                int(res[sp + "_assessable"].sum())))
            del db, target
        ae.classify_evidence(res)
        res.to_csv(safe_write_path(os.path.join(OUT, "E_transcript_age_synteny.tsv")), sep="\t")
        tab = ae.class_table(meta, res)
        tab.to_csv(safe_write_path(os.path.join(OUT, "E_class_x_age_synteny.tsv")), sep="\t")
        rows = []
        m = meta.loc[res.index, ["strand"]].join(res)
        for sp, _, _, _ in SPECIES:
            a, b = (m.loc[m.strand == strand, sp] for strand in ("+", "-"))
            chi2, p, _, _ = chi2_contingency([[a.sum(), len(a) - a.sum()],
                                             [b.sum(), len(b) - b.sum()]])
            rows.append(dict(species=sp, plus=a.mean(), minus=b.mean(), chi2=chi2, pval=p))
        strand_check = pd.DataFrame(rows)
        strand_check.to_csv(safe_write_path(os.path.join(OUT, "age_synteny_strand_check.tsv")),
                            sep="\t", index=False)
        st.summary_md("results/comparative/step_summaries/48_age.md",
                      "48 annotation-supported syntenic gene-body detection",
                      "Strand-agnostic >=50% overlap of each interval. Target biotypes "
                      "are separated. No identity-aware orthology or birth-age claim. "
                      "Failed mapping and span filtering remain explicit.\n\n"
                      + df_to_md(tab.reset_index(), "d") + "\n\n"
                      + df_to_md(strand_check, ".4f"))


if __name__ == "__main__":
    main()
