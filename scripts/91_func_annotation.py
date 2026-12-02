#!/usr/bin/env python
"""91_func_annotation.py — prior functional annotation of lncRNA classes (v2).

Assembles published functional evidence for every master lncRNA gene from
several sources at explicitly different evidence strength, then asks whether
functional annotation, and the balance between cancer and non-cancer function,
depends on the promoter-origin class.

Evidence channels (strongest first)
  T1  EVLncRNAs 3.0        literature-curated function, Cancer vs Others
  T1  manually curated GO  non-IEA GO reached through RNAcentral
  T1  lnc2Cancer 3.0       literature-curated cancer associations
  T1  LncRNADisease 3.0    literature-curated disease associations
  T2  RNADisease 4.0       experimentally validated disease associations
  T2  COSMIC v104 NCV      observed somatic non-coding variants
  T2  ONGene               reviewed ncRNA cancer genes
  T3  RNADisease 4.0 pred  algorithm-predicted associations (weak by design)
  T3  GO IEA               electronic GO from Rfam families
  cov RNAcentral / NONCODE transcript coverage, MalaCards / Expression Atlas tags

Inputs (read-only resource tree plus extracted copies under data/func_annot)
  data/func_annot/hs_GRCh38.gff3.gz
  data/func_annot/goa_human_rna.gaf.gz
  data/func_annot/evl3/{lncRNA_human.csv,function_human.csv}
  data/func_annot/rd4/RNADiseasev4.0_RNA-disease_experiment_lncRNA.xlsx
  data/func_annot/rd4/RNADisease_RNA-disease_lncRNA_predict.csv
  data/func_annot/doid.obo
  /media/share/resource/database/LncRNADisease3.0/website_alldata.tsv
  /media/share/resource/database/lnc2Cancer3.0/lncRNA.xlsx
  /media/share/resource/database/NONCODE6.0/NONCODEv6_human_hg38_lncRNA.gtf.gz
  results/gene_master_table.tsv, data/genes/genes.tsv
  results/tissue_disease/tables/gtex_gene_tau.tsv

Outputs under results/func_annot/
  lnc_functional_annotation.tsv   per-gene evidence table
  class_tier_fisher.tsv           class tests per tier
  class_summary.tsv               per-class fractions
  corrected_matched_sensitivity_v46.tsv  joint unique-ID matching, exact paired ORs
  corrected_*_v46.*              IDs, support, balance, attrition, regression audits
  Historical matched_sensitivity.tsv and div_vs_inter_matched.tsv are superseded.
  cancer_balance.tsv              cancer share among annotated genes per class
  mechanism_by_class.tsv          EVLncRNAs mechanism mix per class
"""
import bisect
import collections
import gzip
import os
import pickle
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pylib.progress import step, WORKDIR

RES = os.path.join(WORKDIR, "results")
FA = os.path.join(WORKDIR, "data", "func_annot")
DB = "/media/share/resource/database"
OUT = os.path.join(RES, "func_annot")
LNC = ["divergent", "antisense", "intronic", "sense_overlapping", "intergenic"]

os.makedirs(OUT, exist_ok=True)

CANCER_WORDS = (
    "carcinoma", "cancer", "tumor", "tumour", "neoplasm", "neoplasia",
    "leukemia", "leukaemia", "lymphoma", "sarcoma", "glioma", "glioblastoma",
    "melanoma", "myeloma", "adenocarcinoma", "myelodysplastic",
    "myeloproliferative", "oncocytoma", "blastoma", "chorioadenoma",
)


def norm(s):
    return str(s).strip().upper()


def load_master():
    m = pd.read_csv(os.path.join(RES, "gene_master_table.tsv"), sep="\t",
                    low_memory=False)
    return m[m.group == "lnc"].copy()


def gene_index():
    idx = collections.defaultdict(list)
    meta = {}
    with open(os.path.join(WORKDIR, "data", "genes", "genes.tsv")) as f:
        f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            gid, group = p[0], p[2]
            if group == "lnc":
                meta[gid] = dict(chrom=p[4], start=int(p[5]), end=int(p[6]),
                                 name=p[3])
                idx[p[4]].append((int(p[5]), int(p[6]), gid))
    for c in idx:
        idx[c].sort()
    starts = {c: [x[0] for x in v] for c, v in idx.items()}
    return idx, starts, meta


def overlaps(idx, starts, chrom, s, e):
    lst = idx.get(chrom)
    if not lst:
        return []
    out = []
    j = bisect.bisect_right(starts[chrom], e)
    while j > 0:
        gs, ge, gid = lst[j - 1]
        if gs > e:
            break
        if ge >= s:
            out.append(gid)
        j -= 1
        if len(out) > 50:
            break
    return out


def gff3_join(idx, starts):
    pat = re.compile(r"Name=([^;]+);.*?type=([^;]+);databases=([^;]+)")
    gene_dbs = collections.defaultdict(set)
    gene_evl = collections.defaultdict(set)
    gene_urs = collections.defaultdict(set)
    with gzip.open(os.path.join(FA, "hs_GRCh38.gff3.gz"), "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "transcript":
                continue
            m = pat.search(p[8])
            if not m:
                continue
            urs, rtype, dbs = m.group(1), m.group(2), m.group(3)
            if "lncRNA" not in rtype and rtype != "antisense":
                continue
            dl = set(x.strip() for x in dbs.split(","))
            chrom = "chr" + p[0] if p[0] != "M" else "chrM"
            for gid in overlaps(idx, starts, chrom, int(p[3]), int(p[4])):
                gene_urs[gid].add(urs)
                gene_dbs[gid] |= dl
                if "EVlncRNAs" in dl:
                    gene_evl[gid].add(urs)
    return gene_dbs, gene_evl, gene_urs


def go_join(gene_urs):
    manual = collections.defaultdict(set)
    iea = collections.defaultdict(set)
    with gzip.open(os.path.join(FA, "goa_human_rna.gaf.gz"), "rt") as f:
        for line in f:
            if line.startswith("!"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[0] != "RNAcentral" or "lncRNA" not in p[11]:
                continue
            urs, term, ev = p[1], p[4], p[6]
            (manual if ev != "IEA" else iea)[urs].add(term)
    gm, gi = collections.defaultdict(set), collections.defaultdict(set)
    for gid, ursset in gene_urs.items():
        for u in ursset:
            if u in manual:
                gm[gid] |= manual[u]
            if u in iea:
                gi[gid] |= iea[u]
    return gm, gi


def load_doid_cancer_set():
    """DOIDs descending from neoplasm (DOID:162) through is_a."""
    parents = collections.defaultdict(set)
    cur = None
    with open(os.path.join(FA, "doid.obo")) as f:
        for line in f:
            line = line.rstrip("\n")
            if line == "[Term]":
                cur = None
                continue
            if line.startswith("id: "):
                cur = line[4:]
            elif line.startswith("is_a: ") and cur:
                parents[cur].add(line[6:].split(" ")[0])
    cache = {}

    def is_cancer(term):
        stack, seen = [term], set()
        while stack:
            t = stack.pop()
            if t == "DOID:162":
                return True
            if t in seen:
                continue
            seen.add(t)
            stack.extend(parents.get(t, ()))
        return False

    return is_cancer


def alias_tokens(name, alias):
    toks = set()
    for field in (name, alias):
        if pd.isna(field):
            continue
        for t in re.split(r"[,;|/]", str(field)):
            t = t.strip().upper()
            t = re.sub(r"\s*-\s*\d+$", "", t)
            if t and len(t) > 1:
                toks.add(t)
    return toks


def load_evl3(sym2gid):
    lnc = pd.read_csv(os.path.join(FA, "evl3", "lncRNA_human.csv"))
    fn = pd.read_csv(os.path.join(FA, "evl3", "function_human.csv"))
    name2gid = {}
    for r in lnc.itertuples():
        toks = alias_tokens(r._2, r.Alias)
        gid = None
        for tok in toks:
            if tok in sym2gid:
                gid = next(iter(sym2gid[tok]))
                break
        if gid is None:
            continue
        name2gid[norm(r._2)] = gid
        for tok in toks:
            name2gid.setdefault(tok, gid)
    rows = collections.defaultdict(lambda: dict(
        n=0, cancer=0, other=0, types=set()))
    for r in fn.itertuples():
        key = norm(r._2)
        gid = name2gid.get(key)
        if gid is None:
            continue
        d = rows[gid]
        d["n"] += 1
        cat = str(r._9).strip().lower()
        if cat == "cancer":
            d["cancer"] += 1
        elif cat == "others":
            d["other"] += 1
        ft = str(r._16).strip().lower()
        if ft and ft != "nan":
            for t in ft.split("/"):
                if t:
                    d["types"].add(t)
    return rows


def load_ld3(sym2gid):
    ld = pd.read_csv(os.path.join(DB, "LncRNADisease3.0", "website_alldata.tsv"),
                     sep="\t")
    ld = ld[(ld["Species"] == "Homo sapiens") & (ld["ncRNA Category"] == "LncRNA")]
    rows = collections.defaultdict(lambda: dict(n=0, cancer=0, diseases=set()))
    for r in ld.itertuples():
        gids = sym2gid.get(norm(r._1))
        if not gids:
            continue
        # column order: ncRNA Symbol(1) Category(2) Species(3) Disease Name(4)
        dis = str(r[4]).lower()
        cancer = any(w in dis for w in CANCER_WORDS)
        for gid in gids:
            d = rows[gid]
            d["n"] += 1
            d["diseases"].add(dis)
            if cancer:
                d["cancer"] += 1
    return rows


def load_l2c(sym2gid):
    l2 = pd.read_excel(os.path.join(DB, "lnc2Cancer3.0", "lncRNA.xlsx"))
    rows = collections.defaultdict(lambda: dict(n=0, cancers=set()))
    for r in l2.itertuples():
        gids = sym2gid.get(norm(r.name))
        if not gids:
            continue
        for gid in gids:
            rows[gid]["n"] += 1
            rows[gid]["cancers"].add(str(r[2]).lower())
    return rows


def load_rd4(sym2gid, is_cancer):
    x = pd.read_excel(os.path.join(
        FA, "rd4", "RNADiseasev4.0_RNA-disease_experiment_lncRNA.xlsx"))
    x = x[x["specise"] == "Homo sapiens"]
    rows = collections.defaultdict(lambda: dict(n=0, cancer=0))
    for r in x.itertuples():
        gids = sym2gid.get(norm(r._3))
        if not gids:
            continue
        do = str(r._6)
        flag = 0
        if do.startswith("DOID:"):
            flag = int(is_cancer(do))
        else:
            flag = int(any(w in str(r._5).lower() for w in CANCER_WORDS))
        for gid in gids:
            rows[gid]["n"] += 1
            rows[gid]["cancer"] += flag
    pred = collections.Counter()
    for ch in pd.read_csv(os.path.join(
            FA, "rd4", "RNADisease_RNA-disease_lncRNA_predict.csv"),
            usecols=["RNA_symbol", "RNA_type"], chunksize=500_000):
        for s in ch.loc[ch.RNA_type == "lncRNA", "RNA_symbol"]:
            gids = sym2gid.get(norm(s))
            if gids:
                for gid in gids:
                    pred[gid] += 1
    return rows, pred


def load_noncode(idx, starts):
    counts = collections.Counter()
    pat = re.compile(r'gene_id "([^"]+)"')
    with gzip.open(os.path.join(
            DB, "NONCODE6.0", "NONCODEv6_human_hg38_lncRNA.gtf.gz"), "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "transcript":
                continue
            chrom = "chr" + p[0] if p[0] != "M" else "chrM"
            for gid in overlaps(idx, starts, chrom, int(p[3]), int(p[4])):
                counts[gid] += 1
    return counts


def ncv_counts(symbols):
    cache = os.path.join(FA, "ncv_per_symbol.pkl")
    if os.path.exists(cache):
        return pickle.load(open(cache, "rb"))
    n_mut = collections.Counter()
    studies = collections.defaultdict(set)
    path = os.path.join(WORKDIR, "data", "cosmic", "extracted",
                        "Cosmic_NonCodingVariants_v104_GRCh38.tsv.gz")
    with gzip.open(path, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        i_g = hdr.index("GENE_SYMBOL")
        i_s = hdr.index("COSMIC_STUDY_ID")
        for line in f:
            p = line.rstrip("\n").split("\t")
            g = p[i_g].upper()
            if g in symbols:
                n_mut[g] += 1
                if p[i_s]:
                    studies[g].add(p[i_s])
    obj = dict(n_mut=n_mut, studies={k: len(v) for k, v in studies.items()})
    pickle.dump(obj, open(cache, "wb"))
    return obj


def build_table(master, meta, gene_dbs, gene_evl, gene_urs, gm, gi, ncv,
                evl3, ld3, l2c, rd4, rd4pred, noncode):
    ong = set()
    with open(os.path.join(FA, "ongene_ncrna.txt")) as f:
        for line in f:
            ong.add(line.strip().upper())
    rows = []
    for x in master.itertuples():
        gid = x.gene_id
        s = x.gene_name.upper()
        g = meta.get(gid)
        e3 = evl3.get(gid, dict(n=0, cancer=0, other=0, types=set()))
        l3 = ld3.get(gid, dict(n=0, cancer=0, diseases=set()))
        c2 = l2c.get(gid, dict(n=0, cancers=set()))
        r4 = rd4.get(gid, dict(n=0, cancer=0))
        rows.append(dict(
            gene_id=gid, gene_name=x.gene_name, cls=x.cls,
            chrom=x.chrom, tss=x.tss, strand=x.strand,
            gene_length=(g["end"] - g["start"]) if g else np.nan,
            go_manual=int(gid in gm), n_go_manual=len(gm.get(gid, ())),
            go_iea=int(gid in gi), n_go_iea=len(gi.get(gid, ())),
            evlnc=int(gid in gene_evl),
            evl3_entry=int(e3["n"] > 0), evl3_rows=e3["n"],
            evl3_cancer_rows=e3["cancer"], evl3_other_rows=e3["other"],
            evl3_types=";".join(sorted(e3["types"])),
            ld3_rows=l3["n"], ld3_cancer_rows=l3["cancer"],
            ld3_diseases=len(l3["diseases"]),
            l2c_rows=c2["n"], l2c_cancer_types=len(c2["cancers"]),
            rd4exp_rows=r4["n"], rd4exp_cancer_rows=r4["cancer"],
            rd4pred_rows=rd4pred.get(gid, 0),
            malacards=int("MalaCards" in gene_dbs.get(gid, ())),
            expression_atlas=int("Expression_Atlas" in gene_dbs.get(gid, ())),
            ncrna_cancer_gene=int(s in ong),
            ncv_mutations=ncv["n_mut"].get(s, 0),
            ncv_studies=ncv["studies"].get(s, 0),
            n_urs=len(gene_urs.get(gid, ())),
            noncode_transcripts=noncode.get(gid, 0),
        ))
    return pd.DataFrame(rows)


TIER_DEFS = {
    "go_manual": lambda d: d.go_manual == 1,
    "go_iea": lambda d: d.go_iea == 1,
    "evlnc_tag": lambda d: d.evlnc == 1,
    "evl3_any": lambda d: d.evl3_entry == 1,
    "evl3_cancer": lambda d: d.evl3_cancer_rows > 0,
    "evl3_non_cancer_only": lambda d: (d.evl3_entry == 1) & (d.evl3_cancer_rows == 0),
    "ld3_cancer": lambda d: d.ld3_cancer_rows > 0,
    "l2c_any": lambda d: d.l2c_rows > 0,
    "rd4exp_cancer": lambda d: d.rd4exp_cancer_rows > 0,
    "rd4pred_any": lambda d: d.rd4pred_rows > 0,
    "malacards": lambda d: d.malacards == 1,
    "ncrna_cancer_gene": lambda d: d.ncrna_cancer_gene == 1,
}


def class_tests(d):
    rows = []
    for t, fn in TIER_DEFS.items():
        flag = fn(d).astype(int)
        for cls in LNC:
            a = int(((d.cls == cls) & (flag == 1)).sum())
            b = int((d.cls == cls).sum()) - a
            c = int(((d.cls != cls) & (flag == 1)).sum())
            e = int((d.cls != cls).sum()) - c
            orr, p = stats.fisher_exact([[a, b], [c, e]])
            rows.append(dict(tier=t, cls=cls, n=a, frac=a / max(a + b, 1),
                             OR=orr, p=p))
    res = pd.DataFrame(rows)
    res["q"] = stats.false_discovery_control(res.p, method="bh")
    return res


def cancer_balance(d):
    """Among genes with curated function, the cancer share per class."""
    out = []
    for src, entry_col, cancer_fn in [
        ("EVLncRNAs3", d.evl3_entry == 1, d.evl3_cancer_rows > 0),
        ("LncRNADisease3", d.ld3_rows > 0, d.ld3_cancer_rows > 0),
        ("RNADisease4", d.rd4exp_rows > 0, d.rd4exp_cancer_rows > 0),
    ]:
        sub = d[entry_col]
        for cls in LNC:
            s = sub[sub.cls == cls]
            others = sub[sub.cls != cls]
            a = int(cancer_fn.loc[s.index].sum())
            b = len(s) - a
            c = int(cancer_fn.loc[others.index].sum())
            e = len(others) - c
            orr, p = stats.fisher_exact([[a, b], [c, e]])
            out.append(dict(source=src, cls=cls, n_annotated=len(s),
                            cancer_share=a / max(len(s), 1), OR=orr, p=p))
    res = pd.DataFrame(out)
    res["q"] = stats.false_discovery_control(res.p, method="bh")
    return res


def mechanism_by_class(d):
    types = ["interaction", "expression", "mutation", "epigenetics", "locus"]
    sub = d[d.evl3_entry == 1]
    rows = []
    for cls in LNC:
        s = sub[sub.cls == cls]
        for t in types:
            rows.append(dict(cls=cls, mechanism=t, n=len(s),
                             frac=float(s.evl3_types.str.contains(t).mean())
                             if len(s) else np.nan))
    return pd.DataFrame(rows)


def matched_sensitivity(d):
    """v46 joint, unique-ID matching and exact paired inference.

    The focused script can run directly on deposited flags without rebuilding
    annotation resources. It retains all IDs, support/attrition/balance diagnostics,
    TPM-scale GTEx covariates, and a spline-regression sensitivity analysis.
    Historical separate-class quantile/resampling files are not overwritten.
    """
    import importlib.util
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "91b_func_annotation_corrected.py")
    spec = importlib.util.spec_from_file_location("func_annotation_corrected", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.run(d=d, root=WORKDIR, out=OUT)


def main():
    with step("91_func_annotation", "assemble") as st:
        master = load_master()
        idx, starts, meta = gene_index()
        sym2gid = collections.defaultdict(set)
        for gid, m in meta.items():
            sym2gid[norm(m["name"])].add(gid)
        gene_dbs, gene_evl, gene_urs = gff3_join(idx, starts)
        gm, gi = go_join(gene_urs)
        syms = set(x.upper() for x in master.gene_name)
        ncv = ncv_counts(syms)
        is_cancer = load_doid_cancer_set()
        evl3 = load_evl3(sym2gid)
        ld3 = load_ld3(sym2gid)
        l2c = load_l2c(sym2gid)
        rd4, rd4pred = load_rd4(sym2gid, is_cancer)
        noncode = load_noncode(idx, starts)
        d = build_table(master, meta, gene_dbs, gene_evl, gene_urs, gm, gi,
                        ncv, evl3, ld3, l2c, rd4, rd4pred, noncode)
        d.to_csv(os.path.join(OUT, "lnc_functional_annotation.tsv"),
                 sep="\t", index=False)
        st.note(f"genes={len(d)} evl3={int((d.evl3_entry==1).sum())} "
                f"ld3={int((d.ld3_rows>0).sum())} l2c={int((d.l2c_rows>0).sum())} "
                f"rd4exp={int((d.rd4exp_rows>0).sum())} "
                f"rd4pred={int((d.rd4pred_rows>0).sum())}")

    with step("91_func_annotation", "tests") as st:
        res = class_tests(d)
        res.to_csv(os.path.join(OUT, "class_tier_fisher.tsv"), sep="\t",
                   index=False)
        cb = cancer_balance(d)
        cb.to_csv(os.path.join(OUT, "cancer_balance.tsv"), sep="\t", index=False)
        mech = mechanism_by_class(d)
        mech.to_csv(os.path.join(OUT, "mechanism_by_class.tsv"), sep="\t",
                    index=False)
        sens = matched_sensitivity(d)
        sens.to_csv(os.path.join(OUT, "corrected_matched_sensitivity_v46.tsv"),
                    sep="\t", index=False)
        summ = d.groupby("cls").agg(
            n=("gene_id", "size"),
            go_manual=("go_manual", "mean"), go_iea=("go_iea", "mean"),
            evlnc_tag=("evlnc", "mean"), evl3_any=("evl3_entry", "mean"),
            evl3_cancer=("evl3_cancer_rows", lambda s: (s > 0).mean()),
            ld3_any=("ld3_rows", lambda s: (s > 0).mean()),
            ld3_cancer=("ld3_cancer_rows", lambda s: (s > 0).mean()),
            l2c_any=("l2c_rows", lambda s: (s > 0).mean()),
            rd4exp_any=("rd4exp_rows", lambda s: (s > 0).mean()),
            rd4pred_any=("rd4pred_rows", lambda s: (s > 0).mean()),
            malacards=("malacards", "mean"),
            ncv_studies=("ncv_studies", "mean"),
        )
        summ.to_csv(os.path.join(OUT, "class_summary.tsv"), sep="\t")
        st.note(f"tests={len(res)} balance={len(cb)} matched={len(sens)}")


if __name__ == "__main__":
    main()
