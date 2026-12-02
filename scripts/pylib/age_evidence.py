"""Shared annotation-evidence rules for age modules 34E and 48 only.

Depths describe the most distant sampled human-relative comparison with an
annotation match, conditional on homology. They are not transcript birth dates
or identity-aware orthology calls. Mouse and rat are equivalent evidence.
"""
import gzip
import json
from bisect import bisect_right
from collections import defaultdict

import numpy as np
import pandas as pd

from pylib.chainlift import Chain, ChainDB

SPECIES = [
    ("macaque", 1, "chains/hg38ToRheMac10.over.chain.gz",
     "gtf/Macaca_mulatta.Mmul_10.116.gtf.gz"),
    ("mouse", 2, "chains/hg38ToMm39.over.chain.gz",
     "gtf/Mus_musculus.GRCm39.116.gtf.gz"),
    ("rat", 2, "chains/hg38ToRn7.over.chain.gz",
     "gtf/Rattus_norvegicus.mRatBN7.2.110.gtf.gz"),
]
SPECIES_NAMES = [s[0] for s in SPECIES]
EVIDENCE_CLASSES = ["human_rodent_annotation", "human_macaque_annotation",
                    "mapped_no_annotation", "partial_mapping_no_annotation",
                    "mapping_unresolved"]
LNC_BIOTYPES = {"lncrna", "lincrna", "antisense", "sense_intronic",
                "sense_overlapping", "3prime_overlapping_ncrna",
                "bidirectional_promoter_lncrna", "macro_lncrna",
                "non_coding", "processed_transcript"}


def canon(chrom):
    return chrom[3:] if chrom.lower().startswith("chr") else chrom


class AgeChainDB(ChainDB):
    """Age-local complete UCSC reader, including final one-field blocks.

    The shared legacy reader drops final blocks. Keep its other clients,
    including mode 34G, unchanged while making the age mapping complete.
    """
    def _parse(self, path):
        opener = gzip.open if str(path).endswith(".gz") else open
        cur = None
        with opener(path, "rt") as fh:
            for line in fh:
                p = line.split()
                if not p or p[0].startswith("#"):
                    continue
                if p[0] == "chain":
                    if p[4] != "+":
                        raise ValueError("UCSC source strand must be +")
                    cur = Chain(int(p[5]), int(p[6]), p[7], int(p[8]), p[9])
                    self.by_tname[p[2]].append(cur)
                    tc, qc = int(p[5]), int(p[10])
                elif cur is not None and len(p) in (1, 3):
                    size = int(p[0])
                    cur.blocks.append((tc, qc, size))
                    cur.block_t.append(tc)
                    if len(p) == 3:
                        tc += size + int(p[1])
                        qc += size + int(p[2])
                    else:
                        cur = None
                else:
                    raise ValueError("Invalid chain record: " + line[:100])


def candidates(db, chrom, start, end):
    """Return source-start-ordered chains covering both interval endpoints."""
    key = next((k for k in (chrom, canon(chrom), "chr" + canon(chrom))
                if k in db.by_tname), None)
    if key is None or end <= start:
        return []
    chains = db.by_tname[key]
    if key not in db._bin_cache:
        bins = defaultdict(list)
        for i, ch in enumerate(chains):
            for bn in range(ch.t_start // 1000000, (ch.t_end - 1) // 1000000 + 1):
                bins[bn].append(i)
        db._bin_cache[key] = bins
    return [chains[i] for i in db._bin_cache[key].get(start // 1000000, [])
            if chains[i].t_start <= start and end - 1 < chains[i].t_end]


def target_strand(source_strand, chain_orientation):
    if source_strand not in ("+", "-") or chain_orientation not in ("+", "-"):
        raise ValueError("Invalid source strand or chain orientation")
    return source_strand if chain_orientation == "+" else (
        "-" if source_strand == "+" else "+")


def lift_point(db, chrom, pos):
    for ch in candidates(db, chrom, pos, pos + 1):
        qp = db._lift_pos(ch, pos)
        if qp is not None:
            qp = qp if ch.q_strand == "+" else ch.q_size - qp - 1
            return ch.q_name, qp, ch.q_strand
    return None


def attrs(text):
    return {part.strip().split(" ", 1)[0]: part.strip().split(" ", 1)[1].strip('"')
            for part in text.strip().split(";") if " " in part.strip()}


def biotype_kind(bt):
    if bt.lower() == "protein_coding":
        return "coding"
    if bt.lower() in LNC_BIOTYPES:
        return "lncrna"
    return "other"


def load_tss(path):
    data = defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "transcript" or f[6] not in ("+", "-"):
                continue
            a = attrs(f[8])
            # Both source and target positions use 0-based coordinates here.
            pos = int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1
            data[(canon(f[0]), f[6])].append((pos, a.get("gene_id", ""),
                a.get("transcript_id", ""), a.get("gene_biotype", a.get("gene_type", ""))))
    return {key: (np.array([r[0] for r in sorted(rows)], dtype=np.int64),
                  sorted(rows)) for key, rows in data.items()}


def tss_matches(db, chrom, pos, strand, either=False, win=1000):
    matches = []
    for s in (("+", "-") if either else (strand,)):
        entry = db.get((canon(chrom), s))
        if entry is None:
            continue
        positions, rows = entry
        lo = np.searchsorted(positions, pos - win, side="left")
        hi = np.searchsorted(positions, pos + win, side="right")
        for p, gid, tid, bt in rows[lo:hi]:
            matches.append(dict(gene_id=gid, transcript_id=tid, biotype=bt,
                                strand=s, tss0=int(p), distance_bp=abs(int(p) - pos)))
    return sorted(matches, key=lambda r: (r["distance_bp"], r["gene_id"], r["transcript_id"]))


def empty_record(status):
    return dict(mapped=0, assessable=0, status=status, detected=0,
                lncrna=0, coding=0, other=0, target_chrom="", target_start0=np.nan,
                target_end0=np.nan, target_strand="", chain_orientation="",
                target_gene_ids="", target_biotypes="", target_hits="[]")


def annotate_record(record, matches):
    record["assessable"] = 1
    record["detected"] = int(bool(matches))
    record["status"] = "mapped_annotation" if matches else "mapped_no_annotation"
    for kind in ("lncrna", "coding", "other"):
        record[kind] = int(any(biotype_kind(m["biotype"]) == kind for m in matches))
    record["target_gene_ids"] = ";".join(sorted({m["gene_id"] for m in matches}))
    record["target_biotypes"] = ";".join(sorted({m["biotype"] for m in matches}))
    record["target_hits"] = json.dumps(matches, separators=(",", ":"))
    return record


def add_species(res, sp, records):
    frame = pd.DataFrame(records, index=res.index)
    for col in frame:
        res[sp + "_" + col] = frame[col]
    # Compatibility boolean, never an orthology assertion. Failure is recorded
    # separately and must not be interpreted as observed annotation absence.
    res[sp] = frame["detected"]


def classify_evidence(res):
    mapped = sum(res[s + "_assessable"] for s in SPECIES_NAMES)
    rodent = (res.mouse == 1) | (res.rat == 1)
    macaque = res.macaque == 1
    level = pd.Series(np.where(rodent, 2, np.where(macaque, 1, 0)), index=res.index)
    res["evidence_level"] = level.where(mapped > 0).astype(float)
    res["evidence_class"] = np.select(
        [rodent, macaque, mapped == 3, mapped > 0], EVIDENCE_CLASSES[:4],
        default="mapping_unresolved")
    res["n_species_assessable"] = mapped
    res["lncrna_evidence_level"] = pd.Series(np.where(
        (res.mouse_lncrna == 1) | (res.rat_lncrna == 1), 2,
        np.where(res.macaque_lncrna == 1, 1, 0)), index=res.index).where(mapped > 0)
    res["rodent_detected"] = rodent.astype(int)
    # Legacy column names retained for numerical consumers, with corrected
    # semantics and NaN for wholly unresolved mapping. No false birth labels.
    res["age_level"] = res.evidence_level
    res["age_class"] = res.evidence_class
    res["orthology_status"] = "not_assessed_annotation_overlap_only"
    return res


def class_table(meta, res):
    joined = meta[["cls", "group"]].join(res[["evidence_class"]])
    return pd.crosstab(joined.loc[joined.group == "lnc", "cls"],
                       joined.loc[joined.group == "lnc", "evidence_class"]).reindex(
                           columns=EVIDENCE_CLASSES, fill_value=0)
