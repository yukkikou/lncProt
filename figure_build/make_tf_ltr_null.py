#!/usr/bin/env python
"""v47 lncRNA-only contingency correction for saved per-factor binding counts.

The saved bound counts were computed after restricting hits to lnc_bases.
Intersecting those bound sets with the old all-gene LTR set yields exactly
lncRNA LTR-bound counts. Reuse those counts, correct the background to the
same lncRNA universe, and preserve the original result file. No raw scan.
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = os.environ.get("LNCPROT_DIR",
                      os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(RES, "final_gaps")
MIN_BOUND = 20

genes = pd.read_csv(os.path.join(RES, "gene_master_table.tsv"), sep="\t",
                    index_col=0, low_memory=False)
te = pd.read_csv(os.path.join(RES, "te_promoter_stats.tsv"), sep="\t",
                 index_col=0, low_memory=False)
genes = genes.join(te[["tss_in_ltr"]])
CLASSES = ["divergent", "antisense", "intronic", "sense_overlapping", "intergenic"]
genes["base"] = genes.index.str.split(".").str[0]
lnc_bases = set(genes.loc[genes.cls.isin(CLASSES), "base"])
ltr_set = set(genes.loc[(genes.tss_in_ltr == 1).fillna(False), "base"]) & lnc_bases
n_ltr, n_all = len(ltr_set), len(lnc_bases)
print("lnc promoters", n_all, "LTR-overlapping", n_ltr)

# In the original computation rh was restricted to lnc_bases before grouping.
# Thus bound and bound∩LTR counts already use the correct lncRNA universe.
# Only the unbound background cells need recalculating.
saved = pd.read_csv(os.path.join(OUT, "tf_ltr_null.tsv"), sep="\t")
assert saved.tf.is_unique
rows = []
for row in saved.itertuples(index=False):
    b_all, b_ltr = int(row.bound_lnc), int(row.bound_ltr)
    assert b_all >= MIN_BOUND and 0 <= b_ltr <= b_all <= n_all
    a, b = b_ltr, b_all - b_ltr
    c, d = n_ltr - b_ltr, (n_all - n_ltr) - (b_all - b_ltr)
    assert min(a, b, c, d) >= 0 and a + b + c + d == n_all
    orr, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    rows.append(dict(tf=row.tf, bound_lnc=b_all, bound_ltr=b_ltr,
                     frac_ltr=b_ltr / b_all, OR=orr, p=p,
                     background_lnc=n_all, background_ltr_lnc=n_ltr,
                     unbound_ltr_lnc=c, unbound_other_lnc=d))

out = pd.DataFrame(rows).sort_values("OR", ascending=False)
out.to_csv(os.path.join(OUT, "tf_ltr_null_v47.tsv"), sep="\t", index=False)
print("factors kept", len(out))
print(out.head(8).to_string(index=False))
if len(out) > 1:
    print("second-highest OR", round(float(out.OR.iloc[1]), 3))
