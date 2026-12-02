#!/usr/bin/env python
"""81_ml_chrom_holdout.py — birth-class classifier with chromosome-held-out CV.

The main classifier used random stratified folds. Loci are spatially clustered,
so a random split can place a divergent lncRNA and its partner, or two nearby
loci, on opposite sides of the fold boundary. This module repeats the same
classifier and features with GroupKFold by chromosome and reports the drop.

Outputs
  results/revision_checks/E_ml_chrom_holdout.tsv
  results/revision_checks/E_ml_chrom_per_class.tsv
"""
import os
import sys
import importlib

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.metrics import f1_score, confusion_matrix, cohen_kappa_score, \
    balanced_accuracy_score, precision_recall_fscore_support

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pylib.progress import step, safe_write_path, df_to_md, WORKDIR

RES = os.path.join(WORKDIR, "results")
OUT = os.path.join(RES, "revision_checks")
CLASSES = ["divergent", "antisense", "intronic", "sense_overlapping",
           "intergenic"]
SEED = 42


ml24 = importlib.import_module("24_ml_extensions")


def build():
    m = pd.read_csv(os.path.join(RES, "gene_master_table.tsv"), sep="\t",
                    index_col=0, low_memory=False)
    return ml24.build_feature_table().join(m[["chrom"]])


def main():
    with step("81_ml_chrom_holdout") as st:
        os.makedirs(OUT, exist_ok=True)
        X = build()
        sub = X[X.cls.isin(CLASSES)].copy()
        Xs = sub[ml24.FEATURES_A]
        assert Xs.index.is_unique and sub.chrom.notna().all()
        y = sub.cls.values
        groups = sub.chrom.astype(str).values
        gkf = GroupKFold(n_splits=5)
        splits = list(gkf.split(Xs, y, groups))
        yhat = np.empty(len(y), dtype=object)
        audit = []
        for fold, (tr, te) in enumerate(splits, 1):
            clf = ml24.classifier_a()
            clf.fit(Xs.iloc[tr], y[tr])
            audit.extend(ml24.fold_audit(clf, Xs, tr, te, fold, groups))
            yhat[te] = clf.predict(Xs.iloc[te])
            st.note(f"chromosome fold {fold}: train={len(tr)} test={len(te)}; "
                    "training-only median fit and chromosome isolation verified")
        ml24.write_audit(Xs, y, yhat, splits, audit,
                         os.path.join(OUT, "E_ml_chrom_holdout"), groups=groups)
        pd.DataFrame(confusion_matrix(y, yhat, labels=CLASSES),
                     index=CLASSES, columns=CLASSES).to_csv(safe_write_path(
                         os.path.join(OUT, "E_ml_chrom_holdout_confusion.tsv")),
                         sep="\t")
        acc = float((y == yhat).mean())
        macro = f1_score(y, yhat, average="macro")
        bal = balanced_accuracy_score(y, yhat)
        kappa = cohen_kappa_score(y, yhat)
        rows = [dict(metric="top1_accuracy", value=acc),
                dict(metric="macro_f1", value=macro),
                dict(metric="balanced_accuracy", value=bal),
                dict(metric="cohens_kappa", value=kappa),
                dict(metric="n_loci", value=len(y)),
                dict(metric="folds", value=5)]
        T = pd.DataFrame(rows)
        T.to_csv(safe_write_path(os.path.join(
            OUT, "E_ml_chrom_holdout.tsv")), sep="\t", index=False)
        p, r, f1s, support = precision_recall_fscore_support(
            y, yhat, labels=CLASSES, zero_division=0)
        P = pd.DataFrame(dict(cls=CLASSES, precision=p, recall=r, f1=f1s,
                              support=support))
        P.to_csv(safe_write_path(os.path.join(
            OUT, "E_ml_chrom_per_class.tsv")), sep="\t", index=False)
        st.note("chromosome-held-out: acc={:.3f} macro-F1={:.3f} "
                "balanced={:.3f} kappa={:.3f} n={}".format(
                    acc, macro, bal, kappa, len(y)))
        # Detailed tables and audit files above are the narrow revision record.


if __name__ == "__main__":
    main()
