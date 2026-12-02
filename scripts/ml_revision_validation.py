#!/usr/bin/env python
"""Narrow v46 ML validation and split provenance, without sequence/TCGA training."""
import hashlib
import importlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from sklearn.impute import SimpleImputer
from sklearn.metrics import (accuracy_score, balanced_accuracy_score,
                             cohen_kappa_score, confusion_matrix, f1_score,
                             precision_recall_fscore_support)
from sklearn.model_selection import GroupKFold, StratifiedKFold

ml = importlib.import_module("24_ml_extensions")
chrom = importlib.import_module("81_ml_chrom_holdout")
ROOT = Path(ml.ROOT)
OUT = ROOT / "results/ml"
BACKUP = ROOT / "backup/revision_v46_20261130_222608/ml_preprocessing_20261130"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    raw = ml.build_feature_table()
    sub = raw[raw.cls.isin(ml.CLASSES)]
    x = sub[ml.FEATURES_A]
    y = sub.cls.to_numpy()
    csub = chrom.build().loc[sub.index]
    pd.testing.assert_frame_equal(x, csub[ml.FEATURES_A])
    assert len(x) == 19258 and x.shape[1] == 19 and x.index.is_unique
    checks = []
    for name, prefix, splits in [
        ("main", OUT / "A", list(StratifiedKFold(
            5, shuffle=True, random_state=42).split(x, y))),
        ("chromosome", ROOT / "results/revision_checks/E_ml_chrom_holdout",
         list(GroupKFold(5).split(x, y, csub.chrom.astype(str))))]:
        oof = pd.read_csv(str(prefix) + "_oof.tsv", sep="\t")
        audit = pd.read_csv(str(prefix) + "_preprocessing.tsv", sep="\t")
        assert oof.gene_id.tolist() == x.index.tolist()
        assert oof.cls.tolist() == y.tolist()
        expected_folds = np.zeros(len(x), int)
        for fold, (tr, te) in enumerate(splits, 1):
            expected_folds[te] = fold
            a = audit[audit.fold == fold].set_index("feature").loc[ml.FEATURES_A]
            # Stored fitted medians must equal raw training-only medians.
            np.testing.assert_allclose(a.train_median, x.iloc[tr].median(),
                                       rtol=1e-14, atol=1e-14)
            assert a.train_missing.tolist() == x.iloc[tr].isna().sum().tolist()
            assert a.test_missing.tolist() == x.iloc[te].isna().sum().tolist()
            imputer = SimpleImputer(strategy="median", keep_empty_features=True)
            imputer.fit(x.iloc[tr])
            before = imputer.statistics_.copy()
            altered_test = x.iloc[te].copy()
            altered_test.loc[:, "phast_mean"] = 1e9
            imputer.transform(altered_test)
            np.testing.assert_array_equal(before, imputer.statistics_)
            np.testing.assert_allclose(before, a.train_median,
                                       rtol=1e-14, atol=1e-14)
            if name == "chromosome":
                assert not set(csub.chrom.iloc[tr]) & set(csub.chrom.iloc[te])
            checks.append(dict(task=name, fold=fold,
                               original_split_reconstructed=True,
                               train_test_disjoint=True,
                               train_only_medians_verified=True,
                               heldout_perturbation_leaves_fit_unchanged=True,
                               n_train=len(tr), n_test=len(te)))
        np.testing.assert_array_equal(expected_folds, oof.fold)
        cm_path = OUT / "A_confusion.tsv" if name == "main" else Path(
            str(prefix) + "_confusion.tsv")
        np.testing.assert_array_equal(
            pd.read_csv(cm_path, sep="\t", index_col=0),
            confusion_matrix(y, oof.prediction, labels=ml.CLASSES))
        metric_path = OUT / "A_v46_metrics.tsv" if name == "main" else Path(
            str(prefix) + ".tsv")
        metrics = pd.read_csv(metric_path, sep="\t").set_index("metric").value
        for metric, value in dict(
                top1_accuracy=accuracy_score(y, oof.prediction),
                macro_f1=f1_score(y, oof.prediction, average="macro"),
                balanced_accuracy=balanced_accuracy_score(y, oof.prediction),
                cohens_kappa=cohen_kappa_score(y, oof.prediction)).items():
            np.testing.assert_allclose(metrics[metric], value)
        if name == "main":
            probabilities = oof[["prob_" + c for c in ml.CLASSES]].to_numpy()
            np.testing.assert_allclose(probabilities.sum(axis=1), 1)
            assert np.array(ml.CLASSES)[probabilities.argmax(axis=1)].tolist() == \
                oof.prediction.tolist()
            p, r, f, support = precision_recall_fscore_support(
                y, oof.prediction, labels=ml.CLASSES, zero_division=0)
            per = pd.read_csv(OUT / "A_per_class.tsv", sep="\t")
            np.testing.assert_allclose(per[["precision", "recall", "f1"]],
                                       np.array([p, r, f]).T)
            np.testing.assert_array_equal(per.support, support)
            majority = sub.cls.mode().iloc[0]
            base = np.full(len(y), majority)
            correct = (oof.prediction.to_numpy() == y).astype(float)
            rng = np.random.default_rng(42)
            boot = [correct[rng.integers(0, len(y), len(y))].mean()
                    for _ in range(2000)]
            lo, hi = np.percentile(boot, [2.5, 97.5])
            values = dict(n_loci=len(y), n_features=19,
                          top1_accuracy=accuracy_score(y, oof.prediction),
                          balanced_accuracy=balanced_accuracy_score(y, oof.prediction),
                          macro_f1=f1_score(y, oof.prediction, average="macro"),
                          cohens_kappa=cohen_kappa_score(y, oof.prediction),
                          majority_class_frequency=float((y == majority).mean()))
            baselines = dict(top1_accuracy=accuracy_score(y, base),
                             balanced_accuracy=balanced_accuracy_score(y, base),
                             macro_f1=f1_score(y, base, average="macro"),
                             cohens_kappa=0.)
            pd.DataFrame([dict(
                metric=k, value=v, baseline=baselines.get(k, np.nan),
                ci95_low=lo if k == "top1_accuracy" else np.nan,
                ci95_high=hi if k == "top1_accuracy" else np.nan,
                note="v46 OOF; fixed 19 features; training-fold median imputation"
                + ("; paired locus bootstrap B=2000, seed=42; not chromosome CI"
                   if k == "top1_accuracy" else ""))
                for k, v in values.items()]).to_csv(
                    OUT / "A_reporting.tsv", sep="\t", index=False)

    # Training-all-missing columns retain the fixed schema with zero fill.
    toy = pd.DataFrame({"a": [np.nan, np.nan], "b": [1., 3.]})
    imp = SimpleImputer(strategy="median", keep_empty_features=True).fit(toy)
    assert imp.transform(toy).shape == (2, 2)
    np.testing.assert_array_equal(imp.statistics_, [0., 2.])
    pd.DataFrame(checks).to_csv(OUT / "v46_fit_test_checks.tsv", sep="\t", index=False)

    # Reconstruct the module-28 ablation row order and prove all four feature
    # variants use the same outer assignments as the main classifier.
    phy = pd.read_csv(ROOT / "results/phylop/phylop_per_gene.tsv", sep="\t",
                      index_col=0, low_memory=False)
    ablation_rows = raw.join(phy[["phylop_mean", "phylop_max", "phylop_min",
                                  "frac_cons_2", "frac_accel_2"]])
    ablation_rows = ablation_rows[ablation_rows.cls.isin(ml.CLASSES)]
    assert ablation_rows.index.tolist() == sub.index.tolist()
    ablation_folds = np.zeros(len(sub), int)
    for fold, (_, test) in enumerate(StratifiedKFold(
            5, shuffle=True, random_state=42).split(ablation_rows,
                                                    ablation_rows.cls), 1):
        ablation_folds[test] = fold
    main_folds = pd.read_csv(OUT / "A_oof.tsv", sep="\t").fold.to_numpy()
    np.testing.assert_array_equal(ablation_folds, main_folds)
    pd.DataFrame(dict(gene_id=sub.index, fold=ablation_folds)).to_csv(
        OUT / "v46_phyloP_ablation_reconstructed_splits.tsv", sep="\t", index=False)

    # Recover split membership from the existing FASTA row order and source
    # labels. No sequence matrix, fitting, masking, or score analysis is run.
    fasta = OUT / "ltr_set.fa"
    names = [line[1:].strip() for line in fasta.open() if line.startswith(">")]
    assert len(names) == len(set(names))
    te = pd.read_csv(ROOT / "results/te_promoter_stats.tsv", sep="\t", index_col=0,
                     low_memory=False)
    meta = pd.read_csv(ROOT / "results/gene_master_table.tsv", sep="\t", index_col=0,
                       low_memory=False)
    assert meta.loc[names, "group"].eq("lnc").all()
    labels = te.loc[names, "tss_in_ltr"].eq(1).astype(int).to_numpy()
    folds = np.zeros(len(names), int)
    for fold, (_, test) in enumerate(StratifiedKFold(
            5, shuffle=True, random_state=42).split(np.zeros(len(names)), labels), 1):
        folds[test] = fold
    pd.DataFrame(dict(gene_id=names, row_position=np.arange(len(names)),
                      ltr_label=labels, fold=folds)).to_csv(
        OUT / "v46_6mer_reconstructed_splits.tsv", sep="\t", index=False)
    sources = [ROOT / "scripts/24_ml_extensions.py", ROOT / "scripts/81_ml_chrom_holdout.py",
               ROOT / "results/gene_master_table.tsv", ROOT / "results/seq_features.tsv",
               ROOT / "results/te_promoter_stats.tsv", ROOT / "results/conservation.tsv",
               ROOT / "results/chromhmm_states.tsv",
               Path(__file__), ROOT / "scripts/28_evo_exts.py",
               OUT / "model_battery.py", fasta,
               ROOT / "results/review_p1/P1_3_classifier_feature_sets.tsv",
               ROOT / "results/review_p1/P1_3_kmer_lfo.tsv"]
    record = dict(
        python=os.sys.version, sklearn=sklearn.__version__, numpy=np.__version__,
        pandas=pd.__version__, slurm_training_job="328512",
        source_sha256={str(p.relative_to(ROOT)): sha(p) for p in sources},
        main_and_chromosome_split_checks="v46_fit_test_checks.tsv",
        all_missing_schema_check="passed, retained columns and zero fill",
        sixmer=dict(n=len(names), n_positive=int(labels.sum()),
                    split="StratifiedKFold(5, shuffle=True, random_state=42)",
                    row_order="existing results/ml/ltr_set.fa",
                    status="reconstructed from current inputs, historical assignments not archived",
                    masked_twin="same labels and FASTA order, same folds asserted by implementation",
                    scaling="StandardScaler fit only on training rows in both CV loops",
                    chromosome_grouping=False),
        original_phyloP_ablation=dict(
            source="scripts/28_evo_exts.py:mode_a/run_cv", seed=42,
            split="StratifiedKFold(5, shuffle=True, random_state=42)",
            row_order="same feature builder and class filter as main; phyloP left join",
            preprocessing="historical full-dataset coverage filter and median imputation",
            rerun=False),
        feature_set_ablation=dict(
            table="results/review_p1/P1_3_classifier_feature_sets.tsv",
            schema_counts=[17, 4, 21],
            implementation_and_split_provenance="unresolved in bounded inspected locations",
            rerun=False),
        lfo=dict(table="results/review_p1/P1_3_kmer_lfo.tsv",
                 implementation_and_split_provenance="unresolved in bounded inspected locations",
                 exact_train_test_ids="not archived in table; cannot establish held-out negative sampling or scaler scope",
                 rerun=False),
        historical_permutation_null="A_permutation_null.tsv preserved; not recalibrated for corrected pipeline")
    (OUT / "v46_validation_provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    print("PASS: 10 folds, original splits, training-only medians, held-out perturbation, "
          "OOF metrics/probability order, chromosome isolation, 19-column schema")
    print(f"6-mer splits reconstructed without training: n={len(names)}, positives={labels.sum()}")


if __name__ == "__main__":
    main()
