#!/usr/bin/env python
"""Validate isolated v46 fixed-expression score, without training or shared writes."""
from pathlib import Path
import hashlib
import json
import os

import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("LNCPROT_DIR", os.environ.get("WORKDIR", Path(__file__).resolve().parents[1])))
DATA = ROOT / "results/expression_v46/data"
OUT = ROOT / "results/expression_v46/ml"
CLASSES = ["divergent", "antisense", "intronic", "sense_overlapping", "intergenic"]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    genes = pd.read_csv(DATA / "toil_genes.tsv", sep="\t", index_col=0)
    samples = pd.read_csv(DATA / "toil_samples.tsv", sep="\t")
    scores = pd.read_csv(OUT / "C_ltr_score_samples.tsv", sep="\t")
    provenance = json.loads((OUT / "C_ltr_score_provenance.json").read_text())
    upstream = json.loads((DATA / "cache_validation_v46.json").read_text())
    transform = json.loads((DATA / "expression_transform_v46.json").read_text())
    assert upstream["n_nonfinite"] == 0 and upstream["gene_sample_alignment_preserved"]
    assert upstream["original_cache_checksums_unchanged"]
    assert transform["cache_scale"] == "log2(TPM+1)"
    for filename, expected in provenance["input_sha256"].items():
        assert sha(DATA / filename) == expected
    selected = samples.cancer.isin(["TCGA-LGG", "TCGA-GBM"]) & \
        samples.condition.isin(["tumor", "normal"])
    sample_columns = np.flatnonzero(selected.to_numpy())
    expected_samples = samples.loc[selected, ["sample", "cancer", "condition"]]
    pd.testing.assert_frame_equal(scores[["sample", "cancer", "condition"]],
                                  expected_samples.reset_index(drop=True))
    assert scores["sample"].is_unique and np.isfinite(scores.score).all()
    lnc = genes.cls.isin(CLASSES).to_numpy()
    ltr = genes.tss_in_ltr.eq(1).to_numpy() & lnc
    other = lnc & ~ltr
    assert int(ltr.sum()) == provenance["n_ltr_genes"]
    assert int(other.sum()) == provenance["n_other_lnc_genes"]
    with np.load(DATA / "toil_class_expr.npz") as archive:
        matrix = archive["M"]
    assert matrix.shape == (len(genes), len(samples)) == (48275, 19131)
    # Independently reconstruct each published score using per-sample sums
    # rather than the mode-C vectorized row means.
    expected = np.array([
        matrix[ltr, j].sum(dtype=np.float64) / ltr.sum() -
        matrix[other, j].sum(dtype=np.float64) / other.sum()
        for j in sample_columns])
    np.testing.assert_allclose(scores.score, expected, rtol=0, atol=1e-12)
    max_error = float(np.max(np.abs(scores.score.to_numpy() - expected)))
    summary = pd.read_csv(OUT / "C_ltr_score_tcga.tsv", sep="\t")
    twin = pd.read_csv(OUT / "C_ltr_score_tcga_tumour_normal.tsv", sep="\t")
    pd.testing.assert_frame_equal(summary, twin)
    audit = pd.read_csv(OUT / "C_ltr_score_group_audit.tsv", sep="\t")
    distribution = []
    for can in ["TCGA-LGG", "TCGA-GBM"]:
        for cond in ["tumor", "normal"]:
            v = scores.loc[scores.cancer.eq(can) & scores.condition.eq(cond), "score"]
            row = audit.loc[audit.cohort.eq(can) & audit.condition.eq(cond)].iloc[0]
            assert int(row.n) == len(v)
            if len(v):
                np.testing.assert_allclose([row.mean_score, row.sd],
                                           [v.mean(), v.std()], atol=1e-12)
            else:
                assert pd.isna(row.mean_score) and pd.isna(row.sd)
            distribution.append(dict(cohort=can, condition=cond, n=len(v),
                                     mean_score=v.mean(), sd=v.std(),
                                     median=v.median(), minimum=v.min(), maximum=v.max()))
    assert audit.n.astype(int).tolist() == [509, 0, 153, 5]
    distributions = pd.DataFrame(distribution)
    distributions.to_csv(OUT / "C_ltr_score_distribution_audit.tsv", sep="\t", index=False)
    # Shared historical outputs remain exactly at the pre-extension snapshot.
    backup = ROOT / "backup/revision_v46_20261130_222608/ml_expression_score_20261201"
    old_hashes = json.loads((backup / "sha256.json").read_text())
    original_preserved = {}
    for filename, expected_hash in old_hashes.items():
        if filename.startswith("results/ml/C_"):
            original_preserved[filename] = sha(ROOT / filename) == expected_hash
    assert all(original_preserved.values())
    prior = pd.read_csv(backup / "results/ml/C_ltr_score_samples.tsv", sep="\t")
    # Historical per-sample table also held 27 recurrent/other samples, which
    # Fig6C already excluded using this same tumour/normal condition filter.
    historical_other_samples = int((~prior.condition.isin(["tumor", "normal"])).sum())
    prior = prior[prior.condition.isin(["tumor", "normal"])].copy()
    assert set(prior["sample"]) == set(scores["sample"])
    compare = scores.merge(prior, on=["sample", "cancer", "condition"],
                           suffixes=("_v46", "_historical"), validate="one_to_one")
    assert len(compare) == len(scores)
    compare.to_csv(OUT / "C_ltr_score_historical_comparison.tsv", sep="\t", index=False)
    old_mean = compare.groupby(["cancer", "condition"])["score_historical"].mean()
    report = dict(
        validated=True, formula_max_abs_error=max_error, score_rows=len(scores),
        n_ltr_genes=int(ltr.sum()), n_other_lnc_genes=int(other.sum()),
        matrix_shape=list(matrix.shape), output_input_hashes_verified=True,
        sample_alignment_verified=True, small_normal_group_retained=True,
        empty_LGG_normal_group_explicit=True, cohort_summary_aliases_identical=True,
        shared_historical_scores_preserved=original_preserved,
        upstream_cache_shared_checksums_unchanged=upstream["original_cache_checksums_unchanged"],
        expression_scale=transform["cache_scale"],
        score_min=float(scores.score.min()), score_max=float(scores.score.max()),
        upstream_job_id=upstream["slurm_job_id"], score_job_id=provenance["slurm_job_id"],
        validation_job_id=os.environ.get("SLURM_JOB_ID"),
        historical_means={"|".join(k): float(v) for k, v in old_mean.items()},
        historical_other_samples_excluded_from_fig6C=historical_other_samples,
        source_sha256={"24_ml_extensions.py": sha(ROOT / "scripts/24_ml_extensions.py"),
                       "ml_expression_score_validation.py": sha(Path(__file__))})
    (OUT / "C_ltr_score_validation.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS: isolated expression scale, input hashes, 667 aligned samples, formula, "
          "counts, cohort aliases, five normals retained, no LGG normals, old outputs unchanged")
    print(distributions.to_string(index=False))
    print(f"gene sets: LTR={ltr.sum()}, other lnc={other.sum()}; max abs score error={max_error:.3g}")


if __name__ == "__main__":
    main()
