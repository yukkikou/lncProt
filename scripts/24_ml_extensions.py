#!/usr/bin/env python
"""24_ml_extensions.py — three ML analyses that reinforce the birth-class model.

A. Class intrinsic learnability: predict birth class from promoter-intrinsic
   features ONLY (sequence, TE, chromatin, conservation — no coordinates,
   no activity) with gradient boosting, stratified 5-fold CV.
B. Interpretable LTR-promoter sequence classifier: 6-mer logistic regression
   (LTR-derived vs other lnc promoters), CV AUROC, top discriminative words.
C. Transferable LTR-derepression score: fixed-gene-set per-sample score,
   trained nowhere; dose-response in CGGA (grade/IDH) and validated in
   TCGA LGG/GBM.
Outputs -> results/ml/*.tsv + figures/sub/Fig10_ml.{pdf,png}
"""
import os
import sys
import gzip

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import (f1_score, confusion_matrix, roc_auc_score,
                             roc_curve)
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
from sklearn.metrics import balanced_accuracy_score, cohen_kappa_score, \
    precision_recall_fscore_support
import hashlib
import json

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pylib.progress import step, safe_write_path, df_to_md, WORKDIR

RES = os.path.join(WORKDIR, "results")
ROOT = WORKDIR
OUT = os.path.join(RES, "ml")
TD = os.path.join(WORKDIR, "data", "tissue_disease")
CLASSES = ["divergent", "antisense", "intronic", "sense_overlapping",
           "intergenic"]
SEED = 42
# Fixed published schema. Never select features using held-out distributions.
FEATURES_A = ["gc", "cpg_oe", "cpg_density", "TATA", "Inr", "CCAAT",
              "GCbox", "cpg_island", "prom_class", "te_cov", "te_frac_LTR",
              "te_frac_LINE", "te_frac_SINE", "te_frac_DNA", "tss_in_te",
              "tss_in_ltr", "phast_mean", "prom_like", "enh_like"]


def classifier_a():
    """Fresh preprocessing/estimator pair for each training fold."""
    return make_pipeline(
        SimpleImputer(strategy="median", keep_empty_features=True),
        HistGradientBoostingClassifier(max_depth=6, learning_rate=0.08,
                                       max_iter=400, random_state=SEED))


def fold_audit(model, raw, tr, te, fold, groups=None):
    """Verify fitted medians and retained schema against training rows only."""
    imputer = model.named_steps["simpleimputer"]
    expected = raw.iloc[tr].median().fillna(0).to_numpy()
    np.testing.assert_allclose(imputer.statistics_, expected, rtol=0, atol=0)
    assert list(imputer.feature_names_in_) == FEATURES_A
    assert imputer.transform(raw.iloc[te]).shape == (len(te), len(FEATURES_A))
    assert not np.intersect1d(tr, te).size
    if groups is not None:
        assert not set(groups[tr]) & set(groups[te])
    return [dict(fold=fold, feature=c, train_median=float(expected[j]),
                 train_missing=int(raw.iloc[tr][c].isna().sum()),
                 test_missing=int(raw.iloc[te][c].isna().sum()),
                 n_train=len(tr), n_test=len(te), train_only_fit_verified=True,
                 test_chromosomes="|".join(sorted(set(groups[te])))
                 if groups is not None else "")
            for j, c in enumerate(FEATURES_A)]


def write_audit(raw, y, yhat, splits, audit, prefix, prob=None, groups=None):
    """Store OOF row provenance, fold-local fill values, and missingness."""
    folds = np.zeros(len(y), dtype=int)
    seen = np.zeros(len(y), dtype=int)
    for k, (tr, te) in enumerate(splits, 1):
        folds[te] = k
        seen[te] += 1
    assert np.all(seen == 1)
    rows = pd.DataFrame(dict(gene_id=raw.index, row_position=np.arange(len(y)),
                             fold=folds, cls=y, prediction=yhat))
    if groups is not None:
        rows["chrom"] = groups
    if prob is not None:
        for j, c in enumerate(CLASSES):
            rows["prob_" + c] = prob[:, j]
        np.testing.assert_allclose(prob.sum(axis=1), 1)
    rows.to_csv(safe_write_path(prefix + "_oof.tsv"), sep="\t", index=False)
    pd.DataFrame(audit).to_csv(safe_write_path(prefix + "_preprocessing.tsv"),
                              sep="\t", index=False)
    pd.DataFrame(dict(feature=FEATURES_A, missing=raw.isna().sum().values,
                      dtype=raw.dtypes.astype(str).values)).to_csv(
        safe_write_path(prefix + "_missingness.tsv"), sep="\t", index=False)
    manifest = dict(n_loci=len(y), features=FEATURES_A, seed=SEED,
                    split="GroupKFold(5), chromosome" if groups is not None
                    else "StratifiedKFold(5, shuffle=True, random_state=42)",
                    preprocessing="fixed 19 columns; train-fold median imputation",
                    oof_once_per_locus=True,
                    row_order_sha256=hashlib.sha256(
                        "\n".join(raw.index.astype(str)).encode()).hexdigest(),
                    fold_assignment_sha256=hashlib.sha256(
                        folds.astype("<i8").tobytes()).hexdigest())
    with open(safe_write_path(prefix + "_provenance.json"), "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")


# ---------------------------------------------------------------- feature A --
def build_feature_table():
    m = pd.read_csv(os.path.join(RES, "gene_master_table.tsv"), sep="\t",
                    index_col=0, low_memory=False)
    parts = [m[["cls", "group"]]]
    for f, cols in [("seq_features.tsv", ["gc", "cpg_oe", "cpg_density",
                                          "TATA", "Inr", "CCAAT", "GCbox",
                                          "cpg_island", "prom_class"]),
                    ("te_promoter_stats.tsv", ["te_cov", "te_frac_LTR",
                                               "te_frac_LINE", "te_frac_SINE",
                                               "te_frac_DNA", "tss_in_te",
                                               "tss_in_ltr"]),
                    ("conservation.tsv", ["phast_mean"])]:
        d = pd.read_csv(os.path.join(RES, f), sep="\t", index_col=0,
                        low_memory=False)
        parts.append(d[[c for c in cols if c in d.columns]])
    ch = pd.read_csv(os.path.join(RES, "chromhmm_states.tsv"), sep="\t",
                     index_col=0, low_memory=False)
    prom_like = ch.eq("TssA").mean(axis=1).rename("prom_like")
    enh_like = ch.isin(["EnhG", "Enh"]).mean(axis=1).rename("enh_like")
    parts.append(pd.concat([prom_like, enh_like], axis=1))
    X = pd.concat(parts, axis=1)
    X["prom_class"] = X["prom_class"].map({"HCP": 2, "ICP": 1, "LCP": 0})
    return X


def task_a(st):
    X = build_feature_table()
    sub = X[X.cls.isin(CLASSES)].copy()
    feats = FEATURES_A
    Xs = sub[feats]
    assert Xs.index.is_unique
    y = sub.cls.values
    skf = StratifiedKFold(5, shuffle=True, random_state=SEED)
    splits = list(skf.split(Xs, y))
    yhat = np.empty(len(y), dtype=object)
    prob = np.zeros((len(y), len(CLASSES)))
    audit = []
    first_model = None
    for fold, (tr, te) in enumerate(splits, 1):
        clf = classifier_a()
        clf.fit(Xs.iloc[tr], y[tr])
        audit.extend(fold_audit(clf, Xs, tr, te, fold))
        yhat[te] = clf.predict(Xs.iloc[te])
        # Estimator classes are alphabetical, unlike the display class order.
        order = [list(clf.classes_).index(c) for c in CLASSES]
        prob[te] = clf.predict_proba(Xs.iloc[te])[:, order]
        if fold == 1:
            first_model = clf
        st.note(f"A fold {fold}: train={len(tr)} test={len(te)}; "
                "training-only median fit verified")
    write_audit(Xs, y, yhat, splits, audit, os.path.join(OUT, "A"), prob=prob)
    p, r, f, n = precision_recall_fscore_support(
        y, yhat, labels=CLASSES, zero_division=0)
    majority = sub.cls.mode().iloc[0]
    baseline = np.full(len(y), majority, dtype=object)
    bp, br, bf, _ = precision_recall_fscore_support(
        y, baseline, labels=CLASSES, zero_division=0)
    pd.DataFrame(dict(class_=CLASSES, precision=p, recall=r, f1=f, support=n,
                      baseline_precision=bp, baseline_recall=br,
                      baseline_f1=bf)).rename(columns={"class_": "class"}).to_csv(
        safe_write_path(os.path.join(OUT, "A_per_class.tsv")),
        sep="\t", index=False)
    metrics = dict(top1_accuracy=float((y == yhat).mean()),
                   macro_f1=f1_score(y, yhat, average="macro"),
                   balanced_accuracy=balanced_accuracy_score(y, yhat),
                   cohens_kappa=cohen_kappa_score(y, yhat), n_loci=len(y),
                   n_features=len(feats), folds=len(splits))
    pd.DataFrame([dict(metric=k, value=v) for k, v in metrics.items()]).to_csv(
        safe_write_path(os.path.join(OUT, "A_v46_metrics.tsv")),
        sep="\t", index=False)
    macro = f1_score(y, yhat, average="macro")
    acc = float((y == yhat).mean())
    cm = confusion_matrix(y, yhat, labels=CLASSES)
    pd.DataFrame(cm, index=CLASSES, columns=CLASSES).to_csv(safe_write_path(
        os.path.join(OUT, "A_confusion.tsv")), sep="\t")
    # Single held-out-fold permutation importance, reusing that fold's model.
    tr, te = splits[0]
    clf = first_model
    base = f1_score(y[te], clf.predict(Xs.iloc[te]), average="macro")
    imps = []
    # Seeded generator so the permutation importances are reproducible across
    # reruns; the unseeded global RNG made the table drift between sessions.
    rng = np.random.default_rng(SEED)
    for c in feats:
        Xp = Xs.iloc[te].copy()
        Xp[c] = rng.permutation(Xp[c].values)
        imps.append(dict(feature=c, delta_f1=base - f1_score(
            y[te], clf.predict(Xp), average="macro")))
    imp = pd.DataFrame(imps).sort_values("delta_f1", ascending=False)
    imp.to_csv(safe_write_path(os.path.join(OUT, "A_feature_importance.tsv")),
               sep="\t", index=False)
    st.note(f"A: macro-F1={macro:.3f} acc={acc:.3f} (5-fold CV, n={len(y)}); "
            f"top features: " + ", ".join(f"{r.feature}({r.delta_f1:+.3f})"
                                          for r in imp.head(5).itertuples()))
    return dict(y=y, yhat=yhat, prob=prob, cm=cm, macro=macro, acc=acc,
                imp=imp, classes=CLASSES)


# ---------------------------------------------------------------- kmer ---- B --
def kmer_table(fa_path, k=6):
    comp = str.maketrans("ACGTN", "TGCAN")
    rows, names = [], []
    name = None
    buf = []
    seqs = {}
    with open(fa_path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    alpha = [a + b + c + d + e + f for a in "ACGT" for b in "ACGT"
             for c in "ACGT" for d in "ACGT" for e in "ACGT" for f in "ACGT"]
    aidx = {a: i for i, a in enumerate(alpha)}
    M = np.zeros((len(seqs), len(alpha)), dtype=np.float32)
    for i, (g, s) in enumerate(seqs.items()):
        s = s.upper()
        for j in range(len(s) - k + 1):
            w = s[j:j + k]
            if w in aidx:
                M[i, aidx[w]] += 1
        M[i] /= max(M[i].sum(), 1)
    names = list(seqs.keys())
    return M, alpha, names


def task_b(st):
    meta = pd.read_csv(os.path.join(RES, "gene_master_table.tsv"), sep="\t",
                       index_col=0, low_memory=False)
    te = pd.read_csv(os.path.join(RES, "te_promoter_stats.tsv"), sep="\t",
                     index_col=0, low_memory=False)
    lnc = meta[meta.group == "lnc"].index
    ltr_pos = set(te[(te.index.isin(lnc)) & (te.tss_in_ltr == 1)].index)
    ltr_neg = set(te[(te.index.isin(lnc)) & (te.tss_in_ltr != 1)].index)
    keep = list(ltr_pos) + list(np.random.default_rng(SEED).choice(
        sorted(ltr_neg), size=min(len(ltr_neg), 4 * len(ltr_pos)),
        replace=False))
    keepset = set(keep)
    fa_in = os.path.join(RES, "promoters_feat.fa")
    # filter fasta to keep set on the fly
    tmp = safe_write_path(os.path.join(OUT, "ltr_set.fa"))
    with open(fa_in) as fh, open(tmp, "w") as out:
        write = False
        for line in fh:
            if line.startswith(">"):
                write = line[1:].strip() in keepset
            if write:
                out.write(line)
    M, alpha, names = kmer_table(tmp)
    y = np.array([1 if n in ltr_pos else 0 for n in names])
    skf = StratifiedKFold(5, shuffle=True, random_state=SEED)
    lr = LogisticRegression(max_iter=2000, C=1.0, penalty="l2")
    sc = StandardScaler()
    probs = np.zeros(len(y))
    for tr, te_ in skf.split(M, y):
        Xtr = sc.fit_transform(M[tr])
        lr.fit(Xtr, y[tr])
        probs[te_] = lr.predict_proba(sc.transform(M[te_]))[:, 1]
    auc = roc_auc_score(y, probs)
    fpr, tpr, _ = roc_curve(y, probs)
    # --- masked twin: same keep set, same folds; replace annotated LTR bases with N
    bed = pd.read_csv("/media/share/resource/reference/homo_sapiens/GRCh38/annotation/hg38.nrph.TE.anno.sorted.bed",
                      sep="\t", header=None,
                      names=["chrom", "s", "e", "did", "sub", "strand",
                             "subclass", "cls"],
                      usecols=[0, 1, 2, 7],
                      dtype={"chrom": str, "s": np.int64, "e": np.int64,
                             "sub": str, "cls": str})
    ltriv = bed[bed.cls == "LTR"]
    from collections import defaultdict
    iv = {c: np.sort(g[["s", "e"]].values, axis=0)
          for c, g in ltriv.groupby("chrom")}
    meta2 = meta.loc[names]
    def mask_seq(n, s):
        g = meta2.loc[n]
        tss = int(g.tss)
        if g.strand == "+":
            gs, ge = tss - 500, tss + 200
            rev = False
        else:
            gs, ge = tss - 200, tss + 500
            rev = True
        A = iv.get(g.chrom)
        mk = np.zeros(ge - gs, dtype=bool)
        if A is not None:
            j = np.searchsorted(A[:, 1], gs)
            k = j
            while k < len(A) and A[k, 0] < ge:
                a = max(A[k, 0], gs); b = min(A[k, 1], ge)
                if b > a:
                    mk[a - gs:b - gs] = True
                k += 1
        sm = mk[::-1] if rev else mk
        return "".join("N" if sm[i] else ch for i, ch in enumerate(s.upper()))
    seqs = {}
    name = None
    with open(tmp) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].strip()
            else:
                seqs[name] = line.strip()
    masked = {n: mask_seq(n, s) for n, s in seqs.items()}
    # rebuild kmer matrix from masked sequences via the same counting function
    import tempfile
    tmpf = tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False)
    for n, s in masked.items():
        tmpf.write(f">{n}\n{s}\n")
    tmpf.close()
    Mm, alpham, namesm = kmer_table(tmpf.name)
    assert namesm == names
    probsm = np.zeros(len(y))
    for tr, te_ in skf.split(Mm, y):
        Xtr = sc.fit_transform(Mm[tr])
        lr.fit(Xtr, y[tr])
        probsm[te_] = lr.predict_proba(sc.transform(Mm[te_]))[:, 1]
    aucm = roc_auc_score(y, probsm)
    os.unlink(tmpf.name)
    pd.DataFrame({"model": ["unmasked", "LTR_masked"],
                  "auroc": [auc, aucm]}).to_csv(
        os.path.join(ROOT, "results", "review_p1", "P1_3_kmer_masking.tsv"),
        sep="\t", index=False)
    # top discriminative 6-mers (fit on all, standardised)
    Xa = sc.fit_transform(M)
    lr.fit(Xa, y)
    top = pd.DataFrame({"kmer": alpha, "coef": lr.coef_[0]}
                       ).sort_values("coef", ascending=False)
    top.to_csv(safe_write_path(os.path.join(OUT, "B_top_kmers.tsv")),
               sep="\t", index=False)
    st.note(f"B: sequence-only 6-mer AUROC={auc:.3f} masked={aucm:.3f} "
            f"(n_pos={int(y.sum())}, n={len(y)}); top words: " +
            ", ".join(top.kmer.head(6)))
    return dict(fpr=fpr, tpr=tpr, auc=auc, auc_masked=aucm, top=top, y=y, probs=probs)


# ---------------------------------------------------------------- score --- C --
def task_c(st):
    # Explicit isolated paths prevent accidental consumption/replacement of
    # historical shared expression caches and C score tables.
    c_input = os.environ.get("LNCPROT_SCORE_INPUT")
    c_output = os.environ.get("LNCPROT_SCORE_OUTPUT")
    isolated = os.path.realpath(os.path.join(RES, "expression_v46")) + os.sep
    if not c_input or not c_output:
        raise ValueError("C requires LNCPROT_SCORE_INPUT and LNCPROT_SCORE_OUTPUT "
                         "within results/expression_v46")
    c_input, c_output = map(os.path.realpath, (c_input, c_output))
    if not all(p.startswith(isolated) for p in (c_input, c_output)):
        raise ValueError("C input/output must be inside results/expression_v46")
    genes = pd.read_csv(os.path.join(c_input, "toil_genes.tsv"), sep="\t",
                        index_col=0)
    cache = os.path.join(c_input, "toil_class_expr.npz")
    with np.load(cache) as z:
        d = z["M"]
    samp = pd.read_csv(os.path.join(c_input, "toil_samples.tsv"), sep="\t")
    assert d.shape == (len(genes), len(samp))
    assert genes.index.is_unique and samp["sample"].is_unique
    if not np.isfinite(d).all() or (d < 0).any():
        raise ValueError("LTR score requires finite nonnegative log2(TPM+1) cache")
    lnc = genes.cls.isin(CLASSES).values
    ltr = (genes.tss_in_ltr == 1).fillna(False).values & lnc
    oth = lnc & ~ltr
    assert ltr.any() and oth.any()
    # Use float64 accumulation for stable means over the fixed gene sets.
    score = d[ltr].mean(axis=0, dtype=np.float64) - d[oth].mean(
        axis=0, dtype=np.float64)
    sc_df = pd.DataFrame({"sample": samp["sample"].values, "score": score,
                          "cancer": samp.cancer.values,
                          "condition": samp.condition.values})
    sc_df = sc_df[sc_df.cancer.isin(["TCGA-LGG", "TCGA-GBM"]) &
                  sc_df.condition.isin(["tumor", "normal"])].copy()
    assert np.isfinite(sc_df.score).all()
    sc_df.to_csv(safe_write_path(os.path.join(c_output, "C_ltr_score_samples.tsv")),
                 sep="\t", index=False)
    # Include all observed groups, including five GBM normals. Preserve an
    # explicit zero-count LGG-normal row in the audit table, not a plotted value.
    rows = []
    count_rows = []
    for can in ["TCGA-LGG", "TCGA-GBM"]:
        for cond in ["tumor", "normal"]:
            v = sc_df[(sc_df.cancer == can) &
                      (sc_df.condition == cond)]["score"]
            row = dict(cohort=can, condition=cond, n=len(v),
                       mean_score=float(v.mean()), sd=float(v.std()))
            count_rows.append(row)
            if len(v):
                rows.append(row)
    t = pd.DataFrame(rows)
    for filename in ["C_ltr_score_tcga.tsv", "C_ltr_score_tcga_tumour_normal.tsv"]:
        t.to_csv(safe_write_path(os.path.join(c_output, filename)),
                 sep="\t", index=False)
    pd.DataFrame(count_rows).to_csv(safe_write_path(os.path.join(
        c_output, "C_ltr_score_group_audit.tsv")), sep="\t", index=False)
    def file_hash(path):
        digest = hashlib.sha256()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(8 * 1024 * 1024), b""):
                digest.update(chunk)
        return digest.hexdigest()
    provenance = dict(
        expression_scale="log2(TPM+1), corrected from Xena log2(TPM+0.001)",
        formula="mean_log2TPMplus1_LTR_lnc_minus_mean_log2TPMplus1_other_lnc",
        n_ltr_genes=int(ltr.sum()), n_other_lnc_genes=int(oth.sum()),
        matrix_shape=list(d.shape), n_tcga_glioma_samples=len(sc_df),
        slurm_job_id=os.environ.get("SLURM_JOB_ID"),
        input_sha256={os.path.basename(p): file_hash(p) for p in [cache,
            os.path.join(c_input, "toil_genes.tsv"),
            os.path.join(c_input, "toil_samples.tsv")]},
        input_directory=c_input, output_directory=c_output,
        missing_value_policy="reject nonfinite input; no zero-filling",
        small_groups="retain all observed groups; absent groups in group audit only")
    with open(safe_write_path(os.path.join(c_output, "C_ltr_score_provenance.json")),
              "w") as fh:
        json.dump(provenance, fh, indent=2)
        fh.write("\n")
    st.note("C: " + "; ".join(f"{r.cohort} {r.condition}: {r.mean_score:+.3f}"
                              f" (n={r.n})" for r in t.itertuples()))
    return t


# ---------------------------------------------------------------- figure ----
def panel(ax, letter, y=1.15):
    """Panel letter above the axes, matching 16_submission_figures.

    Panel a carries a two-line title, so its letter sits higher.
    """
    ax.text(-0.02, y, letter, transform=ax.transAxes, fontsize=9,
            fontweight="bold", va="top", ha="right")


def fig10(A, B, C):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # Match the other submission figures. Arial is absent here, so register the
    # metric-compatible Liberation Sans instead of falling back to DejaVu.
    from matplotlib import font_manager as _fm
    for _p in ("/usr/share/fonts/liberation-sans/LiberationSans-Regular.ttf",
               "/usr/share/fonts/liberation-sans/LiberationSans-Bold.ttf"):
        if os.path.exists(_p):
            _fm.fontManager.addfont(_p)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans",
                            "DejaVu Sans"],
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Liberation Sans",
        "mathtext.it": "Liberation Sans:italic",
        "mathtext.bf": "Liberation Sans:bold",
        "mathtext.cal": "Liberation Sans",
        "mathtext.sf": "Liberation Sans",
    })
    mpl = plt.rcParams
    # Three panels with long y labels need the taller canvas and a wide gutter,
    # otherwise panel c's axis label runs through panel b.
    fig, axes = plt.subplots(1, 3, figsize=(180 / 25.4, 66 / 25.4),
                             gridspec_kw={"wspace": 0.62})
    ax = axes[0]
    cm = A["cm"].astype(float)
    cmn = cm / cm.sum(axis=1, keepdims=True)
    im = ax.imshow(cmn, cmap="Blues", vmin=0, vmax=1)
    # display names, so the axis reads the same as in every other figure
    lab = {"divergent": "Divergent", "antisense": "Antisense",
           "intronic": "Intronic", "sense_overlapping": "Sense-overlap",
           "intergenic": "Intergenic"}
    names = [lab.get(c, c) for c in A["classes"]]
    ax.set_xticks(range(5)); ax.set_xticklabels(names, rotation=40,
                                                ha="right", fontsize=6)
    ax.set_yticks(range(5)); ax.set_yticklabels(names, fontsize=6)
    for i in range(5):
        for j in range(5):
            ax.text(j, i, f"{cmn[i, j]:.2f}", ha="center", va="center",
                    fontsize=5.5,
                    color="white" if cmn[i, j] > 0.5 else "black")
    ax.set_title(f"Birth class from promoter features\n"
                 f"5-fold CV macro-F1 = {A['macro']:.2f}", fontsize=7, pad=6)
    panel(ax, "a", y=1.30)
    ax = axes[1]
    ax.plot(B["fpr"], B["tpr"], color="#0072B2", lw=1.4,
            label=f"6-mer logistic, AUROC = {B['auc']:.2f}")
    ax.plot([0, 1], [0, 1], "--", color="#999", lw=0.8)
    ax.set_xlabel("false positive rate"); ax.set_ylabel("true positive rate")
    ax.set_title("LTR-derived promoter from sequence", fontsize=7, pad=6)
    panel(ax, "b")
    ax.legend(fontsize=6)
    ax = axes[2]
    x = np.arange(len(C))
    cols = ["#E69F00" if c == "tumor" else "#0072B2" for c in C.condition]
    ax.bar(x, C.mean_score, yerr=C.sd / np.sqrt(C.n), color=cols,
           capsize=2)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r.cohort.replace('TCGA-', '')}\n{r.condition}"
                        for r in C.itertuples()], fontsize=6)
    ax.set_ylabel("LTR score (Δ vs other lncRNA)")
    ax.set_title("Fixed-set LTR score in TCGA glioma", fontsize=7, pad=6)
    panel(ax, "c")
    fig.tight_layout()
    fig.savefig(os.path.join(WORKDIR, "figures", "sub", "Fig10_ml.pdf"),
                bbox_inches="tight")
    fig.savefig(os.path.join(WORKDIR, "figures", "sub", "Fig10_ml.png"),
                dpi=600, bbox_inches="tight")
    print("saved Fig10_ml")


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", nargs="?", choices=["A", "C", "all"], default="all",
                        help="A classifier or C fixed-expression score, without figures")
    args = parser.parse_args()
    if args.mode in ["A", "C"]:
        with step(f"24_ml_{args.mode}_v46") as st:
            os.makedirs(OUT, exist_ok=True)
            (task_a if args.mode == "A" else task_c)(st)
        return
    with step("24_ml_extensions") as st:
        os.makedirs(OUT, exist_ok=True)
        A = task_a(st)
        B = task_b(st)
        C = task_c(st)
        fig10(A, B, C)
        st.summary_md("results/ml/step_summaries/24_ml.md", "24 ML extensions",
                      f"- A birth-class CV macro-F1 {A['macro']:.3f}\n"
                      f"- B LTR sequence AUROC {B['auc']:.3f}\n"
                      "- C TCGA glioma score table\n\n## Top features\n\n"
                      + df_to_md(A["imp"].head(12), ".3f"))


if __name__ == "__main__":
    main()
