#!/usr/bin/env python
"""Focused v46 reanalysis of deposited functional flags; no resource rebuild.

Primary: unique-ID, maximum-cardinality minimum-distance 1:1 matching, without
replacement, jointly on log expression, TPM-scale tau and log genomic span.
Outcomes never enter matching. Exact discordant-pair inference. Spline logistic
regression on the common-support cohort and legacy-tau matching are sensitivities.
Run with the existing Jupyter environment. All outputs are explicitly v46-labelled.
"""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import warnings

import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.sparse.csgraph import min_weight_full_bipartite_matching
from scipy.spatial import cKDTree
import statsmodels.api as sm
from patsy import dmatrix

ROOT = Path(__file__).resolve().parents[1]
CLASSES = ['divergent', 'antisense', 'intronic', 'sense_overlapping', 'intergenic']
COMPARISONS = [('intronic_vs_divergent', 'intronic', 'divergent'),
               ('intronic_vs_antisense', 'intronic', 'antisense'),
               ('intronic_vs_intergenic', 'intronic', 'intergenic'),
               ('div_vs_inter', 'divergent', 'intergenic')]
COVS = ['log2_mean_tpm1', 'tau_tpm', 'log10_genomic_span']
LEGACY_COVS = ['log2_mean_tpm1', 'tau_legacy', 'log10_genomic_span']
PRIMARY_TIERS = ['evl3_any', 'ld3_cancer', 'rd4exp_cancer']
TIERS = dict(evl3_any=('evl3_entry', 'curated function records'),
             ld3_cancer=('ld3_cancer_rows', 'curated cancer association'),
             rd4exp_cancer=('rd4exp_cancer_rows', 'experimental cancer association'),
             ld3_any=('ld3_rows', 'curated disease association'),
             rd4exp_any=('rd4exp_rows', 'experimental disease association'),
             l2c_any=('l2c_rows', 'curated cancer association'),
             go_iea=('go_iea', 'electronic GO annotation'),
             go_manual=('go_manual', 'non-IEA GO annotation, not uniformly direct experiment'))
CALIPER = 0.2


def save(df, out, name):
    df.to_csv(out / name, sep='\t', index=False, float_format='%.12g')


def bh(df):
    df = df.copy()
    df['q_all'] = np.nan
    ok = np.isfinite(df.p)
    if ok.any():
        df.loc[ok, 'q_all'] = stats.false_discovery_control(df.loc[ok, 'p'])
    df['q_primary'] = np.nan
    ok &= df.tier.isin(PRIMARY_TIERS)
    if ok.any():
        df.loc[ok, 'q_primary'] = stats.false_discovery_control(df.loc[ok, 'p'])
    return df


def expression_covariates(root, out, refresh=False):
    """Stream ONLY local downloaded Xena rows, which are log2(TPM+0.001).

    Module 13b erroneously applied another log2(x+1) to that source, producing
    NaNs for source x<-1 and discarding low expression. The derived NPZ cannot
    recover those values. Read existing gzip, no download and no broad rerun.
    Retain GTEx tissues with >=20 samples, invert per sample then average tissue
    TPM. Equal tissue weights define expression and specificity. Source rounding
    can produce tiny negatives at zero; clip recovered TPM at zero.
    """
    dest = out / 'corrected_gtex_covariates_v46.tsv'
    if dest.exists() and not refresh:
        return pd.read_csv(dest, sep='\t')
    td = root / 'data/tissue_disease'
    genes = pd.read_csv(td / 'toil_genes.tsv', sep='\t', index_col=0)
    samples = pd.read_csv(td / 'toil_samples.tsv', sep='\t')
    assert samples['sample'].is_unique
    gtex = samples[(samples.cohort == 'GTEx') & samples.tissue.notna()]
    groups = [(t, g) for t, g in gtex.groupby('tissue', sort=True) if len(g) >= 20]
    allcols = np.concatenate([g.index.to_numpy() for _, g in groups])
    sizes = np.array([len(g) for _, g in groups])
    offsets = np.r_[0, np.cumsum(sizes)[:-1]]
    wanted = set(genes.index[genes.cls.isin(CLASSES)])
    rows, seen = [], set()
    negatives = 0
    minimum, maximum = np.inf, -np.inf
    with gzip.open(td / 'toil_tpm.gz', 'rt') as handle:
        header = handle.readline().rstrip('\n').split('\t')
        assert header[1:] == samples['sample'].tolist(), 'sample order mismatch'
        for line in handle:
            gid = line.split('\t', 1)[0].split('.')[0]
            if gid not in wanted:
                continue
            assert gid not in seen
            seen.add(gid)
            x = np.fromstring(line.split('\t', 1)[1], sep='\t')[allcols]
            assert np.isfinite(x).all(), f'nonfinite raw source at {gid}'
            negatives += int((x < 0).sum())
            minimum, maximum = min(minimum, x.min()), max(maximum, x.max())
            tpm = np.maximum(np.exp2(x) - 0.001, 0)
            t = np.add.reduceat(tpm, offsets) / sizes
            mx, mean = t.max(), t.mean()
            rows.append(dict(gid=gid, mean_tpm=mean, max_tissue_mean_tpm=mx,
                             log2_mean_tpm1=np.log2(mean + 1),
                             tau_tpm=np.sum(1-t/mx)/(len(t)-1) if mx >= 1 else np.nan))
            if len(rows) % 3000 == 0:
                print(f'Extracted {len(rows)} local GTEx lncRNA rows', flush=True)
    assert seen == wanted, (len(seen), len(wanted))
    result = pd.DataFrame(rows)
    old_tau = pd.read_csv(root / 'results/tissue_disease/tables/gtex_gene_tau.tsv',
                          sep='\t', index_col=0)
    assert old_tau.index.is_unique
    result['tau_legacy'] = result.gid.map(old_tau.tau_gtex)
    save(result, out, dest.name)
    save(pd.DataFrame([dict(tissue=t, n_samples=len(g)) for t, g in groups]),
         out, 'corrected_gtex_tissues_v46.tsv')
    audit = dict(n_lnc_matrix=len(rows), n_tissues=len(groups), n_samples=int(sizes.sum()),
                 nonfinite_source_cells=0, n_lnc_missing_any_tissue=0,
                 n_source_negative_cells=negatives, source_min=minimum, source_max=maximum,
                 source_encoding='Xena Toil log2(TPM+0.001); inverted as max(2**x-0.001,0)',
                 source_encoding_evidence='local zero-expression floor -9.9658 approximates log2(0.001)',
                 cache_error='13b applies log2(x+1) to already logged Xena values; x<-1 becomes NaN',
                 expression='log2(1 + mean across tissue arithmetic mean TPM)',
                 tau='sum(1 - tissue_mean_TPM / max_tissue_mean_TPM)/(n_tissues-1)',
                 eligibility='max tissue arithmetic mean TPM >= 1',
                 legacy_tau='historical distorted tau retained solely to quantify sensitivity')
    (out / 'corrected_gtex_audit_v46.json').write_text(json.dumps(audit, indent=2)+'\n')
    return result


def prepare(d, expression):
    d = d.copy()
    assert d.gene_id.is_unique and d.cls.isin(CLASSES).all()
    d['gid'] = d.gene_id.str.split('.').str[0]
    assert d.gid.is_unique and expression.gid.is_unique
    d = d.merge(expression, on='gid', how='left', validate='one_to_one')
    # Historical gene_length is end-start. It is genomic span, NOT spliced length.
    d['genomic_span_bp'] = d.gene_length
    d['log10_genomic_span'] = np.log10(d.genomic_span_bp.where(d.genomic_span_bp > 0))
    for tier, (column, _) in TIERS.items():
        d[tier] = (d[column] > 0).astype(int)
    return d.sort_values('gene_id').reset_index(drop=True)


def support_and_match(d, ca, cb, covs):
    """Outcome-blind common support + 3D and propensity-logit calipers.

    Trim to intersection of observed covariate ranges, then intersection of
    propensity-logit ranges. Propensity uses linear main effects of all three
    standardized covariates solely as an additional support/caliper criterion.
    Candidate pairs must differ by <=0.2 original pooled within-class SD in EACH
    covariate and <=0.2 pooled within-class SD in propensity logit. A global sparse
    assignment maximizes pair count then minimizes Euclidean standardized distance.
    Each A has a private dummy of cost greater than the total possible real-edge
    cost, so unmatched rows cannot reduce the maximum real matching cardinality.
    """
    raw = d[d.cls.isin([ca, cb])].copy()
    valid = np.isfinite(raw[covs]).all(axis=1)
    raw['stage'] = np.where(valid, 'complete_case', 'missing_covariate')
    eligible = raw.loc[valid].copy()
    a0, b0 = eligible[eligible.cls == ca], eligible[eligible.cls == cb]
    lower = np.maximum(a0[covs].min().to_numpy(), b0[covs].min().to_numpy())
    upper = np.minimum(a0[covs].max().to_numpy(), b0[covs].max().to_numpy())
    center = eligible[covs].mean().to_numpy()
    scale = np.sqrt((a0[covs].var(ddof=1).to_numpy() + b0[covs].var(ddof=1).to_numpy()) / 2)
    assert np.all(scale > 0)
    z = (eligible[covs].to_numpy() - center) / scale
    y = (eligible.cls == ca).to_numpy().astype(int)
    ps = sm.GLM(y, sm.add_constant(z), family=sm.families.Binomial()).fit()
    eligible['ps_logit'] = ps.predict(sm.add_constant(z), which='linear')
    in_box = ((eligible[covs] >= lower) & (eligible[covs] <= upper)).all(axis=1)
    box = eligible[in_box]
    logit_lower = max(box.loc[box.cls == ca, 'ps_logit'].min(), box.loc[box.cls == cb, 'ps_logit'].min())
    logit_upper = min(box.loc[box.cls == ca, 'ps_logit'].max(), box.loc[box.cls == cb, 'ps_logit'].max())
    in_ps = eligible.ps_logit.between(logit_lower, logit_upper)
    common = eligible[in_box & in_ps].copy()
    raw.loc[eligible.index, 'stage'] = 'outside_covariate_support'
    raw.loc[eligible.index[in_box], 'stage'] = 'outside_propensity_support'
    raw.loc[common.index, 'stage'] = 'unmatched_common_support'
    a = common[common.cls == ca].copy()
    b = common[common.cls == cb].copy()
    za = (a[covs].to_numpy() - center) / scale
    zb = (b[covs].to_numpy() - center) / scale
    ps_scale = np.sqrt((a0.index.to_series().map(eligible.ps_logit).var() +
                        b0.index.to_series().map(eligible.ps_logit).var()) / 2)
    ps_caliper = CALIPER * ps_scale
    tree = cKDTree(zb)
    candidates = tree.query_ball_point(za, r=CALIPER, p=np.inf)
    ii, jj, distances = [], [], []
    ap, bp = a.ps_logit.to_numpy(), b.ps_logit.to_numpy()
    for i, js in enumerate(candidates):
        js = np.array(sorted(js), dtype=int)
        js = js[np.abs(ap[i] - bp[js]) <= ps_caliper]
        if len(js):
            ii.extend([i] * len(js))
            jj.extend(js.tolist())
            distances.extend(np.linalg.norm(za[i] - zb[js], axis=1).tolist())
    penalty = (len(a) + 1) * (np.sqrt(len(covs)) * CALIPER + 1)
    # Sparse zero edges are absent; epsilon preserves exact equal-covariate edges.
    cost = sparse.coo_matrix((np.r_[np.array(distances) + 1e-12, np.full(len(a), penalty)],
                              (np.r_[ii, np.arange(len(a))],
                               np.r_[jj, len(b) + np.arange(len(a))])),
                             shape=(len(a), len(b) + len(a))).tocsr()
    ai, bi = min_weight_full_bipartite_matching(cost)
    real = bi < len(b)
    ai, bi = ai[real], bi[real]
    ma, mb = a.iloc[ai], b.iloc[bi]
    assert ma.gene_id.is_unique and mb.gene_id.is_unique
    raw.loc[ma.index.union(mb.index), 'stage'] = 'matched'
    pairs = pd.DataFrame(dict(gene_id_A=ma.gene_id.to_numpy(), gene_id_B=mb.gene_id.to_numpy(),
                              cls_A=ca, cls_B=cb,
                              distance=np.linalg.norm(za[ai] - zb[bi], axis=1),
                              ps_logit_A=ap[ai], ps_logit_B=bp[bi]))
    for j, cov in enumerate(covs):
        pairs[cov + '_A'] = ma[cov].to_numpy()
        pairs[cov + '_B'] = mb[cov].to_numpy()
        assert np.all(np.abs(za[ai, j] - zb[bi, j]) <= CALIPER + 1e-10)
    assert np.all(np.abs(ap[ai] - bp[bi]) <= ps_caliper + 1e-10)
    balance = []
    for stage, xa, xb in [('complete_case', a0, b0),
                           ('common_support', a, b), ('matched', ma, mb)]:
        for j, cov in enumerate(covs):
            va, vb = xa[cov], xb[cov]
            balance.append(dict(stage=stage, covariate=cov, n_A=len(xa), n_B=len(xb),
                                mean_A=va.mean(), mean_B=vb.mean(),
                                median_A=va.median(), median_B=vb.median(),
                                sd_A=va.std(), sd_B=vb.std(),
                                pooled_sd_reference=scale[j], SMD=(va.mean()-vb.mean())/scale[j],
                                variance_ratio=va.var()/vb.var(),
                                ks_distance=stats.ks_2samp(va, vb).statistic))
    audit = dict(n_total_A=int((raw.cls == ca).sum()), n_total_B=int((raw.cls == cb).sum()),
                 n_complete_A=len(a0), n_complete_B=len(b0), n_common_A=len(a), n_common_B=len(b),
                 n_pairs=len(pairs), reused_A=0, reused_B=0, candidate_edges=len(ii),
                 ps_logit_caliper=ps_caliper,
                 max_abs_SMD_matched=max(abs(r['SMD']) for r in balance if r['stage'] == 'matched'))
    support = [dict(covariate=cov, lower=lower[j], upper=upper[j], pooled_sd=scale[j],
                    absolute_pair_caliper=CALIPER*scale[j]) for j, cov in enumerate(covs)]
    support.append(dict(covariate='ps_logit', lower=logit_lower, upper=logit_upper,
                        pooled_sd=ps_scale, absolute_pair_caliper=ps_caliper))
    return pairs, pd.DataFrame(balance), raw[['gene_id', 'cls', 'stage']], audit, common, support


def paired_estimate(a, b):
    a, b = np.asarray(a, dtype=int), np.asarray(b, dtype=int)
    n10 = int(((a == 1) & (b == 0)).sum())
    n01 = int(((a == 0) & (b == 1)).sum())
    discordant = n10 + n01
    if discordant:
        test = stats.binomtest(n10, discordant, p=0.5, alternative='two-sided')
        ci = test.proportion_ci(confidence_level=0.95, method='exact')
        lo = ci.low / (1 - ci.low)
        hi = ci.high / (1 - ci.high) if ci.high < 1 else np.inf
        odds = n10/n01 if n01 else np.inf
        p = test.pvalue
    else:
        odds, lo, hi, p = np.nan, 0., np.inf, 1.
    return dict(n_pairs=len(a), n_A_positive=int(a.sum()), n_B_positive=int(b.sum()),
                frac_A=a.mean(), frac_B=b.mean(), n10=n10, n01=n01,
                n11=int(((a == 1) & (b == 1)).sum()),
                n00=int(((a == 0) & (b == 0)).sum()),
                OR=odds, lo=lo, hi=hi, p=p,
                method='exact discordant-pair conditional OR / two-sided McNemar binomial')


def regression(common, ca, covs, tier):
    result = dict(n_A=int((common.cls == ca).sum()), n_B=int((common.cls != ca).sum()),
                  n_events=int(common[tier].sum()), OR=np.nan, lo=np.nan, hi=np.nan,
                  p=np.nan, converged=False, method='binomial GLM, cubic B-splines df=4 per covariate, HC0 sandwich')
    # Sparse evidence channels do not support a 14-parameter adjusted model.
    if min(common[tier].sum(), (1-common[tier]).sum()) < 20:
        return dict(result, status='not_fitted_less_than_20_events_or_nonevents')
    formula = '1 + ' + ' + '.join(f'bs({c}, df=4, degree=3, include_intercept=False)' for c in covs)
    x = dmatrix(formula, common, return_type='dataframe')
    x.insert(1, 'class_A', (common.cls == ca).astype(int))
    try:
        with warnings.catch_warnings(record=True) as caught:
            fit = sm.GLM(common[tier], x, family=sm.families.Binomial()).fit(cov_type='HC0', maxiter=100)
        beta, se = fit.params['class_A'], fit.bse['class_A']
        result.update(OR=np.exp(beta), lo=np.exp(beta-1.96*se), hi=np.exp(beta+1.96*se),
                      p=fit.pvalues['class_A'], converged=bool(fit.converged),
                      status='; '.join(str(w.message) for w in caught) or 'ok')
    except (np.linalg.LinAlgError, ValueError) as exc:
        result['status'] = str(exc)
    return result


def cancer_heterogeneity(d):
    rows = []
    for source, entry, cancer in [('EVLncRNAs3', 'evl3_entry', 'evl3_cancer_rows'),
                                  ('LncRNADisease3', 'ld3_rows', 'ld3_cancer_rows'),
                                  ('RNADisease4', 'rd4exp_rows', 'rd4exp_cancer_rows')]:
        sub = d[d[entry] > 0]
        for cls in CLASSES:
            a = int(((sub.cls == cls) & (sub[cancer] > 0)).sum())
            b = int((sub.cls == cls).sum()) - a
            c = int(((sub.cls != cls) & (sub[cancer] > 0)).sum())
            e = int((sub.cls != cls).sum()) - c
            table = [[a,b],[c,e]]
            odds, p = stats.fisher_exact(table)
            cond = stats.contingency.odds_ratio(table, kind='conditional')
            ci = cond.confidence_interval()
            rows.append(dict(source=source, cls=cls, n_annotated=a+b,
                             n_any_cancer=a, n_no_cancer=b, cancer_share=a/(a+b),
                             OR=odds, conditional_OR=cond.statistic, lo=ci.low, hi=ci.high, p=p))
    result = pd.DataFrame(rows)
    result['q'] = stats.false_discovery_control(result.p)
    return result


def run(d=None, root=ROOT, out=None, refresh_expression=False):
    root = Path(root)
    out = Path(out) if out else root / 'results/func_annot'
    out.mkdir(parents=True, exist_ok=True)
    if d is None:
        d = pd.read_csv(out / 'lnc_functional_annotation.tsv', sep='\t')
    expression = expression_covariates(root, out, refresh_expression)
    data = prepare(d, expression)
    save(data, out, 'corrected_analysis_population_v46.tsv')
    all_estimates, all_regression, all_pairs, balances, attrition, ids, supports = [], [], [], [], [], [], []
    for analysis, covs in [('primary_TPM_tau', COVS), ('sensitivity_legacy_tau', LEGACY_COVS)]:
        estimates, regressions = [], []
        for comparison, ca, cb in COMPARISONS:
            print(f'{analysis} {comparison}', flush=True)
            pairs, bal, membership, audit, common, support = support_and_match(data, ca, cb, covs)
            pairs.insert(0, 'pair_id', [f'{analysis}:{comparison}:{i+1:05d}' for i in range(len(pairs))])
            for frame in [pairs, bal, membership]:
                frame.insert(0, 'comparison', comparison)
                frame.insert(0, 'analysis', analysis)
            index = data.set_index('gene_id')
            for tier in TIERS:
                ya = index.loc[pairs.gene_id_A, tier].to_numpy()
                yb = index.loc[pairs.gene_id_B, tier].to_numpy()
                pairs[tier+'_A'], pairs[tier+'_B'] = ya, yb
                estimates.append(dict(analysis=analysis, comparison=comparison,
                                      covariate='joint_log_expression_tau_genomic_span', tier=tier,
                                      evidence=TIERS[tier][1], **paired_estimate(ya, yb)))
                if analysis == 'primary_TPM_tau':
                    regressions.append(dict(analysis=analysis, comparison=comparison, tier=tier,
                                            **regression(common, ca, covs, tier)))
            attrition.append(dict(analysis=analysis, comparison=comparison, **audit))
            supports.extend(dict(analysis=analysis, comparison=comparison, **r) for r in support)
            all_pairs.append(pairs)
            balances.append(bal)
            ids.append(membership)
        all_estimates.append(bh(pd.DataFrame(estimates)))
        if regressions:
            all_regression.append(bh(pd.DataFrame(regressions)))
    estimates = pd.concat(all_estimates, ignore_index=True)
    primary = estimates[estimates.analysis == 'primary_TPM_tau'].copy()
    save(estimates, out, 'corrected_matched_all_analyses_v46.tsv')
    save(primary, out, 'corrected_matched_sensitivity_v46.tsv')
    save(primary[primary.tier.isin(PRIMARY_TIERS)], out, 'corrected_SF5C_primary_v46.tsv')
    save(pd.concat(all_regression, ignore_index=True), out, 'corrected_regression_sensitivity_v46.tsv')
    save(pd.concat(all_pairs, ignore_index=True), out, 'corrected_matched_pairs_v46.tsv')
    save(pd.concat(balances, ignore_index=True), out, 'corrected_covariate_balance_v46.tsv')
    save(pd.DataFrame(attrition), out, 'corrected_attrition_v46.tsv')
    membership = pd.concat(ids, ignore_index=True)
    save(membership, out, 'corrected_membership_v46.tsv')
    flow = membership.groupby(['analysis', 'comparison', 'cls', 'stage']).size().rename('n').reset_index()
    save(flow, out, 'corrected_population_flow_v46.tsv')
    populations = []
    for cls, sub in data.groupby('cls'):
        populations.append(dict(cls=cls, n_total=len(sub),
                                n_in_local_matrix=int(sub.log2_mean_tpm1.notna().sum()),
                                n_TPM_tau=int(sub.tau_tpm.notna().sum()),
                                n_legacy_tau=int(sub.tau_legacy.notna().sum()),
                                n_below_1_TPM=int((sub.log2_mean_tpm1.notna() & sub.tau_tpm.isna()).sum())))
    save(pd.DataFrame(populations), out, 'corrected_population_by_class_v46.tsv')
    save(pd.DataFrame(supports), out, 'corrected_common_support_v46.tsv')
    cancer = cancer_heterogeneity(data)
    save(cancer, out, 'corrected_cancer_heterogeneity_v46.tsv')
    # Tier coverage retains the distinction between annotation and molecular function.
    coverage = []
    for tier, (_, evidence) in TIERS.items():
        for cls, sub in data.groupby('cls'):
            coverage.append(dict(tier=tier, evidence=evidence, cls=cls, n_total=len(sub),
                                 n_annotated=int(sub[tier].sum()), fraction=sub[tier].mean(),
                                 n_with_TPM_tau=int(sub.tau_tpm.notna().sum()),
                                 n_with_legacy_tau=int(sub.tau_legacy.notna().sum())))
    save(pd.DataFrame(coverage), out, 'corrected_evidence_coverage_v46.tsv')
    manifest = dict(primary='primary_TPM_tau', caliper_per_covariate_pooled_SD=CALIPER,
                    propensity_logit_caliper_pooled_SD=CALIPER,
                    matching='maximum cardinality then minimum standardized Euclidean distance; unique IDs, no replacement within comparison',
                    primary_tests='12 paired tests (four comparisons x three historically plotted evidence channels)',
                    q_primary='BH across those 12 tests separately per analysis',
                    q_all='BH across all 32 tests separately per analysis; regression is a separate sensitivity family',
                    legacy_outputs='Unmodified historical files are superseded for adjusted inference. Do not plot tau_gtex rows as corrected results.',
                    SF5C='corrected_SF5C_primary_v46.tsv; schema retained, covariate label joint_log_expression_tau_genomic_span; axes/legend must change before use',
                    software=dict(numpy=np.__version__, pandas=pd.__version__, scipy=__import__('scipy').__version__,
                                  statsmodels=sm.__version__), inputs=[])
    for path in [root/'scripts/91b_func_annotation_corrected.py', out/'lnc_functional_annotation.tsv',
                 root/'data/tissue_disease/toil_genes.tsv', root/'data/tissue_disease/toil_samples.tsv',
                 root/'data/tissue_disease/toil_tpm.gz',
                 root/'results/tissue_disease/tables/gtex_gene_tau.tsv']:
        item = dict(path=str(path), bytes=path.stat().st_size, mtime_ns=path.stat().st_mtime_ns)
        if path.stat().st_size < 10_000_000:
            item['sha256'] = hashlib.sha256(path.read_bytes()).hexdigest()
        manifest['inputs'].append(item)
    (out/'corrected_analysis_manifest_v46.json').write_text(json.dumps(manifest, indent=2)+'\n')
    print(primary[primary.tier.isin(PRIMARY_TIERS)].to_string(index=False), flush=True)
    return primary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--refresh-expression', action='store_true')
    args = parser.parse_args()
    run(root=args.root, out=args.out, refresh_expression=args.refresh_expression)
