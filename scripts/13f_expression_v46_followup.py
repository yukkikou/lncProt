#!/usr/bin/env python
"""Isolated Fig5D tau matching and descriptive expression followups for v46.

Requires corrected 13c, 13d and 13e outputs under LNCPROT_EXPRESSION_RESULTS.
Writes only that dedicated tree. Does not rerun unrelated developmental analysis.
"""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
REVISION = Path(os.environ['LNCPROT_EXPRESSION_RESULTS'])
assert REVISION == ROOT / 'results/expression_v46', 'dedicated v46 root required'
TABLES = REVISION / 'tables'
CLASSES = ['divergent','antisense','intronic','sense_overlapping','intergenic']


def match(target, pool, caliper=0.1):
    """Full candidate search, unique nearest available PCG within log10 caliper.

    Deterministic greedy low-to-high expression order. Controls can recur across
    classes, but never within a class. Retain IDs and avoid pooled inference that
    treats repeated control IDs from different classes as independent.
    """
    values = pool.logexpr.to_numpy()
    order = np.argsort(values, kind='stable')
    sorted_values = values[order]
    used = set()
    rows = []
    for _, gene in target.sort_values(['logexpr','gene_id']).iterrows():
        lo, hi = np.searchsorted(sorted_values, [gene.logexpr-caliper,gene.logexpr+caliper], side='left')
        # Include upper-bound ties.
        hi = np.searchsorted(sorted_values, gene.logexpr+caliper, side='right')
        candidates = [j for j in order[lo:hi] if j not in used]
        if not candidates:
            continue
        best = min(candidates, key=lambda j:(abs(values[j]-gene.logexpr),pool.iloc[j].gene_id))
        used.add(best)
        pcg = pool.iloc[best]
        rows.append(dict(cls=gene.cls, gene_id_lnc=gene.gene_id, gene_id_pcg=pcg.gene_id,
                         tau_lnc=gene.tau_gtex, tau_pcg=pcg.tau_gtex,
                         logexpr_lnc=gene.logexpr, logexpr_pcg=pcg.logexpr,
                         absolute_log10_expression_difference=abs(gene.logexpr-pcg.logexpr)))
    return pd.DataFrame(rows)


def main():
    g = pd.read_csv(TABLES/'gtex_gene_tau.tsv',sep='\t',index_col=0).rename_axis('gene_id').reset_index()
    g = g.dropna(subset=['tau_gtex','max_tissue_mean'])
    g = g[g.max_tissue_mean>=1].copy()
    g['logexpr'] = np.log10(g.max_tissue_mean)
    pcg = g[g.cls=='PCG'].sort_values('gene_id').reset_index(drop=True)
    pairs, summaries = [], []
    for cls in CLASSES:
        target = g[g.cls==cls]
        p = match(target,pcg)
        assert p.gene_id_lnc.is_unique and p.gene_id_pcg.is_unique
        assert p.absolute_log10_expression_difference.max()<=0.1+1e-12
        diff = p.tau_lnc-p.tau_pcg
        test = stats.wilcoxon(diff,alternative='two-sided',zero_method='wilcox',method='approx')
        rng = np.random.default_rng(46013)
        boots = [np.median(rng.choice(diff.to_numpy(),size=len(diff),replace=True)) for _ in range(2000)]
        lo,hi = np.percentile(boots,[2.5,97.5])
        summaries.append(dict(cls=cls,n_lnc=len(target),n_matched=len(p),
                              tau_lnc_median=p.tau_lnc.median(),tau_pcg_matched=p.tau_pcg.median(),
                              tau_pcg_all=pcg.tau_gtex.median(),median_diff_matched=diff.median(),
                              median_diff_ci_lo=lo,median_diff_ci_hi=hi,p=test.pvalue,
                              expr_lnc_median=p.logexpr_lnc.median(),expr_pcg_median=p.logexpr_pcg.median(),
                              max_expression_distance=p.absolute_log10_expression_difference.max(),
                              control_reuse_within_class=0))
        pairs.append(p)
    summary=pd.DataFrame(summaries)
    summary['q']=stats.false_discovery_control(summary.p)
    summary.to_csv(TABLES/'tau_expression_matched.tsv',sep='\t',index=False)
    pd.concat(pairs,ignore_index=True).to_csv(TABLES/'tau_matched_pairs.tsv',sep='\t',index=False)
    coding=pcg.copy()
    coding['bin']=pd.qcut(coding.logexpr,10,labels=False,duplicates='drop')
    coding.groupby('bin').agg(n=('tau_gtex','size'),expr_med=('logexpr','median'),tau_med=('tau_gtex','median')).reset_index().to_csv(TABLES/'tau_by_expression_bin.tsv',sep='\t',index=False)
    # Descriptive pan-cancer summary. Bootstrap CI is NOT a calibrated null test.
    lt=pd.read_csv(TABLES/'tcga_ltr_derepression.tsv',sep='\t')
    rng=np.random.default_rng(46013)
    means=[rng.choice(lt['diff'],size=len(lt),replace=True).mean() for _ in range(10000)]
    lo,hi=np.percentile(means,[2.5,97.5])
    final=REVISION/'final_gaps';final.mkdir(exist_ok=True)
    pd.DataFrame([dict(mean_diff=lt['diff'].mean(),ci_lo=lo,ci_hi=hi,n_cancers=len(lt),
                       method='descriptive bootstrap of cohort mean, 10000 resamples; unmatched non-LTR comparator')]).to_csv(final/'pancancer_ltr_derepression.tsv',sep='\t',index=False)
    print(summary.to_string(index=False),flush=True)


if __name__=='__main__':
    main()
