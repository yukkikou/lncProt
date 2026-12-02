#!/usr/bin/env python
"""Recompute only unique-partner enrichment, retaining the original BH families.

Inputs are derived GENCODE locus annotation and the original CGC/ONGene gene
lists. Each distinct coding gene contributes exactly once to the contingency
universe. No COSMIC noncoding variants or local-null analyses are rerun.
"""
from pathlib import Path
import importlib.util
import sys
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, false_discovery_control

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from pylib.progress import step, safe_write_path
OUT = ROOT / 'results' / 'revision_checks'


def load_module(filename):
    spec = importlib.util.spec_from_file_location(filename.split('.')[0], ROOT / 'scripts' / filename)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def calculate(pcg, partner_ids, column):
    ids = pd.Index(partner_ids.dropna().astype(str).unique())
    assert ids.isin(pcg.index).all(), 'Partner not present in coding-gene universe'
    part = pcg.loc[ids]
    a = int(part[column].sum()); b = len(part) - a
    c = int(pcg[column].sum()) - a; d = len(pcg) - len(part) - c
    assert min(a, b, c, d) >= 0
    assert a+b+c+d == len(pcg)
    odds, p = fisher_exact([[a,b],[c,d]])
    se = np.sqrt(sum(1 / n for n in (a,b,c,d)))
    return dict(n_partner=len(part), n_positive=a, background_n=len(pcg),
                background_positive=int(pcg[column].sum()), OR=odds,
                lo=np.exp(np.log(odds)-1.96*se), hi=np.exp(np.log(odds)+1.96*se), p=p)


def main():
    with step('92_revision_partner_enrichment') as st:
        m = pd.read_csv(ROOT/'results/gene_master_table.tsv', sep='\t', index_col=0, low_memory=False)
        m = m.dropna(subset=['tss']).copy()
        m['base'] = m.index.astype(str).str.split('.').str[0]
        pcg = m[m.group.eq('pcg')].copy()
        div = m[m.cls.eq('divergent')].partner_pcg
        cg = load_module('75_cosmic_genome_layer.py')
        cgc = cg.load_cgc()
        for col, subset in [('cgc',cgc),('cgc_onc',cgc[cgc.is_onc]),('cgc_tsg',cgc[cgc.is_tsg])]:
            pcg[col] = pcg.gene_name.astype(str).isin(set(subset.GENE_SYMBOL)) | pcg.base.isin(set(subset.ens.dropna()))
        table_path = ROOT/'results/cosmic/promoter_mutation_tests.tsv'
        tests = pd.read_csv(table_path,sep='\t')
        rows=[]
        for col,lab in [('cgc','CGC'),('cgc_onc','oncogene'),('cgc_tsg','tumour suppressor')]:
            r=calculate(pcg,div,col)
            ix=tests.family.eq('CGC partner') & tests.subset.eq(lab)
            assert ix.sum()==1
            tests.loc[ix,'statistic']=r['OR']; tests.loc[ix,'pval']=r['p']; tests.loc[ix,'n']=r['n_partner']
            tests.loc[ix,'note']=f"{r['n_positive']} of {r['n_partner']} unique partners, background {r['background_positive']/r['background_n']:.2%}"
            rows.append(dict(source='CGC',target=lab,**r))
        tests['fdr']=false_discovery_control(tests.pval.to_numpy())
        tests.to_csv(safe_write_path(str(table_path)),sep='\t',index=False)
        tests[tests.family.str.startswith('CGC')].to_csv(safe_write_path(str(ROOT/'results/cosmic/cgc_class_tests.tsv')),sep='\t',index=False)
        for r in rows:
            r['q_original_family']=float(tests.loc[tests.family.eq('CGC partner') & tests.subset.eq(r['target']),'fdr'].iloc[0])
        on=load_module('73_oncogene_proximity.py')
        og=pd.read_csv(on.ONGENE,sep='\t',low_memory=False)
        pcg['is_onc']=pcg.base.isin(set(og.Links.map(on.ensembl_id).dropna()))
        r=calculate(pcg,div,'is_onc')
        op=ROOT/'results/cancer_bridge/oncogene_proximity_tests.tsv'
        ot=pd.read_csv(op,sep='\t');ix=ot.test.eq('divergent partner');assert ix.sum()==1
        ot.loc[ix,'statistic']=r['OR'];ot.loc[ix,'pval']=r['p'];ot.loc[ix,'n']=r['n_partner']
        ot.loc[ix,'note']=f"{r['n_positive']} of {r['n_partner']} unique partners, background {r['background_positive']/r['background_n']:.2%}"
        ot['fdr']=false_discovery_control(ot.pval.to_numpy())
        ot.to_csv(safe_write_path(str(op)),sep='\t',index=False)
        rows.append(dict(source='ONGene',target='oncogene',**r,q_original_family=float(ot.loc[ix,'fdr'].iloc[0])))
        result=pd.DataFrame(rows)
        result.to_csv(safe_write_path(str(OUT/'unique_partner_enrichment_v46.tsv')),sep='\t',index=False)
        assert len(pcg)==20065 and len(div.dropna())==2692
        assert result.n_partner.eq(2642).all()
        st.note(result.to_string(index=False))

if __name__=='__main__':
    main()
