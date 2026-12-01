"""Prepare DepMap 24Q4 HNSCC CRISPR gene-effect, dependency-probability, and RNA-seq expression matrices."""
import re

import numpy as np
import pandas as pd

D = 'data/depmap/'
m = pd.read_csv(D + 'Model.csv', index_col=0)


def load(fn):
    x = pd.read_csv(D + fn, index_col=0)
    x.columns = [c.split(' (')[0] for c in x.columns]
    return x


hdr = pd.read_csv(D + 'CRISPRGeneEffect.csv', nrows=0).columns[1:]
id2sym = {re.search('\\((\\d+)\\)', c).group(1): c.split(' (')[0] for c in hdr}
pd.Series(id2sym).to_csv('data/depmap/entrez2symbol.csv', header=['symbol'])
ge = load('CRISPRGeneEffect.csv')
gd = load('CRISPRGeneDependency.csv')
ge = ge.loc[:, ~ge.columns.duplicated()]
gd = gd.loc[:, ~gd.columns.duplicated()]
print('CRISPR', ge.shape)
mm = m.loc[m.index.intersection(ge.index)]
sq = mm.OncotreeSubtype.fillna('').str.contains('Squamous')
hn = mm[(mm.OncotreeLineage == 'Head and Neck') & sq]
print('HNSCC lines with CRISPR', len(hn))
print(hn.OncotreeSubtype.value_counts())
summ = pd.DataFrame(
    {
        'frac_dep_all': (ge < -0.5).mean(),
        'mean_all': ge.mean(),
        'frac_prob_all': (gd > 0.5).mean(),
        'frac_dep_hn': (ge.loc[hn.index] < -0.5).mean(),
        'frac_prob_hn': (gd.loc[hn.index] > 0.5).mean(),
        'med_hn': ge.loc[hn.index].median(),
        'min_hn': ge.loc[hn.index].min(),
        'frac_dep_nonhn': (ge.drop(hn.index) < -0.5).mean(),
        'med_nonhn': ge.drop(hn.index).median(),
    },
)
ce = set(pd.read_csv(D + 'CRISPRInferredCommonEssentials.csv').iloc[:, 0].str.split(' ').str[0])
ace = set(pd.read_csv(D + 'AchillesCommonEssentialControls.csv').iloc[:, 0].str.split(' ').str[0])
ne = set(pd.read_csv(D + 'AchillesNonessentialControls.csv').iloc[:, 0].str.split(' ').str[0])
summ['common_essential'] = summ.index.isin(ce)
summ['ctrl_essential'] = summ.index.isin(ace)
summ['ctrl_nonessential'] = summ.index.isin(ne)
ex = load('OmicsExpressionProteinCodingGenesTPMLogp1.csv')
ex = ex.loc[:, ~ex.columns.duplicated()]
exh = ex.loc[ex.index.intersection(hn.index)]
summ['expr_med_hn'] = exh.median().reindex(summ.index)
summ.to_parquet('data/depmap/gene_summary.parquet')
ge.loc[hn.index].T.to_parquet('data/depmap/hn_gene_effect.parquet')
gd.loc[hn.index].T.to_parquet('data/depmap/hn_gene_prob.parquet')
exh.T.to_parquet('data/depmap/hn_expr.parquet')
hn.to_csv('data/depmap/hn_models.csv')

print(summ.describe().round(3).T[['mean', '50%']])
print('common essentials', len(ce), 'expressed>5TPM', (summ.expr_med_hn > np.log2(6)).sum())
