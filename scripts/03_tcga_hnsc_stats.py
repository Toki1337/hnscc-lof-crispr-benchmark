"""Compute TCGA-HNSC tumor-versus-normal Welch t-tests, BH-FDR q-values, and univariate Cox OS score statistics."""
from scipy import stats
from statsmodels.stats.multitest import multipletests
import numpy as np
import pandas as pd

x = pd.read_csv('data/tcga/HiSeqV2.gz', sep='\t', index_col=0)
t = x.loc[:, [c for c in x.columns if c.endswith('-01')]]
n = x.loc[:, [c for c in x.columns if c.endswith('-11')]]
print(t.shape, n.shape)
tt = stats.ttest_ind(t, n, axis=1, equal_var=False)
res = pd.DataFrame(
    {
        'lfc_TN': t.mean(1) - n.mean(1),
        't_TN': tt.statistic,
        'p_TN': tt.pvalue,
        'mean_T': t.mean(1),
    },
)
s = pd.read_csv('data/tcga/survival.txt', sep='\t', index_col=0)
s = s.loc[s.index.intersection(t.columns)].dropna(subset=['OS', 'OS.time'])
s = s[s['OS.time'] > 0]
T = t[s.index]
time = s['OS.time'].values
ev = s['OS'].values.astype(int)
order = np.argsort(time)
time = time[order]
ev = ev[order]
Z = T.values[:, order]
Z = (Z - Z.mean(1, keepdims=True)) / (Z.std(1, keepdims=True) + 1e-09)
n_s = Z.shape[1]
csum = np.cumsum(Z[:, ::-1], axis=1)[:, ::-1]
csum2 = np.cumsum((Z ** 2)[:, ::-1], axis=1)[:, ::-1]
nrisk = np.arange(n_s, 0, -1)
mean_r = csum / nrisk
var_r = csum2 / nrisk - mean_r ** 2
U = ((Z - mean_r) * ev).sum(1)
V = (var_r * ev).sum(1)
with np.errstate(invalid='ignore', divide='ignore'):
    res['cox_z_OS'] = U / np.sqrt(V)
    res['cox_p_OS'] = 2 * stats.norm.sf(abs(res.cox_z_OS))
res['q_TN'] = multipletests(res.p_TN.fillna(1), method='fdr_bh')[1]
res.to_parquet('data/tcga/gene_stats.parquet')

print(res.describe().round(3))
print(
    'up in tumor q<.05 & lfc>1:',
    ((res.q_TN < 0.05) & (res.lfc_TN > 1)).sum(),
    ' poor prognosis p<.05 z>0:',
    ((res.cox_p_OS < 0.05) & (res.cox_z_OS > 0)).sum(),
    'n samples',
    n_s,
    ev.sum(),
)
