"""Reagent-level behavior of individual shRNAs in head-and-neck lines (Achilles 98k + DRIVE raw LFC).
How often does a single shRNA against a gene that is NOT a CRISPR dependency in the same cell line reduce
fitness as strongly as shRNAs against core-essential genes?"""
import numpy as np
import pandas as pd

R = 'data/demeter2/'
D = 'data/depmap/'
hn = pd.read_csv(D + 'hn_models.csv', index_col=0)
name2id = {n: i for i, n in zip(hn.index, hn.StrippedCellLineName)}
ge = pd.read_parquet(D + 'hn_gene_effect.parquet')
gp = pd.read_parquet(D + 'hn_gene_prob.parquet')
ex = pd.read_parquet(D + 'hn_expr.parquet')
mp = pd.read_csv(R + 'shRNA-mapping.csv')
mp.columns = ['seq', 'gene', 'gid']
ng = mp.groupby('seq').gene.nunique()
mp = (
    mp[mp.seq.isin(ng[ng == 1].index) & ~mp.gene.str.startswith('NO_CURRENT')].set_index('seq').gene
)
pos = set(pd.read_csv(R + 'Hart-pos-controls.csv').Gene_Symbol)
neg = set(pd.read_csv(R + 'Hart-neg-controls.csv').Gene_Symbol)
rows = []
per_gene = []
for fn, lib in [
    ('achilles-98k-repcollapsed-lfc.csv', 'Achilles98k'),
    ('drive-bgpd-lfc-mat.csv', 'DRIVE_bgpd'),
    ('drive-poola-lfc-mat.csv', 'DRIVE_A'),
    ('drive-poolb-lfc-mat.csv', 'DRIVE_B'),
]:
    hdr = pd.read_csv(R + fn, nrows=0).columns
    cols = [c for c in hdr if 'UPPER_AERODIGESTIVE' in c and c.split('_')[0] in name2id]
    if not cols:
        continue
    x = pd.read_csv(R + fn, usecols=[hdr[0]] + cols, index_col=0)
    x = x.loc[x.index.intersection(mp.index)]
    g = mp.loc[x.index]
    for c in cols:
        mid = name2id[c.split('_')[0]]
        v = x[c].dropna()
        gg = g.loc[v.index]
        m0 = v[gg.isin(neg)].median()
        m1 = v[gg.isin(pos)].median()
        z = (v - m0) / abs(m1 - m0)
        df = pd.DataFrame({'z': z, 'gene': gg})
        df['ce'] = df.gene.map(ge[mid])
        df['cp'] = df.gene.map(gp[mid])
        df['tpm'] = df.gene.map(2 ** ex[mid] - 1 if mid in ex else pd.Series(dtype=float))
        df = df.dropna(subset=['ce'])
        nondep = df[(df.ce > -0.2) & (df.cp < 0.2)]
        dep = df[(df.ce < -0.5) & (df.cp > 0.5)]
        unexp = nondep[nondep.tpm < 0.5]
        sep = (m0 - m1) / v[gg.isin(neg)].std()
        r = dict(
            lib=lib,
            line=c.split('_')[0],
            n_sh=len(df),
            sep=sep,
            n_nondep=len(nondep),
            n_dep=len(dep),
            n_unexp=len(unexp),
        )
        for t in [-0.3, -0.5, -1.0]:
            r[f'fp_nondep_{t}'] = (nondep.z < t).mean()
            r[f'fp_unexp_{t}'] = (unexp.z < t).mean()
            r[f'tp_dep_{t}'] = (dep.z < t).mean()
            r[f'fp_hartneg_{t}'] = (z[gg.isin(neg)] < t).mean()
        rows.append(r)
        df['lib'] = lib
        df['line'] = c.split('_')[0]
        df['cls'] = np.where(
            (df.ce > -0.2) & (df.cp < 0.2),
            'nondep',
            np.where((df.ce < -0.5) & (df.cp > 0.5), 'dep', 'mid'),
        )
        per_gene.append(df[['lib', 'line', 'gene', 'z', 'cls', 'tpm']])
res = pd.DataFrame(rows)
res.to_csv('results/reagent_level_by_line.csv', index=False)
pd.set_option('display.width', 250)

print(res.round(3).to_string())
pg = pd.concat(per_gene)
pg.to_parquet('results/reagent_level_shRNA.parquet')

print(
    res.groupby('lib')[[c for c in res.columns if c.startswith(('fp', 'tp'))]].mean().round(3).T,
)
