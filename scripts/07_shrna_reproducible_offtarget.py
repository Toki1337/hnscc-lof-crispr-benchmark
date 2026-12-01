"""Reproducible (noise-averaged) off-target toxicity of individual shRNAs: average each hairpin's normalized
effect across all head-and-neck lines in a library; hairpins against never-expressed, never-dependent genes."""
from math import comb

import numpy as np
import pandas as pd

pg = (
    pd.read_parquet('results/reagent_level_shRNA.parquet')
    .reset_index()
    .rename(columns={'index': 'seq'})
)
pg['libg'] = pg.lib.str.replace('_.*', '', regex=True)
out = []
for lib, d in pg.groupby('libg'):
    nl = d.line.nunique()
    a = (
        d.groupby(['seq', 'gene'])
        .agg(
            z=('z', 'mean'),
            n=('z', 'size'),
            nondep=('cls', lambda x: (x == 'nondep').mean()),
            dep=('cls', lambda x: (x == 'dep').mean()),
            tpm=('tpm', 'max'),
        )
        .reset_index()
    )
    a = a[a.n >= 0.8 * nl]
    null = a[(a.nondep == 1) & (a.tpm < 0.5)]
    nd = a[a.nondep == 1]
    dp = a[a.dep == 1]
    r = dict(
        lib=lib,
        n_lines=nl,
        n_null_hp=len(null),
        n_nondep_hp=len(nd),
        n_dep_hp=len(dp),
        sd_null=null.z.std(),
    )
    for t in [-0.3, -0.5, -1.0]:
        r[f'null<{t}'] = (null.z < t).mean()
        r[f'nondep<{t}'] = (nd.z < t).mean()
        r[f'dep<{t}'] = (dp.z < t).mean()
    out.append(r)
    a['lib'] = lib
    a.to_parquet(f'results/hairpin_mean_{lib}.parquet')
    for cls, sub in [('null', null), ('dep', dp)]:
        g = sub.groupby('gene').z.apply(np.array)
        g = g[g.apply(len) >= 3]
        for t in [-0.3, -0.5]:
            p1 = []
            p2 = []
            p_best = []
            for arr in g:
                hits = arr < t
                k = len(arr)
                h = hits.sum()
                p_any = 1 - comb(k - h, 3) / comb(k, 3) if k - h >= 3 else 1.0
                p_two = (
                    sum(comb(h, j) * comb(k - h, 3 - j) for j in (2, 3) if j <= h and 3 - j <= k - h) / comb(k, 3)
                )
                p1.append(p_any)
                p2.append(p_two)
                p_best.append(h >= 2)
            r[f'{cls}_gene_any1of3<{t}'] = np.mean(p1)
            r[f'{cls}_gene_2of3<{t}'] = np.mean(p2)
            r[f'{cls}_gene_best2ofALL<{t}'] = np.mean(p_best)
            r[f'{cls}_ngenes'] = len(g)
            r[f'{cls}_median_hp_per_gene'] = float(np.median(g.apply(len)))
res = pd.DataFrame(out).set_index('lib').T
pd.set_option('display.width', 200)

print(res.round(3).to_string())
res.to_csv('results/reagent_reproducible_offtarget.csv')
