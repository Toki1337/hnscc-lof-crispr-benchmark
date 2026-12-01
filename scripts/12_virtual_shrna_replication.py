"""In-silico replication of each published knock-down claim with the independent shRNA reagents of the Achilles and
DRIVE libraries in the same cell line: what share of individual shRNAs against the claimed gene reduce fitness?
Then a design simulation: positive predictive value of typical low-throughput designs given reagent-level behavior."""
from math import comb
import json

import numpy as np
import pandas as pd

rng = np.random.default_rng(11)
pg = pd.read_parquet('results/reagent_level_shRNA.parquet')
pg['libg'] = pg.lib.str.replace('_.*', '', regex=True)
dep = pd.read_parquet('results/dep_claims_scored.parquet')
hn = pd.read_csv('data/depmap/hn_models.csv', index_col=0)
id2name = hn.StrippedCellLineName.to_dict()
gs = pd.read_parquet('data/depmap/gene_summary.parquet')
T = -0.5
G = (
    pg.groupby(['libg', 'line', 'gene'])
    .agg(
        n=('z', 'size'),
        hit=('z', lambda x: (x < T).mean()),
        nhit=('z', lambda x: int((x < T).sum())),
        meanz=('z', 'mean'),
        cls=('cls', 'first'),
        tpm=('tpm', 'first'),
    )
    .reset_index()
)
G = G[G.n >= 3]
G.to_parquet('results/gene_line_hairpin_summary.parquet')
out = {}

print('== A. Virtual replication of claims in the named cell line ==')
rows = []
for _, r in dep.iterrows():
    for i in r.dm_any:
        nm = id2name.get(i)
        x = G[(G.line == nm) & (G.gene == r.symbol)]
        for _, y in x.iterrows():
            rows.append(
                dict(
                    pmid=r.pmid,
                    symbol=r.symbol,
                    line=nm,
                    lib=y.libg,
                    n=y.n,
                    hit=y.hit,
                    nhit=y.nhit,
                    meanz=y.meanz,
                    cls=y.cls,
                    ce=r.eff_named,
                ),
            )
V = pd.DataFrame(rows)
V.to_csv('results/virtual_replication_claims.csv', index=False)
print(
    f'  claim x line x library instances with >=3 independent shRNAs: {len(V)} ('
    f"{V.drop_duplicates(['pmid', 'symbol']).shape[0]} claims, {V.symbol.nunique()} genes); "
    f'median hairpins per gene {V.n.median():.0f}'
)
for lib, v in V.groupby('lib'):
    ref = G[(G.libg == lib) & G.line.isin(v.line.unique())]
    nd = ref[ref.cls == 'nondep']
    dp = ref[ref.cls == 'dep']
    ne = nd[nd.tpm < 0.5]
    print(
        f'  {lib}: claimed genes n={len(v)}: mean share of shRNAs scoring (z<{T}) '
        f'{v.hit.mean():.3f}; mean z {v.meanz.mean():.3f} | CRISPR non-dependencies '
        f'{nd.hit.mean():.3f} / z {nd.meanz.mean():.3f} | not-expressed genes {ne.hit.mean():.3f}'
        f' | CRISPR dependencies {dp.hit.mean():.3f} / z {dp.meanz.mean():.3f}'
    )
    for name, x in [('claimed', v), ('non-dependency', nd), ('dependency', dp)]:
        print(
            f'      {name}: >=50% of shRNAs score: {(x.hit >= 0.5).mean():.3f}; >=2 shRNAs '
            f'score: {(x.nhit >= 2).mean():.3f}'
        )
    out['virt_' + lib] = dict(
        n=len(v),
        claimed_hit=float(v.hit.mean()),
        nondep_hit=float(nd.hit.mean()),
        unexp_hit=float(ne.hit.mean()),
        dep_hit=float(dp.hit.mean()),
        claimed_major=float((v.hit >= 0.5).mean()),
        nondep_major=float((nd.hit >= 0.5).mean()),
        dep_major=float((dp.hit >= 0.5).mean()),
    )

print('\n== B. Design simulation: PPV of low-throughput knock-down designs ==')


def ppos(n, h, k, m):
    if n < k:
        return np.nan
    return sum(comb(h, j) * comb(n - h, k - j) for j in range(m, k + 1) if j <= h and k - j <= n - h) / comb(n, k)


designs = [(1, 1), (2, 1), (2, 2), (3, 1), (3, 2), (3, 3), (5, 1), (5, 2)]
res = []
for lib, ref in G.groupby('libg'):
    ex = ref[ref.tpm > 5]
    pi = (ex.cls == 'dep').mean()
    for k, m in designs:
        pd_ = (
            ex[ex.cls == 'dep'].apply(lambda r: ppos(int(r.n), int(r.nhit), k, m), axis=1).mean()
        )
        pn_ = (
            ex[ex.cls != 'dep'].apply(lambda r: ppos(int(r.n), int(r.nhit), k, m), axis=1).mean()
        )
        ppv = pi * pd_ / (pi * pd_ + (1 - pi) * pn_)
        res.append(
            dict(
                lib=lib,
                k=k,
                m=m,
                base_rate=pi,
                P_pos_dep=pd_,
                P_pos_nondep=pn_,
                PPV=ppv,
                positive_rate=pi * pd_ + (1 - pi) * pn_,
            ),
        )
S = pd.DataFrame(res)
S.to_csv('results/design_simulation.csv', index=False)
pd.set_option('display.width', 200)

print(S.round(3).to_string(index=False))
obs = float((dep.eff_named.dropna() < -0.5).mean())
obs_all = float((dep.med_hn < -0.5).mean())

print(f'\n  Observed PPV of published claims: line-matched {obs:.3f}; median-line {obs_all:.3f}')

print(
    '  Most permissive honest design (>=1 of 5 shRNAs) PPV: %s'
    % S[(S.k == 5) & (S.m == 1)].set_index('lib').PPV.round(3).to_dict()
)
out['observed_ppv'] = dict(line=obs, median=obs_all)
out['designs'] = res
json.dump(out, open('results/virtual_replication.json', 'w'), indent=1)
