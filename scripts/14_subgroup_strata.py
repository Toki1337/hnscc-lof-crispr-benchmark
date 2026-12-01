"""Extra strata and sensitivity analyses with per-stratum expression-matched nulls; cluster bootstrap by gene."""
import collections
import json

from scipy import stats
import numpy as np
import pandas as pd

rng = np.random.default_rng(99)
D = 'data/depmap/'
dep = pd.read_parquet('results/dep_claims_scored.parquet')
gs = pd.read_parquet(D + 'gene_summary.parquet')
meta = pd.read_parquet('data/pubmed_meta.parquet').set_index('pmid')
oa = (
    pd.read_json('data/ref/openalex_sources.jsonl', lines=True)
    .drop_duplicates('issn')
    .set_index('issn')
)
dep['issn'] = dep.pmid.map(meta.issn)
dep['jcit'] = dep.issn.map(oa.cited2y)
dep['y'] = pd.to_numeric(dep.year, errors='coerce')
allg = gs[gs.expr_med_hn.notna()]
dq = pd.qcut(allg.expr_med_hn.rank(method='first'), 20, labels=False)
bins = {b: allg.index[dq == b].values for b in range(20)}
isdep = allg.med_hn < -0.5


def null(symbols, n=2000):
    cb = dq.reindex(symbols).dropna().astype(int).values
    sim = [isdep.loc[[rng.choice(bins[b]) for b in cb]].mean() for _ in range(n)]
    return (float(np.mean(sim)), float(np.quantile(sim, 0.025)), float(np.quantile(sim, 0.975)))


rows = []


def strat(name, mask):
    x = dep[mask]
    if len(x) < 20:
        return
    k = (x.med_hn < -0.5).sum()
    lo, hi = stats.binomtest(int(k), len(x)).proportion_ci(method='wilson')
    nm, nl, nh = null(x.symbol)
    lm = x.eff_named.dropna()
    r = dict(
        stratum=name,
        n=len(x),
        genes=x.symbol.nunique(),
        obs=k / len(x),
        lo=lo,
        hi=hi,
        null=nm,
        null_lo=nl,
        null_hi=nh,
        ratio=k / len(x) / nm,
        n_line=len(lm),
        obs_line=float((lm < -0.5).mean()) if len(lm) else np.nan,
        nonCE_obs=float((x.med_hn[x.common_ess != True] < -0.5).mean()),
    )
    rows.append(r)
    print(
        f"  {name}: n={r['n']} obs {r['obs']:.3f} [{lo:.3f}-{hi:.3f}] null {nm:.3f} [{nl:.3f}-"
        f"{nh:.3f}] ratio {r['ratio']:.2f} | line-matched n={r['n_line']} {r['obs_line']:.3f} | "
        f"non-common-essential {r['nonCE_obs']:.3f}"
    )


print('== strata with matched nulls ==')
strat('all', dep.symbol.notna())
for p in ['siRNA', 'shRNA', 'CRISPR', 'knockdown_unspecified']:
    strat('perturbation: ' + p, dep.perts.str.contains(p))
strat('explicit reagent (siRNA/shRNA/CRISPR)', dep.perts.str.contains('siRNA|shRNA|CRISPR'))
strat('in vitro + in vivo', dep.invivo)
strat('in vitro only', ~dep.invivo)
strat('context OSCC', dep.ctx.str.contains('OSCC'))
strat('context other HNSCC', ~dep.ctx.str.contains('OSCC'))
for a, b in [(1996, 2012), (2013, 2017), (2018, 2021), (2022, 2026)]:
    strat(f'year {a}-{b}', (dep.y >= a) & (dep.y <= b))
q = dep.jcit.quantile([1 / 3, 2 / 3]).values
print('  journal 2-yr mean citedness tertile cut-offs', q.round(2))
strat('journal citedness: low tertile', dep.jcit <= q[0])
strat('journal citedness: mid tertile', (dep.jcit > q[0]) & (dep.jcit <= q[1]))
strat('journal citedness: high tertile', dep.jcit > q[1])
strat('journal citedness >=8', dep.jcit >= 8)
strat('retracted', dep.retracted == True)
strat('>=2 DepMap lines named', dep.dm_any.apply(len) >= 2)
gl = dep.groupby('symbol').pmid.nunique()
strat('gene claimed by >=3 papers', dep.symbol.map(gl) >= 3)
strat('gene claimed by 1 paper', dep.symbol.map(gl) == 1)
pd.DataFrame(rows).to_csv('results/strata.csv', index=False)
out = {}
genes = dep.symbol.unique()
grp = {g: dep.index[dep.symbol == g].values for g in genes}
bs = []
bsl = []
for i in range(2000):
    pick = rng.choice(genes, len(genes))
    idx = np.concatenate([grp[g] for g in pick])
    x = dep.loc[idx]
    bs.append((x.med_hn < -0.5).mean())
    l = x.eff_named.dropna()
    bsl.append((l < -0.5).mean())

print(
    '\ncluster-bootstrap (by gene) 95%% CI: median-line %.3f [%.3f-%.3f]; line-matched %.3f '
    '[%.3f-%.3f]'
    % (
        (dep.med_hn < -0.5).mean(),
        *np.quantile(bs, [0.025, 0.975]),
        (dep.eff_named.dropna() < -0.5).mean(),
        *np.quantile(bsl, [0.025, 0.975]),
    )
)
out['boot'] = dict(
    med=[float(x) for x in np.quantile(bs, [0.025, 0.975])],
    line=[float(x) for x in np.quantile(bsl, [0.025, 0.975])],
)
P = pd.read_parquet('results/claims_primary.parquet')
P = P[P.dep]
MIS = {
    'KB': 'HeLa derivative',
    'TCA8113': 'HeLa derivative',
    'HEP2': 'HeLa derivative',
    'ACC2': 'HeLa derivative',
    'ACCM': 'HeLa derivative',
    'TSCCA': 'reported misidentified (HeLa)',
    'KBV1': 'HeLa derivative',
    'KB31': 'HeLa derivative',
    'ACC3': 'HeLa derivative',
    'CNE1': 'HeLa hybrid',
    'CNE2': 'HeLa hybrid',
    'HONE1': 'HeLa hybrid',
    'SUNE1': 'HeLa hybrid',
}
ft = {}
with open('data/fulltext_cells.jsonl', encoding='utf-8') as fh:
    for l in fh:
        r = json.loads(l)
        ft[r['pmid']] = r['cells']
P['allcells'] = [sorted(set(a) | set(ft.get(p, []))) for a, p in zip(P.cells, P.pmid)]
has = P.allcells.apply(len) > 0
mis = P.allcells.apply(lambda x: any(c in MIS for c in x))
only = P.allcells.apply(lambda x: len(x) > 0 and all(c in MIS for c in x))
cnt = collections.Counter(c for x in P.allcells for c in x)

print(
    '\nprimary dependency claims with any cell line identified: %d of %d; using >=1 known '
    'misidentified line: %d (%.3f); ONLY misidentified lines: %d (%.3f)'
    % (has.sum(), len(P), mis[has].sum(), mis[has].mean(), only.sum(), only[has].mean())
)
print('  most used lines:', cnt.most_common(25))
out['misidentified'] = dict(
    n_with_line=int(has.sum()),
    any=int(mis[has].sum()),
    only=int(only.sum()),
)
x = dep[dep.tpm_named.notna()]
unexp_claims = x[x.tpm_named < 1]
unexp_scored = unexp_claims.eff_named.dropna()

print(
    '\nline-matched claims: gene TPM<1 in the named line(s): %d/%d = %.3f ; named-line '
    'dependency: %d/%d = %.3f ; 72-line median dependency: %d/%d = %.3f'
    % (
        len(unexp_claims),
        len(x),
        len(unexp_claims) / len(x),
        int((unexp_scored < -0.5).sum()),
        len(unexp_scored),
        (unexp_scored < -0.5).mean(),
        int((unexp_claims.med_hn < -0.5).sum()),
        len(unexp_claims),
        (unexp_claims.med_hn < -0.5).mean(),
    )
)
print(
    '   examples:',
    unexp_claims.sort_values('tpm_named').head(25)[['symbol', 'tpm_named', 'eff_named']].round(2).values.tolist(),
)
out['unexpressed'] = dict(
    n=int(len(unexp_claims)),
    n_named_scored=int(len(unexp_scored)),
    N=int(len(x)),
)
rng_hela = np.random.default_rng(353)
only_syms = P.symbol[only & P.invitro & P.symbol.isin(allg.index)]
any_syms = P.symbol[mis & P.invitro & P.symbol.isin(allg.index)]
d2_hdr = pd.read_csv('data/demeter2/D2_combined_gene_dep_scores.csv', nrows=0).columns[0]
d2_hela = pd.read_csv(
    'data/demeter2/D2_combined_gene_dep_scores.csv',
    usecols=[d2_hdr, 'HELA_CERVIX'],
    index_col=0,
)[
    'HELA_CERVIX'
]
d2_hela.index = [i.split(' (')[0] for i in d2_hela.index]
d2_hela = d2_hela[~d2_hela.index.duplicated()]
m_all = pd.read_csv(D + 'Model.csv', index_col=0)
cx_ids = set(m_all.index[m_all.OncotreeLineage == 'Cervix'])
cx_parts = []
for ch in pd.read_csv(D + 'CRISPRGeneEffect.csv', index_col=0, chunksize=200):
    k = ch.index.intersection(cx_ids)
    if len(k):
        cx_parts.append(ch.loc[k])
ge_cx = pd.concat(cx_parts)
ge_cx.columns = [c.split(' (')[0] for c in ge_cx.columns]
ge_cx = ge_cx.loc[:, ~ge_cx.columns.duplicated()]
cx_med = ge_cx.median(0)


def eval_hela(label, syms):
    cb = dq.reindex(syms).dropna().astype(int).values
    obs_hn = float((allg.med_hn.reindex(syms).dropna() < -0.5).mean())
    null_hn = float(
        np.mean(
            [
                (allg.med_hn.loc[[rng_hela.choice(bins[b]) for b in cb]] < -0.5).mean()
                for _ in range(2000)
            ],
        ),
    )
    sh = d2_hela.reindex(syms).dropna()
    cb_r = dq.reindex(sh.index).dropna().astype(int).values
    obs_r = float((sh < -0.5).mean())
    null_r = float(
        np.mean(
            [
                (d2_hela.reindex([rng_hela.choice(bins[b]) for b in cb_r]).dropna() < -0.5).mean()
                for _ in range(2000)
            ],
        ),
    )
    sc = cx_med.reindex(syms).dropna()
    cb_c = dq.reindex(sc.index).dropna().astype(int).values
    obs_c = float((sc < -0.5).mean())
    null_c = float(
        np.mean(
            [
                (cx_med.reindex([rng_hela.choice(bins[b]) for b in cb_c]).dropna() < -0.5).mean()
                for _ in range(2000)
            ],
        ),
    )
    print(
        f'  {label} (in vitro, screened): n={len(syms)} | HNSCC CRISPR {obs_hn:.3f} (null '
        f'{null_hn:.3f}) | Cervix CRISPR (19 lines) {obs_c:.3f} (null {null_c:.3f}) | HeLa RNAi '
        f'(DEMETER2, n={len(sh)}) {obs_r:.3f} (null {null_r:.3f})'
    )
    return dict(
        n=int(len(syms)),
        hn_obs=obs_hn,
        hn_null=null_hn,
        cx_obs=obs_c,
        cx_null=null_c,
        hela_rnai_n=int(len(sh)),
        hela_rnai_obs=obs_r,
        hela_rnai_null=null_r,
    )


print('\nHeLa-contaminant claim evaluation:')
out['hela_only'] = eval_hela('ONLY misidentified HeLa-derived lines', only_syms)
out['hela_any'] = eval_hela('>=1 misidentified HeLa-derived line', any_syms)
json.dump(out, open('results/extra.json', 'w'), indent=1)
