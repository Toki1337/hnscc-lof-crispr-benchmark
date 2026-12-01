"""Main analysis: published LOF-reduces-growth claims vs genome-wide CRISPR (DepMap 24Q4 Chronos) in HNSCC lines."""
import json

from scipy import stats
import numpy as np
import pandas as pd

rng = np.random.default_rng(20261123)
D = 'data/depmap/'
PG = pd.read_parquet('results/claims_primary.parquet')
ge = pd.read_parquet(D + 'hn_gene_effect.parquet')
gp = pd.read_parquet(D + 'hn_gene_prob.parquet')
ex = pd.read_parquet(D + 'hn_expr.parquet')
gs = pd.read_parquet(D + 'gene_summary.parquet')
hn = pd.read_csv(D + 'hn_models.csv', index_col=0)
name2id = {n: i for i, n in zip(hn.index, hn.StrippedCellLineName)}
meta = pd.read_parquet('data/pubmed_meta.parquet').set_index('pmid')
ft = {}
with open('data/fulltext_cells.jsonl', encoding='utf-8') as fh:
    for l in fh:
        r = json.loads(l)
        ft[r['pmid']] = r['cells']
PG['cells_ft'] = PG.pmid.map(ft)


def lines(r):
    a = [name2id[x] for x in r.cells if x in name2id]
    b = [name2id[x] for x in (r.cells_ft if isinstance(r.cells_ft, list) else []) if x in name2id]
    return pd.Series({'dm_abs': a, 'dm_any': sorted(set(a) | set(b))})


PG[['dm_abs', 'dm_any']] = PG.apply(lines, axis=1)
PG['in_screen'] = PG.symbol.isin(ge.index)
dep = PG[PG.dep & PG.in_screen & PG.invitro].copy()
print(
    'dependency-type claims (paper x gene), in vitro, gene in screen:',
    len(dep),
    '| papers',
    dep.pmid.nunique(),
    '| genes',
    dep.symbol.nunique(),
)
print(
    '  with DepMap line named in abstract:',
    (dep.dm_abs.apply(len) > 0).sum(),
    ' abstract or full text:',
    (dep.dm_any.apply(len) > 0).sum(),
)


def per_claim(r, col):
    ids = r[col]
    e = ge.loc[r.symbol]
    p = gp.loc[r.symbol]
    o = dict(
        med_hn=e.median(),
        frac_dep_hn=(e < -0.5).mean(),
        any_dep_hn=bool((e < -0.5).any()),
        prob_med=p.median(),
    )
    if len(ids):
        o.update(
            eff_named=e[ids].mean(),
            min_named=e[ids].min(),
            prob_named=p[ids].max(),
            tpm_named=(
                float((2 ** ex.loc[r.symbol, [i for i in ids if i in ex.columns]] - 1).mean())
                if r.symbol in ex.index
                else np.nan
            ),
        )
    else:
        o.update(eff_named=np.nan, min_named=np.nan, prob_named=np.nan, tpm_named=np.nan)
    return pd.Series(o)


dep = pd.concat([dep, dep.apply(per_claim, axis=1, col='dm_any')], axis=1)
dep['year'] = dep.pmid.map(meta.year)
dep['retracted'] = dep.pmid.map(meta.retracted)
dep['journal'] = dep.pmid.map(meta.journal)
dep['common_ess'] = dep.symbol.map(gs.common_essential)
dep['expr_hn'] = dep.symbol.map(gs.expr_med_hn)
dep.to_parquet('results/dep_claims_scored.parquet')


def ci(k, n):
    if n == 0:
        return (np.nan, np.nan)
    lo, hi = stats.binomtest(int(k), int(n)).proportion_ci(method='wilson')
    return (lo, hi)


def show(name, x, thr=-0.5):
    x = x.dropna()
    k = (x < thr).sum()
    lo, hi = ci(k, len(x))
    print(
        f'  {name}: n={len(x)}  dependency(<{thr}) {k / len(x):.3f} [{lo:.3f}-{hi:.3f}]  median '
        f'effect {x.median():.3f}'
    )
    return k / len(x)


print('\n== Claim-level concordance (Chronos gene effect) ==')
show('line-matched (mean of named lines)', dep.eff_named)
show('line-matched (most sensitive named line)', dep.min_named)
show('median of 72 HNSCC lines', dep.med_hn)
show('line-matched, threshold -1', dep.eff_named, -1.0)
show('line-matched, lenient -0.25', dep.eff_named, -0.25)
x = dep.prob_named.dropna()
print(
    '  line-matched, dependency probability >0.5 in any named line: %.3f (n=%d)'
    % ((x > 0.5).mean(), len(x))
)
print('  claimed gene not a dependency in ANY of 72 lines: %.3f' % (1 - dep.any_dep_hn.mean()))
x = dep.tpm_named.dropna()
print(
    '  line-matched claims with gene TPM<1 in the named line(s): %.3f ; <5: %.3f (n=%d)'
    % ((x < 1).mean(), (x < 5).mean(), len(x))
)
pc = gs.index[gs.expr_med_hn.notna()]
allg = gs.loc[pc]
expd = allg[allg.expr_med_hn > np.log2(6)]

print('\n== Baselines (gene-level, median HNSCC line) ==')
print(
    '  all screened genes: %.3f ; expressed (median TPM>5): %.3f ; common-essential share of '
    'expressed: %.3f'
    % ((allg.med_hn < -0.5).mean(), (expd.med_hn < -0.5).mean(), expd.common_essential.mean())
)
dq = pd.qcut(allg.expr_med_hn.rank(method='first'), 20, labels=False)
bins = {b: allg.index[dq == b].values for b in range(20)}
cb = dq.reindex(dep.symbol).values
obs = (dep.med_hn < -0.5).mean()
sim = []
for i in range(5000):
    pick = [rng.choice(bins[int(b)]) for b in cb if not np.isnan(b)]
    sim.append((allg.med_hn.loc[pick] < -0.5).mean())
sim = np.array(sim)
print(
    '  claims (median HN) observed %.3f vs expression-matched random genes %.3f [%.3f-%.3f]; '
    'ratio %.2f; P(sim>=obs)=%.4f'
    % (obs, sim.mean(), *np.quantile(sim, [0.025, 0.975]), obs / sim.mean(), (sim >= obs).mean())
)
lm = dep[dep.eff_named.notna()]
simL = []
cbl = dq.reindex(lm.symbol).values
for i in range(2000):
    v = []
    for ids, b in zip(lm.dm_any, cbl):
        if np.isnan(b):
            continue
        g = rng.choice(bins[int(b)])
        v.append(ge.loc[g, ids].mean() < -0.5)
    simL.append(np.mean(v))
simL = np.array(simL)
obsL = (lm.eff_named < -0.5).mean()
print(
    '  line-matched observed %.3f vs expression-matched random genes in the same lines %.3f '
    '[%.3f-%.3f]; ratio %.2f; P=%.4f'
    % (
        obsL,
        simL.mean(),
        *np.quantile(simL, [0.025, 0.975]),
        obsL / simL.mean(),
        (simL >= obsL).mean(),
    )
)
json.dump(
    dict(
        n_claims=len(dep),
        n_papers=int(dep.pmid.nunique()),
        n_genes=int(dep.symbol.nunique()),
        n_linematched=int(len(lm)),
        obs_med=float(obs),
        null_med=float(sim.mean()),
        null_med_ci=[float(a) for a in np.quantile(sim, [0.025, 0.975])],
        obs_line=float(obsL),
        null_line=float(simL.mean()),
        null_line_ci=[float(a) for a in np.quantile(simL, [0.025, 0.975])],
    ),
    open('results/concordance_main.json', 'w'),
    indent=1,
)

print('\n== Strata (median HN line, <-0.5) ==')


def strat(name, mask):
    x = dep[mask]
    if len(x) < 5:
        return
    k = (x.med_hn < -0.5).sum()
    lo, hi = ci(k, len(x))
    kl = x.eff_named.dropna()
    print(
        f'  {name}: n={len(x)} {k / len(x):.3f} [{lo:.3f}-{hi:.3f}] | line-matched n={len(kl)} '
        f'{((kl < -0.5).mean() if len(kl) else np.nan):.3f}'
    )


for p in ['siRNA', 'shRNA', 'CRISPR', 'knockdown_unspecified']:
    strat('perturbation ' + p, dep.perts.str.contains(p))
strat('in vivo also', dep.invivo)
strat('OSCC context', dep.ctx.str.contains('OSCC'))
strat('retracted', dep.retracted == True)
strat('not retracted', dep.retracted != True)
y = pd.to_numeric(dep.year, errors='coerce')
for a, b in [(1996, 2012), (2013, 2017), (2018, 2021), (2022, 2026)]:
    strat(f'year {a}-{b}', (y >= a) & (y <= b))
strat('excluding common-essential genes', dep.common_ess != True)
gl = (
    dep.groupby('symbol')
    .agg(
        n_papers=('pmid', 'nunique'),
        med_hn=('med_hn', 'first'),
        frac_dep=('frac_dep_hn', 'first'),
        ce=('common_ess', 'first'),
    )
    .sort_values('n_papers', ascending=False)
)
gl.to_csv('results/gene_level_claims.csv')

print('\n== Gene level ==')
for lo, hi in [(1, 1), (2, 2), (3, 4), (5, 99)]:
    x = gl[(gl.n_papers >= lo) & (gl.n_papers <= hi)]
    print(
        f'  genes claimed by {lo}-{hi} papers: n={len(x)} dependency(median HN) '
        f'{(x.med_hn < -0.5).mean():.3f}; dependent in >=20% lines '
        f'{(x.frac_dep >= 0.2).mean():.3f}; common-essential {x.ce.mean():.3f}'
    )

print(gl.head(40).round(2).to_string())
