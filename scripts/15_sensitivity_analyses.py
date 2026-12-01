"""Sensitivity analyses across secreted-proteome exclusion, Chronos cutoffs (-0.25, -0.50, -1.00),
extraction precision bounds, and positive-control strata."""
import json

from scipy import stats
import numpy as np
import pandas as pd

rng = np.random.default_rng(2026)
D = 'data/depmap/'
dep = pd.read_parquet('results/dep_claims_scored.parquet')
gs = pd.read_parquet(D + 'gene_summary.parquet')
ge = pd.read_parquet(D + 'hn_gene_effect.parquet')
allg = gs[gs.expr_med_hn.notna()]
sec = set(pd.read_csv('data/ref/uniprot_secreted_human.tsv', sep='\t').iloc[:, 1].dropna())
out = {}


def run(d, pool, label, thr=-0.5, n=2000):
    dq = pd.qcut(pool.expr_med_hn.rank(method='first'), 20, labels=False)
    bins = {b: pool.index[dq == b].values for b in range(20)}
    cb = dq.reindex(d.symbol).dropna().astype(int).values
    obs = (d.med_hn < thr).mean()
    sim = np.array(
        [(pool.med_hn.loc[[rng.choice(bins[b]) for b in cb]] < thr).mean() for _ in range(n)],
    )
    lm = d[d.eff_named.notna()]
    cbl = dq.reindex(lm.symbol).values
    simL = []
    for i in range(500):
        v = [
            ge.loc[rng.choice(bins[int(b)]), ids].mean() < thr
            for ids, b in zip(lm.dm_any, cbl) if not np.isnan(b)
        ]
        simL.append(np.mean(v))
    simL = np.array(simL)
    obsL = (lm.eff_named < thr).mean()
    p_med = float((sim >= obs).mean())
    p_line = float((simL >= obsL).mean())
    print(
        f'  {label} (thr {thr}): median-line n={len(d)} obs {obs:.3f} vs null {sim.mean():.3f} ['
        f'{np.quantile(sim, 0.025):.3f}-{np.quantile(sim, 0.975):.3f}] ratio '
        f'{obs / sim.mean():.2f} P={p_med:.4f} | line-matched n={len(lm)} obs {obsL:.3f} vs null '
        f'{simL.mean():.3f} [{np.quantile(simL, 0.025):.3f}-{np.quantile(simL, 0.975):.3f}] '
        f'ratio {obsL / simL.mean():.2f} P={p_line:.4f}'
    )
    out[f'{label}|{thr}'] = dict(
        n=len(d),
        obs=float(obs),
        null=float(sim.mean()),
        lo=float(np.quantile(sim, 0.025)),
        hi=float(np.quantile(sim, 0.975)),
        p_med=p_med,
        n_line=len(lm),
        obs_line=float(obsL),
        null_line=float(simL.mean()),
        lo_line=float(np.quantile(simL, 0.025)),
        hi_line=float(np.quantile(simL, 0.975)),
        p_line=p_line,
    )


print('(1) secreted factors')
print(
    '   claims on UniProt "Secreted" genes: %d of %d (%.3f)'
    % (dep.symbol.isin(sec).sum(), len(dep), dep.symbol.isin(sec).mean())
)
run(dep, allg, 'all genes')
run(dep[~dep.symbol.isin(sec)], allg[~allg.index.isin(sec)], 'excluding secreted')

print('(2) thresholds')
for t in [-0.25, -1.0]:
    run(dep, allg, 'all genes', t)

print('(3) extraction errors')
obs = (dep.med_hn < -0.5).mean()
base = out['all genes|-0.5']['null']
c200 = pd.read_csv('results/audit_200_merged.csv', dtype={'pmid': str})
kc_all = int((c200.consensus_verdict == 'yes').sum())
n_all = len(c200)
lo2, hi2 = stats.binomtest(kc_all, n_all).proportion_ci(method='wilson')
p200 = kc_all / n_all
comp200 = c200[c200.in_comp == True]
kc_iv = int((comp200.consensus_verdict == 'yes').sum())
n_iv = len(comp200)
lo_iv, hi_iv = stats.binomtest(kc_iv, n_iv).proportion_ci(method='wilson')
p_iv = kc_iv / n_iv
print(
    f'   dual-investigator 200-claim consensus: all primary {kc_all}/{n_all} = {p200:.3f} ['
    f'{lo2:.3f}-{hi2:.3f}]; in-vitro screened {kc_iv}/{n_iv} = {p_iv:.3f} [{lo_iv:.3f}-'
    f'{hi_iv:.3f}]'
)
out['precision_200'] = dict(
    k=kc_all,
    n=n_all,
    p=p200,
    lo=float(lo2),
    hi=float(hi2),
    k_iv=kc_iv,
    n_iv=n_iv,
    p_iv=p_iv,
    lo_iv=float(lo_iv),
    hi_iv=float(hi_iv),
)
for p in [0.874, 0.85, 0.835, 0.8, 0.75]:
    print(
        f'   if precision were {p:.3f} and wrong extractions behaved like random matched genes, '
        f'the rate among correct claims = {(obs - (1 - p) * base) / p:.3f}'
    )

print(
    '(4) positive controls: see logs/10_benchmark_robustness.log (inhibitor-defined targets) '
    'and logs/14_subgroup_strata.log (genes claimed by >=3 papers)'
)
json.dump(out, open('results/sensitivity.json', 'w'), indent=1)
