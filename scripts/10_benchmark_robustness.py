"""Robustness: independent CRISPR libraries, RNAi (DEMETER2), continuous effect/π1, suppressor & null claims,
other claim tiers (inhibitor, miRNA-mediated, GOF), extraction-method agreement."""
import json

from scipy import stats
import numpy as np
import pandas as pd

rng = np.random.default_rng(7)
D = 'data/depmap/'
R = 'data/demeter2/'
dep = pd.read_parquet('results/dep_claims_scored.parquet')
ge = pd.read_parquet(D + 'hn_gene_effect.parquet')
gs = pd.read_parquet(D + 'gene_summary.parquet')
hn = pd.read_csv(D + 'hn_models.csv', index_col=0)
id2name = hn.StrippedCellLineName.to_dict()
out = {}


def ci(k, n):
    lo, hi = stats.binomtest(int(k), int(n)).proportion_ci(method='wilson')
    return [float(lo), float(hi)]


allg = gs[gs.expr_med_hn.notna()]
dq = pd.qcut(allg.expr_med_hn.rank(method='first'), 20, labels=False)
bins = {b: allg.index[dq == b].values for b in range(20)}


def matched_null(symbols, score, thr=-0.5, n=3000, less=True):
    cb = dq.reindex(symbols).dropna().astype(int).values
    s = score.reindex(allg.index)
    sim = []
    for i in range(n):
        pick = [rng.choice(bins[b]) for b in cb]
        v = s.loc[pick].dropna()
        sim.append((v < thr).mean() if less else (v > thr).mean())
    return (float(np.mean(sim)), [float(x) for x in np.quantile(sim, [0.025, 0.975])], np.array(sim))


print(
    '== 1. Independent libraries (Broad Avana vs Sanger KY), median across HNSCC lines screened '
    'with each =='
)
for lib in ['Avana', 'KY']:
    s = pd.read_parquet(f'{D}hn_screen_{lib}.parquet')
    med = s.median(1)
    x = med.reindex(dep.symbol).dropna()
    obs = (x < -0.5).mean()
    nm, nci, _ = matched_null(dep.symbol[dep.symbol.isin(med.index)], med)
    print(
        f'  {lib}: lines={s.shape[1]} claims n={len(x)} dependency {obs:.3f} '
        f'{np.round(ci((x < -0.5).sum(), len(x)), 3)} | expression-matched null {nm:.3f} '
        f'{np.round(nci, 3)} | ratio {obs / nm:.2f}'
    )
    out[f'lib_{lib}'] = dict(n=len(x), obs=float(obs), null=nm, null_ci=nci)
    v = []
    for sym, ids in zip(dep.symbol, dep.dm_any):
        ids = [i for i in ids if i in s.columns]
        if ids and sym in s.index:
            v.append(s.loc[sym, ids].mean())
    v = np.array(v)
    print(f'     line-matched within {lib}: n={len(v)} dependency {(v < -0.5).mean():.3f}')

print('== 2. RNAi (DEMETER2 combined; 18 upper-aerodigestive lines) ==')
d2 = pd.read_parquet(R + 'D2_combined_gene_dep_scores_UADT.parquet')
d2.columns = [c.split('_')[0] for c in d2.columns]
med = d2.median(1)
x = med.reindex(dep.symbol).dropna()
obs = (x < -0.5).mean()
nm, nci, _ = matched_null(dep.symbol[dep.symbol.isin(med.index)], med)
print(
    f'  median of 18 lines: n={len(x)} RNAi dependency(<-0.5) {obs:.3f} '
    f'{np.round(ci((x < -0.5).sum(), len(x)), 3)} | matched null {nm:.3f} {np.round(nci, 3)} | '
    f'ratio {obs / nm:.2f}; median score {x.median():.3f}'
)
out['rnai'] = dict(n=len(x), obs=float(obs), null=nm, null_ci=nci)
name2col = {c: c for c in d2.columns}
v = []
for sym, ids in zip(dep.symbol, dep.dm_any):
    cols = [id2name[i] for i in ids if id2name.get(i) in d2.columns]
    if cols and sym in d2.index:
        z = d2.loc[sym, cols].dropna()
        if len(z):
            v.append(z.mean())
v = np.array(v)
print(
    f'  line-matched RNAi: n={len(v)} dependency(<-0.5) {(v < -0.5).mean():.3f}; (<-0.25) '
    f'{(v < -0.25).mean():.3f}'
)
out['rnai_line'] = dict(n=len(v), obs=float((v < -0.5).mean()))
both = dep[dep.symbol.isin(med.index)].copy()
both['rnai'] = both.symbol.map(med)
print(
    '  claims where CRISPR median > -0.25: n=%d; of these RNAi <-0.5: %.3f'
    % ((both.med_hn > -0.25).sum(), (both.rnai[both.med_hn > -0.25] < -0.5).mean())
)

print('== 3. Continuous effect: any shift at all? ==')
nonexp = gs[(gs.expr_med_hn < np.log2(1.5)) & gs.expr_med_hn.notna()].med_hn
s0 = nonexp.std()
m0 = nonexp.median()
z = (dep.med_hn - m0) / s0
print(
    f'  empirical null (genes with median TPM<0.5): n={len(nonexp)} median {m0:.3f} sd {s0:.3f}; '
    f'5th pct {nonexp.quantile(0.05):.3f}'
)
thr = nonexp.quantile(0.05)
x = dep.med_hn
frac = (x < thr).mean()
pi1 = (frac - 0.05) / (1 - 0.05)
exp = allg[allg.expr_med_hn > np.log2(6)].med_hn
pi1_exp = ((exp < thr).mean() - 0.05) / 0.95
nm, nci, sim = matched_null(dep.symbol, (allg.med_hn < thr).astype(float) * -1, thr=-0.5)
print(
    f'  fraction of claims below the null 5th percentile ({thr:.3f}): {frac:.3f}  -> excess '
    f'non-null fraction {pi1:.3f}; expressed genes {pi1_exp:.3f}; expression-matched {nm:.3f} '
    f'{np.round(nci, 3)}'
)
out['pi1'] = dict(thr=float(thr), claims=float(frac), matched=nm, matched_ci=nci)
print(
    '  median effect: claims %.3f | expression-matched genes %.3f'
    % (
        dep.med_hn.median(),
        np.median(
            [
                allg.med_hn.loc[
                    [
                        rng.choice(bins[b])
                        for b in dq.reindex(dep.symbol).dropna().astype(int).values
                    ]
                ].median()
                for _ in range(300)
            ],
        ),
    )
)

print('== 4. Non-common-essential (selective) dependencies ==')

print(
    f'  common-essential share of claims: {(dep.common_ess == True).sum()}/{len(dep)} = '
    f'{(dep.common_ess == True).mean():.3f}'
)
nce = dep[dep.common_ess != True]
obs = (nce.med_hn < -0.5).mean()
obs20 = (nce.frac_dep_hn >= 0.2).mean()
alln = allg[~allg.common_essential]
dqn = pd.qcut(alln.expr_med_hn.rank(method='first'), 20, labels=False)
binsn = {b: alln.index[dqn == b].values for b in range(20)}
cb = dqn.reindex(nce.symbol).dropna().astype(int).values
sim = []
sim20 = []
for i in range(3000):
    pick = [rng.choice(binsn[b]) for b in cb]
    sim.append((alln.med_hn.loc[pick] < -0.5).mean())
    sim20.append((alln.frac_dep_hn.loc[pick] >= 0.2).mean())
nce_obs_ci = ci((nce.med_hn < -0.5).sum(), len(nce))
nce_null_ci = [float(a) for a in np.quantile(sim, [0.025, 0.975])]
print(
    f'  claims on non-common-essential genes: n={len(nce)}; dependency in median line {obs:.3f} '
    f'{np.round(nce_obs_ci, 3)} vs matched {np.mean(sim):.3f} {np.round(nce_null_ci, 3)} (ratio '
    f'{obs / np.mean(sim):.2f}, P={np.mean(np.array(sim) >= obs):.4f})'
)
print(
    f'      dependent in >=20% of HNSCC lines {obs20:.3f} vs matched {np.mean(sim20):.3f} '
    f'{np.round(np.quantile(sim20, [0.025, 0.975]), 3)} (ratio {obs20 / np.mean(sim20):.2f}, P='
    f'{np.mean(np.array(sim20) >= obs20):.4f})'
)
rng_nce = np.random.default_rng(77)
nce_lm = nce[nce.eff_named.notna()]
cbl_n = dqn.reindex(nce_lm.symbol).values
sim_nlm = []
for _ in range(2000):
    sim_nlm.append(
        np.mean(
            [
                ge.loc[rng_nce.choice(binsn[int(b)]), ids].mean() < -0.5
                for ids, b in zip(nce_lm.dm_any, cbl_n) if not np.isnan(b)
            ],
        ),
    )
obs_nlm = float((nce_lm.eff_named < -0.5).mean())
nlm_ci = [float(a) for a in np.quantile(sim_nlm, [0.025, 0.975])]
print(
    f'      line-matched non-common-essential: n={len(nce_lm)} dependency {obs_nlm:.3f} '
    f'{np.round(ci((nce_lm.eff_named < -0.5).sum(), len(nce_lm)), 3)} vs same-line matched '
    f'{np.mean(sim_nlm):.3f} {np.round(nlm_ci, 3)} (ratio {obs_nlm / np.mean(sim_nlm):.2f}, P='
    f'{np.mean(np.array(sim_nlm) >= obs_nlm):.4f})'
)
rng_nce2 = np.random.default_rng(78)
nce_genes = (
    nce.groupby('symbol')
    .agg(n_p=('pmid', 'nunique'), med_hn=('med_hn', 'first'), frac_dep=('frac_dep_hn', 'first'))
)
cb_g = dqn.reindex(nce_genes.index).dropna().astype(int).values
sim_g = []
sim_g20 = []
for _ in range(3000):
    pk = [rng_nce2.choice(binsn[b]) for b in cb_g]
    sim_g.append((alln.med_hn.loc[pk] < -0.5).mean())
    sim_g20.append((alln.frac_dep_hn.loc[pk] >= 0.2).mean())
obs_g = float((nce_genes.med_hn < -0.5).mean())
obs_g20 = float((nce_genes.frac_dep >= 0.2).mean())
print(
    f'      gene-level non-common-essential: unique genes={len(nce_genes)}, dependencies='
    f'{(nce_genes.med_hn < -0.5).sum()} ({obs_g:.3f} '
    f'{np.round(ci((nce_genes.med_hn < -0.5).sum(), len(nce_genes)), 3)}) vs matched '
    f'{np.mean(sim_g):.3f} {np.round(np.quantile(sim_g, [0.025, 0.975]), 3)} (ratio '
    f'{obs_g / np.mean(sim_g):.2f}, P={np.mean(np.array(sim_g) >= obs_g):.4f}); >=20% lines '
    f'{obs_g20:.3f} vs {np.mean(sim_g20):.3f} (P={np.mean(np.array(sim_g20) >= obs_g20):.4f})'
)
ug = nce.symbol.unique()
grp_nce = {g: nce.index[nce.symbol == g].values for g in ug}
bs_nce = [
    (nce.loc[np.concatenate([grp_nce[g] for g in rng_nce2.choice(ug, len(ug))]), 'med_hn'] < -0.5).mean()
    for _ in range(2000)
]
print(
    '      claim-level non-common-essential gene-cluster bootstrap 95% CI: '
    f'{np.round(np.quantile(bs_nce, [0.025, 0.975]), 3)}'
)
p_counts = dep.groupby('symbol').pmid.nunique()
for lbl, lo_p, hi_p in [('>=3 papers', 3, 999), ('2 papers', 2, 2), ('1 paper', 1, 1)]:
    sub_n = nce[nce.symbol.map(p_counts).between(lo_p, hi_p)]
    cb_s = dqn.reindex(sub_n.symbol).dropna().astype(int).values
    sim_s = [
        (alln.med_hn.loc[[rng_nce2.choice(binsn[b]) for b in cb_s]] < -0.5).mean()
        for _ in range(3000)
    ]
    print(
        f'      non-common-essential {lbl}: {(sub_n.med_hn < -0.5).sum()}/{len(sub_n)} = '
        f'{(sub_n.med_hn < -0.5).mean():.3f} vs matched {np.mean(sim_s):.3f} '
        f'{np.round(np.quantile(sim_s, [0.025, 0.975]), 3)}'
    )
out['selective'] = dict(
    n=len(nce),
    obs=float(obs),
    obs_ci=nce_obs_ci,
    boot_ci=[float(a) for a in np.quantile(bs_nce, [0.025, 0.975])],
    null=float(np.mean(sim)),
    null_ci=nce_null_ci,
    n_line=len(nce_lm),
    obs_line=obs_nlm,
    null_line=float(np.mean(sim_nlm)),
    null_line_ci=nlm_ci,
    obs20=float(obs20),
    null20=float(np.mean(sim20)),
    null20_ci=[float(a) for a in np.quantile(sim20, [0.025, 0.975])],
    n_genes=len(nce_genes),
    obs_gene=obs_g,
    null_gene=float(np.mean(sim_g)),
    null_gene_ci=[float(a) for a in np.quantile(sim_g, [0.025, 0.975])],
    p_gene=float(np.mean(np.array(sim_g) >= obs_g)),
)

print('== 5. Other claim types ==')
c = pd.read_parquet('results/claims_all.parquet')
c = c[c.pc & c.hn & (c.sensitization_only != True) & c.symbol.isin(ge.index)]
med_all = gs.med_hn
fd = gs.frac_dep_hn


def tier(name, mask, direction='dep'):
    x = c[mask].drop_duplicates(['pmid', 'symbol'])
    if len(x) < 10:
        print('  ', name, 'n<10')
        return
    m = x.symbol.map(med_all)
    if direction == 'dep':
        obs = (m < -0.5).mean()
        nm, nci, _ = matched_null(x.symbol, med_all)
        print(
            f'  {name}: n={len(x)} genes={x.symbol.nunique()} dependency {obs:.3f} | matched '
            f'null {nm:.3f} {np.round(nci, 3)} | ratio {obs / nm:.2f}'
        )
        out['tier_' + name] = dict(n=len(x), obs=float(obs), null=nm, null_ci=nci)
    else:
        obs = (m > 0.2).mean()
        nm, nci, _ = matched_null(x.symbol, med_all, thr=0.2, less=False)
        obsd = (m < -0.5).mean()
        print(
            f'  {name}: n={len(x)} genes={x.symbol.nunique()} CRISPR KO increases fitness (>0.2) '
            f'{obs:.3f} | matched null {nm:.3f} {np.round(nci, 3)} | (is a dependency: {obsd:.3f}'
            ')'
        )
        out['tier_' + name] = dict(
            n=len(x),
            obs=float(obs),
            null=nm,
            null_ci=nci,
            dep=float(obsd),
        )


GEN = c.genetic_lof
tier('genetic LOF, growth decreased (in vitro or in vivo)', GEN & c.growth_dep_claim)
tier('genetic LOF, apoptosis increased (any)', GEN & c.dep_claim & ~c.growth_dep_claim)
tier(
    'inhibitor/antibody LOF, growth decreased',
    c.perturbation.isin(['inhibitor', 'antibody']) & (c.direction == 'LOF') & c.growth_dep_claim,
)
tier(
    'miRNA-mediated target, growth decreased',
    (c.perturbation == 'mirna_mediated') & c.growth_dep_claim,
)
tier(
    'GOF (overexpression) increases growth',
    (
        (c.direction == 'GOF')
        & c.phenotype.isin(['proliferation', 'viability', 'colony_formation', 'xenograft_growth', 'growth_other', 'cell_cycle'])
        & (c.effect == 'increased')
    ),
)
tier(
    'unspecified "promotes proliferation"',
    (c.direction == 'unclear') & (c.effect == 'increased') & (c.phenotype != 'apoptosis'),
)
tier(
    'genetic LOF increases growth (suppressor claim)',
    (
        GEN
        & c.sup_claim
        & c.phenotype.isin(['proliferation', 'viability', 'colony_formation', 'xenograft_growth', 'growth_other'])
    ),
    'sup',
)
tier(
    'GOF decreases growth (suppressor claim)',
    (
        (c.direction == 'GOF')
        & (c.effect == 'decreased')
        & c.phenotype.isin(['proliferation', 'viability', 'colony_formation', 'xenograft_growth', 'growth_other'])
    ),
    'sup',
)
nl = c[GEN & c.null_claim].drop_duplicates(['pmid', 'symbol'])
print(
    '  genetic LOF "no change" claims: n=%d ; share of all genetic-LOF growth claims: %.4f'
    % (
        len(nl),
        len(nl) / max(1, len(c[GEN & (c.growth_dep_claim | c.sup_claim | c.null_claim)].drop_duplicates(['pmid', 'symbol']))),
    )
)
PG_all = pd.read_parquet('results/claims_primary.parquet')
ap_only = PG_all[
    PG_all.dep_apop & ~PG_all.dep & ~PG_all.sup & ~PG_all.null & PG_all.symbol.isin(ge.index)
]
ap_only_obs = float((ap_only.symbol.map(med_all) < -0.5).mean())
ap_only_nm, ap_only_nci, _ = matched_null(ap_only.symbol, med_all)
out['tier_genetic LOF, apoptosis increased only'] = dict(
    n=int(len(ap_only)),
    obs=ap_only_obs,
    null=ap_only_nm,
    null_ci=ap_only_nci,
)
ap_any = c[GEN & (c.dep_claim & ~c.growth_dep_claim)].drop_duplicates(['pmid', 'symbol'])
ap_any_nce = ap_any[~ap_any.symbol.map(gs.common_essential).fillna(False)]
print(
    '  strictly apoptosis-only paper x gene pairs (no '
    'growth/viability/colony/cell-cycle/xenograft record): n_all='
    f'{int((PG_all.dep_apop & ~PG_all.dep & ~PG_all.sup & ~PG_all.null).sum())}, in_screen='
    f'{len(ap_only)}, dependency {ap_only_obs:.3f} vs matched {ap_only_nm:.3f} '
    f'{np.round(ap_only_nci, 3)} (ratio {ap_only_obs / ap_only_nm:.2f}); among {len(ap_any)} '
    'pairs with an apoptosis-increase line, non-common-essential dependency '
    f'{(ap_any_nce.symbol.map(med_all) < -0.5).mean():.3f}'
)
out['null_claims'] = dict(n=int(len(nl)))

print(
    '== 6. Excess dependency bounds (observed minus expression-matched baseline) & '
    'CRISPR-or-RNAi union benchmark =='
)
rng_bounds = np.random.default_rng(20261127)


def _excess_bounds(sub_df, pool_mask=None, B=3000):
    if pool_mask is not None:
        pool_g = allg[pool_mask]
        dq_loc = pd.qcut(pool_g.expr_med_hn.rank(method='first'), 20, labels=False)
        bins_loc = {b: pool_g.index[dq_loc == b].values for b in range(20)}
    else:
        pool_g = allg
        dq_loc = dq
        bins_loc = bins
    bin_rate = {b: float((pool_g.med_hn.loc[bins_loc[b]] < -0.5).mean()) for b in range(20)}
    sub = sub_df[sub_df.symbol.isin(dq_loc.index)].copy()
    sub['obs_hit'] = (sub.med_hn < -0.5).astype(float)
    sub['exp_null'] = [bin_rate[int(dq_loc.loc[g])] for g in sub.symbol]
    obs_m = float(sub.obs_hit.mean())
    exp_m = float(sub.exp_null.mean())
    diff = obs_m - exp_m
    ug_b = sub.symbol.unique()
    by_g = {
        g: (sub.loc[sub.symbol == g, 'obs_hit'].values, sub.loc[sub.symbol == g, 'exp_null'].values)
        for g in ug_b
    }
    diffs = []
    for _ in range(B):
        sp = rng_bounds.choice(ug_b, len(ug_b), replace=True)
        o_s = sum(by_g[g][0].sum() for g in sp)
        e_s = sum(by_g[g][1].sum() for g in sp)
        n_s = sum(len(by_g[g][0]) for g in sp)
        diffs.append((o_s - e_s) / n_s)
    lo_c, hi_c = [float(x) for x in np.quantile(diffs, [0.025, 0.975])]
    return dict(n=int(len(sub)), obs=obs_m, null=exp_m, diff=diff, cluster_ci=[lo_c, hi_c])


ex_all = _excess_bounds(dep, None)
ex_nce = _excess_bounds(nce, ~allg.common_essential)
ex_sp = _excess_bounds(dep[dep.symbol.map(p_counts) == 1], None)
ex_sp_nce = _excess_bounds(nce[nce.symbol.map(p_counts) == 1], ~allg.common_essential)
sub_lm_b = dep[dep.eff_named.notna()].copy()
lm_exp = [
    float(
        (ge.loc[bins[int(dq.loc[r.symbol])], [i for i in r.dm_any if i in ge.columns]].mean(1) < -0.5).mean(),
    )
    for _, r in sub_lm_b.iterrows()
]
sub_lm_b['obs_hit'] = (sub_lm_b.eff_named < -0.5).astype(float)
sub_lm_b['exp_null'] = lm_exp
ug_lm = sub_lm_b.symbol.unique()
by_glm = {
    g: (
        sub_lm_b.loc[sub_lm_b.symbol == g, 'obs_hit'].values,
        sub_lm_b.loc[sub_lm_b.symbol == g, 'exp_null'].values,
    )
    for g in ug_lm
}
diffs_lm = [
    (sum(by_glm[g][0].sum() for g in sp) - sum(by_glm[g][1].sum() for g in sp)) / sum(len(by_glm[g][0]) for g in sp)
    for sp in (rng_bounds.choice(ug_lm, len(ug_lm), replace=True) for _ in range(3000))
]
ex_lm = dict(
    n=int(len(sub_lm_b)),
    obs=float(sub_lm_b.obs_hit.mean()),
    null=float(sub_lm_b.exp_null.mean()),
    diff=float(sub_lm_b.obs_hit.mean() - sub_lm_b.exp_null.mean()),
    cluster_ci=[float(x) for x in np.quantile(diffs_lm, [0.025, 0.975])],
)
for k_lbl, d_ex in [
    ('all claims (72-line median)', ex_all),
    ('line-matched claims (named lines)', ex_lm),
    ('non-common-essential claims (median)', ex_nce),
    ('single-paper claims (median)', ex_sp),
    ('single-paper non-CE claims (median)', ex_sp_nce),
]:
    print(
        f"  excess {k_lbl}: n={d_ex['n']} diff {d_ex['diff'] * 100:+.2f} pp (gene-cluster 95% CI "
        f"[{d_ex['cluster_ci'][0] * 100:+.2f}, {d_ex['cluster_ci'][1] * 100:+.2f} pp])"
    )
d2_med_u = d2.median(1).dropna()
pool_u = allg[allg.index.isin(d2_med_u.index)].copy()
pool_u['union_dep'] = ((pool_u.med_hn < -0.5) | (d2_med_u.reindex(pool_u.index) < -0.5)).astype(
    float,
)
dq_u = pd.qcut(pool_u.expr_med_hn.rank(method='first'), 20, labels=False)
p_bin_u = {b: float(pool_u.union_dep[dq_u == b].mean()) for b in range(20)}
sub_u = dep[dep.symbol.isin(pool_u.index)].copy()
obs_u = float(pool_u.loc[sub_u.symbol, 'union_dep'].mean())
obs_u_ci = ci(int(pool_u.loc[sub_u.symbol, 'union_dep'].sum()), len(sub_u))
vc_u = dq_u.loc[sub_u.symbol].astype(int).value_counts()
sim_u = (
    sum(rng_bounds.binomial(int(cnt), p_bin_u[int(b)], size=3000) for b, cnt in vc_u.items()) / len(sub_u)
)
null_u = float(np.mean(sim_u))
null_u_ci = [float(x) for x in np.quantile(sim_u, [0.025, 0.975])]
pool_unce = pool_u[~pool_u.common_essential]
dq_unce = pd.qcut(pool_unce.expr_med_hn.rank(method='first'), 20, labels=False)
p_bin_unce = {b: float(pool_unce.union_dep[dq_unce == b].mean()) for b in range(20)}
sub_unce = sub_u[sub_u.common_ess != True]
obs_unce = float(pool_unce.loc[sub_unce.symbol, 'union_dep'].mean())
obs_unce_ci = ci(int(pool_unce.loc[sub_unce.symbol, 'union_dep'].sum()), len(sub_unce))
vc_unce = dq_unce.loc[sub_unce.symbol].astype(int).value_counts()
sim_unce = (
    sum(rng_bounds.binomial(int(cnt), p_bin_unce[int(b)], size=3000) for b, cnt in vc_unce.items()) / len(sub_unce)
)
null_unce = float(np.mean(sim_unce))
null_unce_ci = [float(x) for x in np.quantile(sim_unce, [0.025, 0.975])]
sub_usp = sub_u[sub_u.symbol.map(p_counts) == 1]
vc_usp = dq_u.loc[sub_usp.symbol].astype(int).value_counts()
obs_usp = float(pool_u.loc[sub_usp.symbol, 'union_dep'].mean())
sim_usp = (
    sum(rng_bounds.binomial(int(cnt), p_bin_u[int(b)], size=3000) for b, cnt in vc_usp.items()) / len(sub_usp)
)
print(
    f'  CRISPR-or-RNAi union (both-covered, n={len(sub_u)}): obs {obs_u:.3f} '
    f'{np.round(obs_u_ci, 3)} vs matched {null_u:.3f} {np.round(null_u_ci, 3)} (ratio '
    f'{obs_u / null_u:.2f}); non-common-essential (n={len(sub_unce)}): {obs_unce:.3f} '
    f'{np.round(obs_unce_ci, 3)} vs {null_unce:.3f} {np.round(null_unce_ci, 3)} (ratio '
    f'{obs_unce / null_unce:.2f}); single-paper (n={len(sub_usp)}): {obs_usp:.3f} vs '
    f'{np.mean(sim_usp):.3f} {np.round(np.quantile(sim_usp, [0.025, 0.975]), 3)}'
)
out['excess_bounds'] = dict(
    all_med=ex_all,
    line_matched=ex_lm,
    non_ce_med=ex_nce,
    single_paper_med=ex_sp,
    single_paper_non_ce_med=ex_sp_nce,
)
out['union_crispr_rnai'] = dict(
    n=int(len(sub_u)),
    obs=obs_u,
    obs_ci=obs_u_ci,
    null=null_u,
    null_ci=null_u_ci,
    n_nce=int(len(sub_unce)),
    obs_nce=obs_unce,
    obs_nce_ci=obs_unce_ci,
    null_nce=null_unce,
    null_nce_ci=null_unce_ci,
    n_sp=int(len(sub_usp)),
    obs_sp=obs_usp,
    null_sp=float(np.mean(sim_usp)),
    null_sp_ci=[float(x) for x in np.quantile(sim_usp, [0.025, 0.975])],
)

print('== 7. Published directional reporting distribution across screen-covered growth pairs ==')
rng_dir = np.random.default_rng(20261123)
pg_gr = PG_all[PG_all.symbol.isin(ge.index) & (PG_all.dep | PG_all.sup | PG_all.null)].copy()
pg_gr['is_dep'] = pg_gr.symbol.map(med_all) < -0.5
pg_gr['is_ce'] = pg_gr.symbol.map(gs.common_essential).fillna(False)


def _calc_dir(sub_p):
    dy = sub_p[sub_p.is_dep]
    dn = sub_p[~sub_p.is_dep]
    k_dd = int(dy.dep.sum())
    n_d = int(len(dy))
    k_dn = int(dn.dep.sum())
    n_n = int(len(dn))
    k_up_n = int((dn.sup & ~dn.dep).sum())
    k_nu_n = int((dn.null & ~dn.dep & ~dn.sup).sum())
    return dict(
        n=int(len(sub_p)),
        n_dep_pairs=n_d,
        k_down_dep=k_dd,
        p_down_dep=float(k_dd / n_d),
        n_nondep_pairs=n_n,
        k_down_nondep=k_dn,
        p_down_nondep=float(k_dn / n_n),
        k_sup_only_nondep=k_up_n,
        p_sup_only_nondep=float(k_up_n / n_n),
        k_null_only_nondep=k_nu_n,
        p_null_only_nondep=float(k_nu_n / n_n),
    )


dr_all = _calc_dir(pg_gr)
dr_iv = _calc_dir(pg_gr[pg_gr.invitro])
dr_nce = _calc_dir(pg_gr[~pg_gr.is_ce])
sup_o = pg_gr[pg_gr.sup & ~pg_gr.dep]
nul_o = pg_gr[pg_gr.null & ~pg_gr.dep & ~pg_gr.sup]
cb_sup = dq.reindex(sup_o.symbol).dropna().astype(int).values
p_bin_sup = {b: float((allg.med_hn.loc[bins[b]] < -0.5).mean()) for b in range(20)}
vc_sup = pd.Series(cb_sup).value_counts().sort_index()
sim_sup_o = (
    sum(rng_dir.binomial(int(cnt), p_bin_sup[int(b)], size=3000) for b, cnt in vc_sup.items()) / len(cb_sup)
)
sup_null_m = float(np.mean(sim_sup_o))
sup_null_ci = [float(x) for x in np.quantile(sim_sup_o, [0.025, 0.975])]
g_dir = pg_gr.groupby('symbol').agg(np_=('pmid', 'nunique'), d=('dep', 'any'), u=('sup', 'any'))
mg_dir = g_dir[g_dir.np_ >= 2]
n_opp = int((mg_dir.d & mg_dir.u).sum())
print(
    f"  published growth-readout pairs (n={dr_all['n']}): P(report down | CRISPR dep) = "
    f"{dr_all['k_down_dep']}/{dr_all['n_dep_pairs']} ({dr_all['p_down_dep']:.3f}), P(report down "
    f"| non-dep) = {dr_all['k_down_nondep']}/{dr_all['n_nondep_pairs']} ("
    f"{dr_all['p_down_nondep']:.3f}); among non-dep pairs, growth-increase-only = "
    f"{dr_all['k_sup_only_nondep']}/{dr_all['n_nondep_pairs']} ({dr_all['p_sup_only_nondep']:.3f}"
    f"), no-change-only = {dr_all['k_null_only_nondep']}/{dr_all['n_nondep_pairs']} ("
    f"{dr_all['p_null_only_nondep']:.3f}); in-vitro {dr_iv['p_down_dep']:.3f} vs "
    f"{dr_iv['p_down_nondep']:.3f}; non-common-essential {dr_nce['p_down_dep']:.3f} vs "
    f"{dr_nce['p_down_nondep']:.3f}"
)
print(
    f'  CRISPR dependency among growth-increase-only pairs: {int(sup_o.is_dep.sum())}/'
    f'{len(sup_o)} ({sup_o.is_dep.mean():.3f}) vs matched null {sup_null_m:.3f} '
    f'{np.round(sup_null_ci, 3)}; no-change-only pairs: {int(nul_o.is_dep.sum())}/{len(nul_o)} ('
    f'{nul_o.is_dep.mean():.3f}); opposite directions among >=2-paper genes: {n_opp}/'
    f'{len(mg_dir)} ({n_opp / len(mg_dir):.3f})'
)
out['published_direction'] = dict(
    all=dr_all,
    invitro=dr_iv,
    non_ce=dr_nce,
    sup_only_dep=dict(
        k=int(sup_o.is_dep.sum()),
        n=int(len(sup_o)),
        rate=float(sup_o.is_dep.mean()),
        null=sup_null_m,
        null_ci=sup_null_ci,
    ),
    null_only_dep=dict(k=int(nul_o.is_dep.sum()), n=int(len(nul_o)), rate=float(nul_o.is_dep.mean())),
    multi_gene_opposite=dict(k=n_opp, n=int(len(mg_dir)), rate=float(n_opp / len(mg_dir))),
)
json.dump(out, open('results/robustness.json', 'w'), indent=1)
