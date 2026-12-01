"""(a) How are claimed genes selected? TCGA tumor-vs-normal overexpression / adverse prognosis, and whether those
routes enrich for dependency. (b) CRISPR-defined selective HNSCC dependencies and their literature coverage.
(c) independent OSCC screens (Chai 2020 eLife)."""
import collections
import json

from scipy import stats
from sklearn.metrics import roc_auc_score
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

D = 'data/depmap/'
gs = pd.read_parquet(D + 'gene_summary.parquet')
tc = pd.read_parquet('data/tcga/gene_stats.parquet')
dep = pd.read_parquet('results/dep_claims_scored.parquet')
g = gs.join(tc, how='inner')
g = g[g.expr_med_hn.notna()]
claimed = dep.groupby('symbol').pmid.nunique()
g['n_claim_papers'] = claimed.reindex(g.index).fillna(0)
g['claimed'] = g.n_claim_papers > 0
g['up_T'] = (g.q_TN < 0.05) & (g.lfc_TN > 1)
g['adverse'] = (g.cox_p_OS < 0.05) & (g.cox_z_OS > 0)
g['dep'] = g.med_hn < -0.5
g['expressed'] = g.expr_med_hn > np.log2(6)
out = {}
print('genes', len(g), 'claimed', g.claimed.sum())


def orr(a, b):
    t = pd.crosstab(a, b)
    o, p = stats.fisher_exact(t)
    return (o, p, t.values.tolist())


E = g[g.expressed].copy()

print('\n(a) Selection of claimed genes (among genes expressed in HNSCC lines)')
for f in ['up_T', 'adverse']:
    o, p, t = orr(E.claimed, E[f])
    print(
        f'  claimed vs {f}: {E[f][E.claimed].mean():.3f} of claimed vs '
        f'{E[f][~E.claimed].mean():.3f} of unclaimed; OR {o:.2f}, P={p:.2e}'
    )
    out['sel_' + f] = dict(
        claimed=float(E[f][E.claimed].mean()),
        unclaimed=float(E[f][~E.claimed].mean()),
        OR=float(o),
        p=float(p),
    )
print(
    '  median TCGA log2FC T/N: claimed %.2f vs unclaimed %.2f; median Cox z: %.2f vs %.2f'
    % (
        E.lfc_TN[E.claimed].median(),
        E.lfc_TN[~E.claimed].median(),
        E.cox_z_OS[E.claimed].median(),
        E.cox_z_OS[~E.claimed].median(),
    )
)

print('\n    Does the selection route enrich for dependency? (expressed genes)')
for f in ['up_T', 'adverse']:
    o, p, t = orr(E[f], E.dep)
    print(
        f'  {f}: dependency {E.dep[E[f]].mean():.3f} (n={E[f].sum()}) vs '
        f'{E.dep[~E[f]].mean():.3f}; OR {o:.2f}, P={p:.2e}'
    )
    N = E[~E.common_essential]
    o2, p2, _ = orr(N[f], N.frac_dep_hn >= 0.2)
    print(
        '      selective dependency (non-common-essential, >=20% lines): '
        f'{(N.frac_dep_hn >= 0.2)[N[f]].mean():.3f} vs {(N.frac_dep_hn >= 0.2)[~N[f]].mean():.3f}'
        f'; OR {o2:.2f}, P={p2:.2e}'
    )
    out['route_' + f] = dict(
        dep=float(E.dep[E[f]].mean()),
        dep_not=float(E.dep[~E[f]].mean()),
        OR=float(o),
        p=float(p),
        sel_OR=float(o2),
        sel_p=float(p2),
    )
both = E.up_T & E.adverse
print(
    f'  up_T & adverse: n={both.sum()} dependency {E.dep[both].mean():.3f}; common-essential '
    f'{E.common_essential[both].mean():.3f}'
)
E2 = E.assign(
    dep_i=E.dep.astype(int),
    claimed_i=E.claimed.astype(int),
    p1_i=(E.n_claim_papers == 1).astype(int),
    p2_i=(E.n_claim_papers == 2).astype(int),
    p3_i=(E.n_claim_papers >= 3).astype(int),
    sel_i=((E.frac_dep_hn >= 0.2) & ~E.common_essential).astype(int),
    up_i=E.up_T.astype(int),
    adv_i=E.adverse.astype(int),
)
for y in ['dep_i', 'sel_i']:
    m = smf.logit(f'{y}~claimed_i+expr_med_hn+up_i+adv_i', E2).fit(disp=0)
    print(
        f'  logit {y}: claimed OR {np.exp(m.params.claimed_i):.2f} ['
        f"{np.exp(m.conf_int().loc['claimed_i', 0]):.2f}-"
        f"{np.exp(m.conf_int().loc['claimed_i', 1]):.2f}] P={m.pvalues.claimed_i:.3g}; up_T OR "
        f'{np.exp(m.params.up_i):.2f} P={m.pvalues.up_i:.2g}; adverse OR '
        f'{np.exp(m.params.adv_i):.2f} P={m.pvalues.adv_i:.2g}'
    )
    out['logit_' + y] = dict(
        OR=float(np.exp(m.params.claimed_i)),
        lo=float(np.exp(m.conf_int().loc['claimed_i', 0])),
        hi=float(np.exp(m.conf_int().loc['claimed_i', 1])),
        p=float(m.pvalues.claimed_i),
    )
ms = smf.logit('sel_i~p1_i+p2_i+p3_i+expr_med_hn+up_i+adv_i', E2).fit(disp=0)
print(
    '  logit sel_i by replication: 1 paper OR %.2f [%.2f-%.2f] P=%.3g; 2 papers OR %.2f '
    '[%.2f-%.2f] P=%.3g; >=3 papers OR %.2f [%.2f-%.2f] P=%.3g'
    % (
        np.exp(ms.params.p1_i),
        np.exp(ms.conf_int().loc['p1_i', 0]),
        np.exp(ms.conf_int().loc['p1_i', 1]),
        ms.pvalues.p1_i,
        np.exp(ms.params.p2_i),
        np.exp(ms.conf_int().loc['p2_i', 0]),
        np.exp(ms.conf_int().loc['p2_i', 1]),
        ms.pvalues.p2_i,
        np.exp(ms.params.p3_i),
        np.exp(ms.conf_int().loc['p3_i', 0]),
        np.exp(ms.conf_int().loc['p3_i', 1]),
        ms.pvalues.p3_i,
    )
)
out['logit_sel_by_papers'] = dict(
    p1_OR=float(np.exp(ms.params.p1_i)),
    p1_lo=float(np.exp(ms.conf_int().loc['p1_i', 0])),
    p1_hi=float(np.exp(ms.conf_int().loc['p1_i', 1])),
    p1_p=float(ms.pvalues.p1_i),
    p2_OR=float(np.exp(ms.params.p2_i)),
    p2_lo=float(np.exp(ms.conf_int().loc['p2_i', 0])),
    p2_hi=float(np.exp(ms.conf_int().loc['p2_i', 1])),
    p2_p=float(ms.pvalues.p2_i),
    p3_OR=float(np.exp(ms.params.p3_i)),
    p3_lo=float(np.exp(ms.conf_int().loc['p3_i', 0])),
    p3_hi=float(np.exp(ms.conf_int().loc['p3_i', 1])),
    p3_p=float(ms.pvalues.p3_i),
)
print(
    '  AUC of "number of claiming papers" for dependency among expressed genes: %.3f ; for '
    'selective dependency: %.3f ; AUC of expression alone: %.3f'
    % (
        roc_auc_score(E.dep, E.n_claim_papers),
        roc_auc_score(E2.sel_i, E.n_claim_papers),
        roc_auc_score(E.dep, E.expr_med_hn),
    )
)
out['auc'] = dict(
    dep=float(roc_auc_score(E.dep, E.n_claim_papers)),
    sel=float(roc_auc_score(E2.sel_i, E.n_claim_papers)),
    expr=float(roc_auc_score(E.dep, E.expr_med_hn)),
)

print('\n(b) Selective HNSCC dependencies and literature coverage')
S = g[~g.common_essential & (g.frac_dep_hn >= 0.25)].copy()
S['hn_specific'] = S.frac_dep_hn - S.frac_dep_nonhn
ents = json.load(open('data/pubtator_entities.json'))
_e = pd.read_csv(D + 'entrez2symbol.csv', dtype=str)
e2s = dict(zip(_e.iloc[:, 0], _e.symbol))
cnt = collections.Counter()
for p, e in ents.items():
    for s in set(e2s.get(str(i).split(';')[0]) for i in e['genes'].values()):
        if s:
            cnt[s] += 1
g['n_corpus_abs'] = pd.Series(cnt, dtype=float).reindex(g.index).fillna(0)
S['n_corpus_abs'] = g.n_corpus_abs.reindex(S.index)
S['n_claim_papers'] = g.n_claim_papers.reindex(S.index)
av_s = pd.read_parquet(D + 'hn_screen_Avana.parquet')
ky_s = pd.read_parquet(D + 'hn_screen_KY.parquet')
S['frac_dep_Avana'] = (av_s < -0.5).mean(1).reindex(S.index)
S['frac_dep_KY'] = (ky_s < -0.5).mean(1).reindex(S.index)
S['both_libs_ge25'] = (S.frac_dep_Avana >= 0.25) & (S.frac_dep_KY >= 0.25)
g2p_df = pd.read_csv(
    'data/ref/human_gene2pubmed_counts.tsv',
    sep='\t',
    names=['entrez', 'n_all_pubmed'],
    dtype={'entrez': str, 'n_all_pubmed': int},
)
sym2pm = (
    _e.rename(columns={_e.columns[0]: 'entrez'})
    .merge(g2p_df, on='entrez', how='left')
    .fillna({'n_all_pubmed': 0})
    .groupby('symbol')
)[
    'n_all_pubmed'
].max()
S['n_all_pubmed'] = sym2pm.reindex(S.index).fillna(0).astype(int)

print(
    '  selective dependencies (non-common-essential, dependent in >=25% of 72 HNSCC lines): '
    f'{len(S)}; with >=1 LOF-growth claim paper: {(S.n_claim_papers > 0).sum()} ('
    f'{(S.n_claim_papers > 0).mean():.3f}); never mentioned in any corpus abstract: '
    f'{(S.n_corpus_abs == 0).sum()} ({(S.n_corpus_abs == 0).mean():.3f})'
)
c_never = int(((S.n_corpus_abs == 0) & (S.n_claim_papers == 0)).sum())
c_ment = int(((S.n_corpus_abs > 0) & (S.n_claim_papers == 0)).sum())
c_clm = int((S.n_claim_papers > 0).sum())
unm_S = S[(S.n_corpus_abs == 0) & (S.n_claim_papers == 0)]
print(
    f'  mutually exclusive coverage of {len(S)} selective dependencies: never mentioned & no '
    f'claim {c_never} ({c_never / len(S):.3f}; TCGA up_T: {int(unm_S.up_T.sum())}/{c_never} = '
    f'{unm_S.up_T.mean():.3f}); mentioned without claim {c_ment} ({c_ment / len(S):.3f}); with '
    f'>=1 LOF-growth claim {c_clm} ({c_clm / len(S):.3f})'
)
S_both = S[S.both_libs_ge25]
cb_never = int(((S_both.n_corpus_abs == 0) & (S_both.n_claim_papers == 0)).sum())
cb_ment = int(((S_both.n_corpus_abs > 0) & (S_both.n_claim_papers == 0)).sum())
cb_clm = int((S_both.n_claim_papers > 0).sum())
print(
    '  cross-library replication (>=25% independently in both Broad Avana [55 lines] and Sanger '
    f'KY [32 lines]): {len(S_both)}/{len(S)} ({len(S_both) / len(S):.3f}; >0% in both: '
    f'{int(((S.frac_dep_Avana > 0) & (S.frac_dep_KY > 0)).sum())}/{len(S)}); mutually exclusive '
    f'coverage among {len(S_both)}: never mentioned & no claim {cb_never} ('
    f'{cb_never / len(S_both):.3f}), mentioned without claim {cb_ment} ('
    f'{cb_ment / len(S_both):.3f}), with >=1 claim {cb_clm} ({cb_clm / len(S_both):.3f})'
)
q25_pm, med_pm, q75_pm = [float(x) for x in np.quantile(unm_S.n_all_pubmed, [0.25, 0.5, 0.75])]
print(
    f'  pan-biomedical NCBI gene2pubmed articles among {c_never} HNSCC-unmentioned selective '
    f'dependencies: median {med_pm:.1f} (IQR {q25_pm:.1f}-{q75_pm:.1f}, min '
    f'{int(unm_S.n_all_pubmed.min())}, max {int(unm_S.n_all_pubmed.max())}; >10 papers: '
    f'{int((unm_S.n_all_pubmed > 10).sum())}/{c_never} = {(unm_S.n_all_pubmed > 10).mean():.3f})'
)
S_out = S.sort_values('hn_specific', ascending=False)[
    [
        'med_hn', 'frac_dep_hn', 'frac_dep_Avana', 'frac_dep_KY', 'both_libs_ge25',
        'frac_dep_nonhn', 'hn_specific', 'expr_med_hn', 'lfc_TN', 'n_claim_papers',
        'n_corpus_abs', 'n_all_pubmed'
    ]
].copy()
for col_r in [
    'med_hn', 'frac_dep_hn', 'frac_dep_Avana', 'frac_dep_KY', 'frac_dep_nonhn', 'hn_specific',
    'expr_med_hn', 'lfc_TN'
]:
    S_out[col_r] = S_out[col_r].round(3)
S_out['n_claim_papers'] = S_out['n_claim_papers'].astype(int)
S_out['n_corpus_abs'] = S_out['n_corpus_abs'].astype(int)
S_out['n_all_pubmed'] = S_out['n_all_pubmed'].astype(int)
S_out.to_csv('results/selective_dependencies.csv')
top = S.sort_values('hn_specific', ascending=False).head(30)

print(
    (
        top[
            [
                'med_hn', 'frac_dep_hn', 'frac_dep_Avana', 'frac_dep_KY', 'frac_dep_nonhn',
                'n_claim_papers', 'n_corpus_abs', 'n_all_pubmed'
            ]
        ]
        .round(2)
        .to_string()
    ),
)
out['selective'] = dict(
    n=len(S),
    claimed=c_clm,
    never_mentioned=int((S.n_corpus_abs == 0).sum()),
    never_mentioned_no_claim=c_never,
    never_mentioned_up_T=int(unm_S.up_T.sum()),
    mentioned_no_claim=c_ment,
    both_libs_ge25=int(len(S_both)),
    both_libs_never_mentioned_no_claim=cb_never,
    both_libs_mentioned_no_claim=cb_ment,
    both_libs_claimed=cb_clm,
    unmentioned_all_pubmed_median=med_pm,
    unmentioned_all_pubmed_iqr=[q25_pm, q75_pm],
)
print(
    '  literature attention (claims) goes to: dependencies %.3f, of which common-essential '
    '%.3f; non-dependencies %.3f'
    % (
        g.dep[g.claimed].mean(),
        (g.dep & g.common_essential)[g.claimed].mean(),
        1 - g.dep[g.claimed].mean(),
    )
)
print(
    '  Spearman(n corpus abstracts, fraction of HNSCC lines dependent) among expressed genes: '
    'rho=%.3f'
    % stats.spearmanr(g.n_corpus_abs[g.expressed], g.frac_dep_hn[g.expressed]).statistic
)

print('\n(c) Independent OSCC CRISPR screens (Chai 2020, 21 OSCC lines)')
s2 = pd.read_excel('data/chai2020/supp2.xlsx', header=None, skiprows=3)
core = set(s2[4].dropna().astype(str))
s5 = pd.read_excel('data/chai2020/supp5.xlsx', header=None, skiprows=3)
ctx = set(
    x.strip()
    for x in s5.values.ravel() if isinstance(x, str) and (not x.strip().startswith('*')) and (len(x.strip()) < 25)
)
allg_c = gs[gs.expr_med_hn.notna()]
dq_c = pd.qcut(allg_c.expr_med_hn.rank(method='first'), 20, labels=False)
bins_c = {b: allg_c.index[dq_c == b].values for b in range(20)}
rng_chai = np.random.default_rng(320)
cg = dep.symbol
cb_c = dq_c.reindex(cg).dropna().astype(int).values
sim_ctx = [
    pd.Index([rng_chai.choice(bins_c[b]) for b in cb_c]).isin(ctx).mean()
    for _ in range(3000)
]
ug_c = dep.symbol.drop_duplicates()
cb_ug = dq_c.reindex(ug_c).dropna().astype(int).values
sim_ug = [
    pd.Index([rng_chai.choice(bins_c[b]) for b in cb_ug]).isin(ctx).mean()
    for _ in range(3000)
]
print(
    f'  prior core fitness compilation {len(core)}; Chai 21-line context-specific fitness genes '
    f'{len(ctx)} (mapped in DepMap: {len(ctx & set(allg_c.index))})'
)
print(
    '  claims in Chai context-specific fitness genes: %.3f (n=%d) vs expression-matched random '
    '%.3f [%.3f-%.3f] (ratio %.2f, P=%.4f)'
    % (
        cg.isin(ctx).mean(),
        len(cg),
        np.mean(sim_ctx),
        *np.quantile(sim_ctx, [0.025, 0.975]),
        cg.isin(ctx).mean() / np.mean(sim_ctx),
        np.mean(np.array(sim_ctx) >= cg.isin(ctx).mean()),
    )
)
print(
    '  unique claimed genes in Chai context-specific list: %.3f (n=%d) vs expression-matched '
    'random %.3f [%.3f-%.3f] (ratio %.2f, P=%.4f)'
    % (
        ug_c.isin(ctx).mean(),
        len(ug_c),
        np.mean(sim_ug),
        *np.quantile(sim_ug, [0.025, 0.975]),
        ug_c.isin(ctx).mean() / np.mean(sim_ug),
        np.mean(np.array(sim_ug) >= ug_c.isin(ctx).mean()),
    )
)
out['chai'] = dict(
    n_ctx=len(ctx),
    n_ctx_mapped=len(ctx & set(allg_c.index)),
    claims_ctx=float(cg.isin(ctx).mean()),
    null_ctx=float(np.mean(sim_ctx)),
    null_ctx_ci=[float(a) for a in np.quantile(sim_ctx, [0.025, 0.975])],
    genes_ctx=float(ug_c.isin(ctx).mean()),
    genes_null_ctx=float(np.mean(sim_ug)),
    genes_null_ctx_ci=[float(a) for a in np.quantile(sim_ug, [0.025, 0.975])],
)
g.to_parquet('results/gene_table.parquet')
json.dump(out, open('results/selection_coverage.json', 'w'), indent=1)
