"""Export CSV and JSON summary inputs from results/ and data/ into results/fig_data/
for 20_publication_figures.R."""
import json
import pathlib

from scipy import stats
import numpy as np
import pandas as pd

P = pathlib.Path(__file__).resolve().parents[1]
OUT = P / 'results' / 'fig_data'
OUT.mkdir(parents=True, exist_ok=True)


def wilson_ci(k, n):
    lo, hi = stats.binomtest(int(round(k)), int(n)).proportion_ci(method='wilson')
    return (float(lo), float(hi))


def main() -> None:
    dep = pd.read_parquet(P / 'results/dep_claims_scored.parquet')
    gs = pd.read_parquet(P / 'data/depmap/gene_summary.parquet')
    main_j = json.loads((P / 'results/concordance_main.json').read_text())
    rob = json.loads((P / 'results/robustness.json').read_text())
    st = pd.read_csv(P / 'results/strata.csv').set_index('stratum')
    sens = json.loads((P / 'results/sensitivity.json').read_text())
    sel = json.loads((P / 'results/selection_coverage.json').read_text())
    ds = pd.read_csv(P / 'results/design_simulation.csv')
    vr = json.loads((P / 'results/virtual_replication.json').read_text())
    gt = pd.read_parquet(P / 'results/gene_table.parquet')
    rng = np.random.default_rng(1)
    allg = gs[gs.expr_med_hn.notna()]
    dq = pd.qcut(allg.expr_med_hn.rank(method='first'), 20, labels=False)
    bins_v = {b: allg.index[dq == b].values for b in range(20)}
    x_clm = dep.med_hn.dropna().values
    m_rnd = allg.med_hn.loc[
        [
            rng.choice(bins_v[int(b)])
            for b in dq.reindex(dep.symbol).dropna().values
            for _ in range(20)
        ]
    ].dropna().values
    ce_vals = gs.med_hn[gs.common_essential].dropna().values
    edges = np.linspace(-4.0, 0.6, 67)
    rows_1a = []
    for grp, arr in [
        ('Common-essential', ce_vals),
        ('Claimed genes', x_clm),
        ('Matched random', m_rnd),
    ]:
        dens, _ = np.histogram(arr, bins=edges, density=True)
        for lo_e, hi_e, d_v in zip(edges[:-1], edges[1:], dens):
            rows_1a.append(
                {
                    'group': grp,
                    'xmin': lo_e,
                    'xmax': hi_e,
                    'xmid': 0.5 * (lo_e + hi_e),
                    'density': d_v,
                },
            )
    pd.DataFrame(rows_1a).to_csv(OUT / 'fig1a_hist.csv', index=False)
    nce = rob['selective']
    items_1b = [
        (
            'CRISPR, 72 HNSCC (median)',
            main_j['obs_med'],
            wilson_ci(main_j['obs_med'] * main_j['n_claims'], main_j['n_claims']),
            main_j['null_med'],
            main_j['null_med_ci'],
        ),
        (
            'CRISPR, named line (n=700)',
            main_j['obs_line'],
            wilson_ci(main_j['obs_line'] * main_j['n_linematched'], main_j['n_linematched']),
            main_j['null_line'],
            main_j['null_line_ci'],
        ),
        ('CRISPR, non-CE (n=1,411)', nce['obs'], nce['obs_ci'], nce['null'], nce['null_ci']),
        (
            'Broad Avana (55 lines)',
            rob['lib_Avana']['obs'],
            wilson_ci(rob['lib_Avana']['obs'] * rob['lib_Avana']['n'], rob['lib_Avana']['n']),
            rob['lib_Avana']['null'],
            rob['lib_Avana']['null_ci'],
        ),
        (
            'Sanger KY (32 lines)',
            rob['lib_KY']['obs'],
            wilson_ci(rob['lib_KY']['obs'] * rob['lib_KY']['n'], rob['lib_KY']['n']),
            rob['lib_KY']['null'],
            rob['lib_KY']['null_ci'],
        ),
        (
            'RNAi DEMETER2 (18 lines)',
            rob['rnai']['obs'],
            wilson_ci(rob['rnai']['obs'] * rob['rnai']['n'], rob['rnai']['n']),
            rob['rnai']['null'],
            rob['rnai']['null_ci'],
        ),
    ]
    rows_1b = []
    for idx, (lbl, o, oci, nu, nci) in enumerate(items_1b):
        rows_1b.append(
            {
                'order': len(items_1b) - idx,
                'benchmark': lbl,
                'series': 'Published claims',
                'pct': o * 100,
                'lo': oci[0] * 100,
                'hi': oci[1] * 100,
            },
        )
        rows_1b.append(
            {
                'order': len(items_1b) - idx,
                'benchmark': lbl,
                'series': 'Matched random',
                'pct': nu * 100,
                'lo': nci[0] * 100,
                'hi': nci[1] * 100,
            },
        )
    pd.DataFrame(rows_1b).to_csv(OUT / 'fig1b_benchmarks.csv', index=False)
    inh = rob['tier_inhibitor/antibody LOF, growth decreased']
    inh_lo, inh_hi = wilson_ci(inh['obs'] * inh['n'], inh['n'])
    items_1c = [
        (
            'Single-paper gene (n=785)',
            st.loc['gene claimed by 1 paper', 'obs'],
            st.loc['gene claimed by 1 paper', 'lo'],
            st.loc['gene claimed by 1 paper', 'hi'],
            st.loc['gene claimed by 1 paper', 'null'],
            st.loc['gene claimed by 1 paper', 'null_lo'],
            st.loc['gene claimed by 1 paper', 'null_hi'],
        ),
        (
            '>=3 papers (n=546)',
            st.loc['gene claimed by >=3 papers', 'obs'],
            st.loc['gene claimed by >=3 papers', 'lo'],
            st.loc['gene claimed by >=3 papers', 'hi'],
            st.loc['gene claimed by >=3 papers', 'null'],
            st.loc['gene claimed by >=3 papers', 'null_lo'],
            st.loc['gene claimed by >=3 papers', 'null_hi'],
        ),
        (
            'Inhibitor/Ab target (n=437)',
            inh['obs'],
            inh_lo,
            inh_hi,
            inh['null'],
            inh['null_ci'][0],
            inh['null_ci'][1],
        ),
        (
            'High-cited journal (n=550)',
            st.loc['journal citedness: high tertile', 'obs'],
            st.loc['journal citedness: high tertile', 'lo'],
            st.loc['journal citedness: high tertile', 'hi'],
            st.loc['journal citedness: high tertile', 'null'],
            st.loc['journal citedness: high tertile', 'null_lo'],
            st.loc['journal citedness: high tertile', 'null_hi'],
        ),
        (
            'In vitro + in vivo (n=428)',
            st.loc['in vitro + in vivo', 'obs'],
            st.loc['in vitro + in vivo', 'lo'],
            st.loc['in vitro + in vivo', 'hi'],
            st.loc['in vitro + in vivo', 'null'],
            st.loc['in vitro + in vivo', 'null_lo'],
            st.loc['in vitro + in vivo', 'null_hi'],
        ),
        (
            'Explicit reagent (n=672)',
            st.loc['explicit reagent (siRNA/shRNA/CRISPR)', 'obs'],
            st.loc['explicit reagent (siRNA/shRNA/CRISPR)', 'lo'],
            st.loc['explicit reagent (siRNA/shRNA/CRISPR)', 'hi'],
            st.loc['explicit reagent (siRNA/shRNA/CRISPR)', 'null'],
            st.loc['explicit reagent (siRNA/shRNA/CRISPR)', 'null_lo'],
            st.loc['explicit reagent (siRNA/shRNA/CRISPR)', 'null_hi'],
        ),
    ]
    rows_1c = []
    for idx, (lbl, o, lo, hi, nu, nlo, nhi) in enumerate(items_1c):
        rows_1c.append(
            {
                'order': len(items_1c) - idx,
                'stratum': lbl,
                'series': 'Published claims',
                'pct': o * 100,
                'lo': lo * 100,
                'hi': hi * 100,
            },
        )
        rows_1c.append(
            {
                'order': len(items_1c) - idx,
                'stratum': lbl,
                'series': 'Matched random',
                'pct': nu * 100,
                'lo': nlo * 100,
                'hi': nhi * 100,
            },
        )
    pd.DataFrame(rows_1c).to_csv(OUT / 'fig1c_subgroups.csv', index=False)
    E_gt = gt[gt.expressed]
    n_cl_tcga = int(E_gt.claimed.sum())
    n_un_tcga = int((~E_gt.claimed).sum())
    rows_2a = [
        {
            'idx': 1,
            'feature': 'Tumor overexpression\n(log2FC > 1, q < 0.05)',
            'group': f'Claimed (n={n_cl_tcga:,})',
            'pct': sel['sel_up_T']['claimed'] * 100,
            'or_txt': f"OR = {sel['sel_up_T']['OR']:.2f}",
        },
        {
            'idx': 1,
            'feature': 'Tumor overexpression\n(log2FC > 1, q < 0.05)',
            'group': f'Unclaimed (n={n_un_tcga:,})',
            'pct': sel['sel_up_T']['unclaimed'] * 100,
            'or_txt': f"OR = {sel['sel_up_T']['OR']:.2f}",
        },
        {
            'idx': 2,
            'feature': 'Adverse OS association\n(Cox z > 0, P < 0.05)',
            'group': f'Claimed (n={n_cl_tcga:,})',
            'pct': sel['sel_adverse']['claimed'] * 100,
            'or_txt': f"OR = {sel['sel_adverse']['OR']:.2f}",
        },
        {
            'idx': 2,
            'feature': 'Adverse OS association\n(Cox z > 0, P < 0.05)',
            'group': f'Unclaimed (n={n_un_tcga:,})',
            'pct': sel['sel_adverse']['unclaimed'] * 100,
            'or_txt': f"OR = {sel['sel_adverse']['OR']:.2f}",
        },
    ]
    pd.DataFrame(rows_2a).to_csv(OUT / 'fig2a_tcga_selection.csv', index=False)
    both_mask = E_gt.up_T & E_gt.adverse
    both_rate = float(E_gt.dep[both_mask].mean()) * 100
    both_not = float(E_gt.dep[~both_mask].mean()) * 100
    both_or, _ = stats.fisher_exact(pd.crosstab(both_mask, E_gt.dep))
    rows_2b = [
        {
            'idx': 1,
            'feature': 'Overexpressed\nin tumors',
            'status': 'Feature present',
            'pct': sel['route_up_T']['dep'] * 100,
            'or_txt': f"OR = {sel['route_up_T']['OR']:.2f}",
        },
        {
            'idx': 1,
            'feature': 'Overexpressed\nin tumors',
            'status': 'Feature absent',
            'pct': sel['route_up_T']['dep_not'] * 100,
            'or_txt': f"OR = {sel['route_up_T']['OR']:.2f}",
        },
        {
            'idx': 2,
            'feature': 'Adverse OS\nprognosis',
            'status': 'Feature present',
            'pct': sel['route_adverse']['dep'] * 100,
            'or_txt': f"OR = {sel['route_adverse']['OR']:.2f}",
        },
        {
            'idx': 2,
            'feature': 'Adverse OS\nprognosis',
            'status': 'Feature absent',
            'pct': sel['route_adverse']['dep_not'] * 100,
            'or_txt': f"OR = {sel['route_adverse']['OR']:.2f}",
        },
        {
            'idx': 3,
            'feature': 'Both features\n(n=100)',
            'status': 'Feature present',
            'pct': both_rate,
            'or_txt': f'OR = {both_or:.2f}',
        },
        {
            'idx': 3,
            'feature': 'Both features\n(n=100)',
            'status': 'Feature absent',
            'pct': both_not,
            'or_txt': f'OR = {both_or:.2f}',
        },
    ]
    pd.DataFrame(rows_2b).to_csv(OUT / 'fig2b_tcga_dep.csv', index=False)
    keep_designs = [(3, 3), (2, 2), (3, 2), (1, 1), (2, 1), (3, 1), (5, 1)]
    ds['key'] = list(zip(ds.k, ds.m))
    ds_sub = ds[ds.key.isin(keep_designs)].copy()
    ds_sub['label'] = [f'{m}/{k}' if m == k else f'>={m}/{k}' for k, m in zip(ds_sub.k, ds_sub.m)]
    ds_sub['obs_ppv_line'] = vr['observed_ppv']['line'] * 100
    ds_sub.drop(columns=['key']).to_csv(OUT / 'fig2cd_designs.csv', index=False)
    E_nce = gt[gt.expressed & ~gt.common_essential].copy()
    rng3 = np.random.default_rng(61037)
    uncl = E_nce[~E_nce.claimed].copy()
    cl = E_nce[E_nce.claimed].copy()
    uncl['x_jitter'] = np.log10(uncl.n_corpus_abs + 1) + rng3.normal(0, 0.025, len(uncl))
    cl['x_jitter'] = np.log10(cl.n_corpus_abs + 1)
    comb_3a = pd.concat([uncl, cl]).copy()
    comb_3a['gene'] = comb_3a.index
    comb_3a['x_base'] = np.log10(comb_3a.n_corpus_abs + 1)
    comb_3a['dep_pct'] = comb_3a.frac_dep_hn * 100
    zero_hilite = {'EFR3A', 'NSMCE1', 'RRAGC', 'ARHGEF7', 'EDF1', 'ATP6V0E1'}
    labeled_20 = {
        'ADAR', 'CCND1', 'EGFR', 'EFR3A', 'NSMCE1', 'RRAGC', 'KLF5', 'TP63', 'ARHGEF7', 'ITGB1',
        'ERBB2', 'EDF1', 'ATP6V0E1', 'YAP1', 'FOXM1', 'IGF2BP2', 'EZH2', 'NOTCH1', 'HIF1A',
        'CTNNB1'
    }
    comb_3a['zero_hilite'] = comb_3a['gene'].isin(zero_hilite)
    comb_3a['is_labeled'] = comb_3a['gene'].isin(labeled_20)
    comb_3a[
        [
            'gene', 'claimed', 'zero_hilite', 'is_labeled', 'n_corpus_abs', 'x_base', 'x_jitter',
            'dep_pct'
        ]
    ].to_csv(
        OUT / 'fig3a_scatter.csv',
        index=False,
    )
    S_sel = gt[~gt.common_essential & (gt.frac_dep_hn >= 0.25)]
    n_tot_sel = len(S_sel)
    c_tiers = [
        (
            'No mention\nor claim',
            int(((S_sel.n_corpus_abs == 0) & (S_sel.n_claim_papers == 0)).sum()),
        ),
        (
            'Mentioned,\nno claim',
            int(((S_sel.n_corpus_abs > 0) & (S_sel.n_claim_papers == 0)).sum()),
        ),
        ('>=1 LOF\ngrowth claim', int((S_sel.n_claim_papers > 0).sum())),
    ]
    pd.DataFrame(
        [
            {
                'idx': i + 1,
                'tier': t,
                'count': c_v,
                'pct': c_v / n_tot_sel * 100,
                'n_tot': n_tot_sel,
            }
            for i, (t, c_v) in enumerate(c_tiers)
        ],
    ).to_csv(OUT / 'fig3b_tiers.csv', index=False)
    pm_meta = pd.read_parquet(P / 'data/pubmed_meta.parquet')
    c_all = pd.read_parquet(P / 'results/claims_all.parquet')
    pg = pd.read_parquet(P / 'results/claims_primary.parquet')
    qc_f = json.loads((P / 'results/extraction_qc.json').read_text())
    vrc_df = pd.read_csv(P / 'results/virtual_replication_claims.csv')
    n_cand = len(
        {
            json.loads(ln)['pmid']
            for ln in (P / 'data/extracted_records.jsonl').read_text(encoding='utf-8').splitlines() if ln.strip()
        },
    )
    flow_j = {
        'n_pm_raw': len(pm_meta) + 1,
        'n_pm_art': len(pm_meta),
        'n_cand': n_cand,
        'n_rec_all': len(c_all),
        'n_art_clm': int(c_all.pmid.nunique()),
        'n_no_clm': int(n_cand - c_all.pmid.nunique()),
        'n_prim_rec': int((c_all.pc & c_all.genetic_lof & c_all.hn & (c_all.sensitization_only != True)).sum()),
        'n_pg': len(pg),
        'n_pg_art': int(pg.pmid.nunique()),
        'n_pg_genes': int(pg.symbol.nunique()),
        'n_pg_dep': int(pg.dep.sum()),
        'n_pg_sup': int((pg.sup & ~pg.dep).sum()),
        'n_pg_null': int((pg.null & ~pg.dep & ~pg.sup).sum()),
        'n_pg_apop': int((pg.dep_apop & ~pg.dep & ~pg.sup & ~pg.null).sum()),
        'n_excl_iv': int(pg.dep.sum() - len(dep)),
        'n_main_claims': len(dep),
        'n_main_art': int(dep.pmid.nunique()),
        'n_main_genes': int(dep.symbol.nunique()),
        'n_avana': int(rob['lib_Avana']['n']),
        'n_ky': int(rob['lib_KY']['n']),
        'n_rnai': int(rob['rnai']['n']),
        'n_named': int(dep.eff_named.notna().sum()),
        'n_vr_claims': int(len(vrc_df[['pmid', 'symbol']].drop_duplicates())),
        'n_vr_inst': int(vr['virt_Achilles98k']['n'] + vr['virt_DRIVE']['n']),
        'recall_n_abs': int(qc_f['recall_150']['n_abs']),
        'recall_tp': int(qc_f['recall_150']['tp']),
        'recall_ref': int(qc_f['recall_150']['n_ref']),
        'recall_pct': round(qc_f['recall_150']['recall'] * 100, 1),
        'recall_dice': round(qc_f['recall_150']['dice_12'], 3),
        'prec_n': int(qc_f['audit_200']['n']),
        'prec_p1': round(qc_f['audit_200']['p1'] * 100, 1),
        'prec_p2': round(qc_f['audit_200']['p2'] * 100, 1),
        'prec_cons': round(qc_f['audit_200']['p_cons'] * 100, 1),
        'prec_comp': round(qc_f['audit_200']['p_comp'] * 100, 1),
    }
    (OUT / 'figs1_flow.json').write_text(json.dumps(flow_j, indent=2), encoding='utf-8')
    st_all = pd.read_csv(P / 'results/strata.csv')
    rows_s2a = []
    for idx, (_, r) in enumerate(st_all.iterrows()):
        lbl = (
            f"{r.stratum.replace('knockdown_unspecified', 'knockdown, unspecified')} (n={int(r.n):,})"
        )
        ord_i = len(st_all) - idx
        rows_s2a.append(
            {
                'order': ord_i,
                'label': lbl,
                'series': 'Published claims',
                'pct': r.obs * 100,
                'lo': r.lo * 100,
                'hi': r.hi * 100,
            },
        )
        rows_s2a.append(
            {
                'order': ord_i,
                'label': lbl,
                'series': 'Matched random',
                'pct': r.null * 100,
                'lo': r.null_lo * 100,
                'hi': r.null_hi * 100,
            },
        )
    pd.DataFrame(rows_s2a).to_csv(OUT / 'figs2a_strata.csv', index=False)
    sens_items = [
        (
            'Chronos < -0.25 (median)',
            sens['all genes|-0.25']['obs'],
            sens['all genes|-0.25']['n'],
            sens['all genes|-0.25']['null'],
            sens['all genes|-0.25']['lo'],
            sens['all genes|-0.25']['hi'],
        ),
        (
            'Chronos < -0.25 (named line)',
            sens['all genes|-0.25']['obs_line'],
            sens['all genes|-0.25']['n_line'],
            sens['all genes|-0.25']['null_line'],
            sens['all genes|-0.25']['lo_line'],
            sens['all genes|-0.25']['hi_line'],
        ),
        (
            'Chronos < -0.50 (median)',
            sens['all genes|-0.5']['obs'],
            sens['all genes|-0.5']['n'],
            sens['all genes|-0.5']['null'],
            sens['all genes|-0.5']['lo'],
            sens['all genes|-0.5']['hi'],
        ),
        (
            'Chronos < -0.50 (named line)',
            sens['all genes|-0.5']['obs_line'],
            sens['all genes|-0.5']['n_line'],
            sens['all genes|-0.5']['null_line'],
            sens['all genes|-0.5']['lo_line'],
            sens['all genes|-0.5']['hi_line'],
        ),
        (
            'Excl. secreted (median)',
            sens['excluding secreted|-0.5']['obs'],
            sens['excluding secreted|-0.5']['n'],
            sens['excluding secreted|-0.5']['null'],
            sens['excluding secreted|-0.5']['lo'],
            sens['excluding secreted|-0.5']['hi'],
        ),
        (
            'Excl. secreted (named line)',
            sens['excluding secreted|-0.5']['obs_line'],
            sens['excluding secreted|-0.5']['n_line'],
            sens['excluding secreted|-0.5']['null_line'],
            sens['excluding secreted|-0.5']['lo_line'],
            sens['excluding secreted|-0.5']['hi_line'],
        ),
        (
            'Chronos < -1.00 (median)',
            sens['all genes|-1.0']['obs'],
            sens['all genes|-1.0']['n'],
            sens['all genes|-1.0']['null'],
            sens['all genes|-1.0']['lo'],
            sens['all genes|-1.0']['hi'],
        ),
        (
            'Chronos < -1.00 (named line)',
            sens['all genes|-1.0']['obs_line'],
            sens['all genes|-1.0']['n_line'],
            sens['all genes|-1.0']['null_line'],
            sens['all genes|-1.0']['lo_line'],
            sens['all genes|-1.0']['hi_line'],
        ),
    ]
    rows_s2b = []
    for idx, (lbl, o, n_obs, nu, nlo, nhi) in enumerate(sens_items):
        oci = wilson_ci(o * n_obs, n_obs)
        ord_i = len(sens_items) - idx
        rows_s2b.append(
            {
                'order': ord_i,
                'label': lbl,
                'series': 'Published claims',
                'pct': o * 100,
                'lo': oci[0] * 100,
                'hi': oci[1] * 100,
            },
        )
        rows_s2b.append(
            {
                'order': ord_i,
                'label': lbl,
                'series': 'Matched random',
                'pct': nu * 100,
                'lo': nlo * 100,
                'hi': nhi * 100,
            },
        )
    pd.DataFrame(rows_s2b).to_csv(OUT / 'figs2b_sens.csv', index=False)
    pl = pd.read_csv(P / 'results/panlineage_design.csv')
    pl.to_csv(OUT / 'figs3_panlineage.csv', index=False)
    print(f'[FIG_DATA] Exported all plotting CSV/JSON inputs to {OUT}')


if __name__ == '__main__':
    main()
