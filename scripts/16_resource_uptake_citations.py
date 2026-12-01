"""Evaluate uptake of public functional genomics resources (DepMap, Achilles, Project Score, DRIVE, DEMETER2,
Chai et al. 2020) across the 1,535 primary-claim articles using the archived OpenAlex and Europe PMC bibliometric
snapshot, and compare within-publication-year citation percentiles by CRISPR dependency status."""
import json

from scipy import stats
import pandas as pd

UPTAKE_FILE = 'data/ref/openalex_epmc_uptake.json'
dep = pd.read_parquet('results/dep_claims_scored.parquet')
meta = pd.read_parquet('data/pubmed_meta.parquet').set_index('pmid')
pmids_1535 = sorted(dep.pmid.astype(str).unique())
uptake = json.load(open(UPTAKE_FILE, encoding='utf-8'))
oa_df = pd.DataFrame.from_dict(uptake['works'], orient='index')
oa_df.index.name = 'pmid'
epmc_hits = set(uptake['epmc_depmap_pmids'])

print(f'== 1. Dependency-map resource uptake across {len(pmids_1535)} primary-claim articles ==')
print(
    f'  OpenAlex resolved articles: {len(oa_df)}/{len(pmids_1535)} ('
    f'{len(oa_df) / len(pmids_1535):.3f})'
)
oa_df['pm_year'] = pd.to_numeric(meta.reindex(oa_df.index)['year'], errors='coerce')
w_all = oa_df[oa_df.n_refs >= 10]
w_pre20 = oa_df[(oa_df.pm_year < 2020) & (oa_df.n_refs >= 10)]
w_20_26 = oa_df[(oa_df.pm_year >= 2020) & (oa_df.n_refs >= 10)]
w_24_26 = oa_df[(oa_df.pm_year >= 2024) & (oa_df.n_refs >= 10)]
print(
    '  OpenAlex reference-list citations (>=10 indexed refs): overall '
    f'{int(w_all.cites_bench.sum())}/{len(w_all)} ({w_all.cites_bench.mean():.4f}); pre-2020 '
    f'{int(w_pre20.cites_bench.sum())}/{len(w_pre20)} ({w_pre20.cites_bench.mean():.4f}); '
    f'2020-2026 {int(w_20_26.cites_bench.sum())}/{len(w_20_26)} ({w_20_26.cites_bench.mean():.4f}'
    f'); 2024-2026 {int(w_24_26.cites_bench.sum())}/{len(w_24_26)} ('
    f'{w_24_26.cites_bench.mean():.4f})'
)
pmc_sub = meta.loc[meta.index.intersection(pmids_1535)].copy()
pmc_sub['yr'] = pd.to_numeric(pmc_sub.year, errors='coerce')
pmc_sub = pmc_sub[pmc_sub.pmc.notna()]
p_all_n = len(pmc_sub)
p_pre_n = int((pmc_sub.yr < 2020).sum())
p_20_n = int((pmc_sub.yr >= 2020).sum())
p_24_n = int((pmc_sub.yr >= 2024).sum())
h_all = len(set(pmc_sub.index.astype(str)) & epmc_hits)
h_pre = len(set(pmc_sub[pmc_sub.yr < 2020].index.astype(str)) & epmc_hits)
h_20 = len(set(pmc_sub[pmc_sub.yr >= 2020].index.astype(str)) & epmc_hits)
h_24 = len(set(pmc_sub[pmc_sub.yr >= 2024].index.astype(str)) & epmc_hits)
print(
    f'  Europe PMC full-text mentions (PMCID-linked): overall {h_all}/{p_all_n} ('
    f'{h_all / p_all_n:.4f}); pre-2020 {h_pre}/{p_pre_n} ({h_pre / p_pre_n:.4f}); 2020-2026 '
    f'{h_20}/{p_20_n} ({h_20 / p_20_n:.4f}); 2024-2026 {h_24}/{p_24_n} ({h_24 / p_24_n:.4f})'
)
any_up_pmids = sorted(set(oa_df.index[oa_df.cites_bench]) | epmc_hits)
sub_up = dep[dep.pmid.astype(str).isin(any_up_pmids)].copy()
n_up_art = int(sub_up.pmid.nunique())
n_up_clm = len(sub_up)
n_up_dep = int((sub_up.med_hn < -0.5).sum())
n_up_ce = int(((sub_up.med_hn < -0.5) & (sub_up.common_ess == True)).sum())
n_up_sel = n_up_dep - n_up_ce
print(
    f'  Articles citing or mentioning any dependency-map resource: {n_up_art} articles ('
    f'{n_up_clm} claims); CRISPR dependencies {n_up_dep}/{n_up_clm} ({n_up_dep / n_up_clm:.3f}), '
    f'of which common-essential {n_up_ce}/{n_up_dep} ({n_up_ce / max(1, n_up_dep):.3f}) and '
    f'non-common-essential {n_up_sel}/{n_up_clm} ({n_up_sel / n_up_clm:.3f})'
)

print('\n== 2. Article citation impact by CRISPR dependency status ==')
oa_df['cite_pct'] = oa_df.groupby('year')['cites'].rank(pct=True)
dep_c = dep.copy()
dep_c['cite_pct'] = dep_c.pmid.astype(str).map(oa_df['cite_pct'])
dep_c['cites'] = dep_c.pmid.astype(str).map(oa_df['cites'])
dep_c['is_dep'] = dep_c.med_hn < -0.5
v_dep = dep_c.loc[dep_c.is_dep & dep_c.cite_pct.notna(), 'cite_pct']
v_non = dep_c.loc[~dep_c.is_dep & dep_c.cite_pct.notna(), 'cite_pct']
c_dep_raw = dep_c.loc[dep_c.is_dep & dep_c.cites.notna(), 'cites']
c_non_raw = dep_c.loc[~dep_c.is_dep & dep_c.cites.notna(), 'cites']
_, p_mw = stats.mannwhitneyu(v_dep, v_non, alternative='two-sided')
print(
    f'  Within-year citation percentile: CRISPR-dependent claims (n={len(v_dep)}) median '
    f'{v_dep.median():.3f} (IQR {v_dep.quantile(0.25):.3f}-{v_dep.quantile(0.75):.3f}; raw '
    f'median cites {c_dep_raw.median():.1f}) vs non-dependent claims (n={len(v_non)}) median '
    f'{v_non.median():.3f} (IQR {v_non.quantile(0.25):.3f}-{v_non.quantile(0.75):.3f}; raw '
    f'median cites {c_non_raw.median():.1f}); two-sided Mann-Whitney P={p_mw:.3f}'
)
out = {
    'n_articles_total': len(pmids_1535),
    'n_openalex_resolved': len(oa_df),
    'openalex_refs': {
        'all_ge10': {
            'k': int(w_all.cites_bench.sum()),
            'n': int(len(w_all)),
            'rate': float(w_all.cites_bench.mean()),
        },
        'pre2020_ge10': {
            'k': int(w_pre20.cites_bench.sum()),
            'n': int(len(w_pre20)),
            'rate': float(w_pre20.cites_bench.mean()),
        },
        '2020_2026_ge10': {
            'k': int(w_20_26.cites_bench.sum()),
            'n': int(len(w_20_26)),
            'rate': float(w_20_26.cites_bench.mean()),
        },
        '2024_2026_ge10': {
            'k': int(w_24_26.cites_bench.sum()),
            'n': int(len(w_24_26)),
            'rate': float(w_24_26.cites_bench.mean()),
        },
    },
    'epmc_fulltext': {
        'all_pmcid': {'k': h_all, 'n': p_all_n, 'rate': h_all / p_all_n},
        'pre2020_pmcid': {'k': h_pre, 'n': p_pre_n, 'rate': h_pre / p_pre_n},
        '2020_2026_pmcid': {'k': h_20, 'n': p_20_n, 'rate': h_20 / p_20_n},
        '2024_2026_pmcid': {'k': h_24, 'n': p_24_n, 'rate': h_24 / p_24_n},
    },
    'uptake_claims': {
        'n_articles': n_up_art,
        'n_claims': n_up_clm,
        'n_crispr_dep': n_up_dep,
        'n_common_essential_dep': n_up_ce,
        'n_selective_dep': n_up_sel,
    },
    'citation_percentile': {
        'n_dep': int(len(v_dep)),
        'med_pct_dep': float(v_dep.median()),
        'iqr_pct_dep': [float(v_dep.quantile(0.25)), float(v_dep.quantile(0.75))],
        'med_raw_dep': float(c_dep_raw.median()),
        'n_nondep': int(len(v_non)),
        'med_pct_nondep': float(v_non.median()),
        'iqr_pct_nondep': [float(v_non.quantile(0.25)), float(v_non.quantile(0.75))],
        'med_raw_nondep': float(c_non_raw.median()),
        'mannwhitney_p': float(p_mw),
    },
}
json.dump(out, open('results/resource_uptake.json', 'w'), indent=1)
