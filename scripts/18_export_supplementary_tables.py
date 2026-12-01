"""Export clean, publication-ready Supplementary Data CSV tables from results/ and data/curation/
into results/supplementary_tables/."""
import json
import os

import numpy as np
import pandas as pd

OUT = 'results/supplementary_tables'
os.makedirs(OUT, exist_ok=True)
qc = json.load(open('results/extraction_qc.json'))
gn = qc['gene_norm']
rows_s1 = [
    {
        'Metric': 'Contiguous 60-character evidence span matched in source title/abstract',
        'Sample_Size': '10258',
        'Estimate': round(qc['verbatim'], 4),
        'CI_95_Low': '',
        'CI_95_High': '',
        'Kappa': '',
    },
    {
        'Metric': 'Gene normalization agreement (HGNC vs PubTator3 Entrez ID)',
        'Sample_Size': str(gn['n']),
        'Estimate': round(gn['agree'], 4),
        'CI_95_Low': '',
        'CI_95_High': '',
        'Kappa': '',
    },
    {
        'Metric': 'Independent re-extraction agreement, repeat primary-protocol pass (Dice and abstract kappa)',
        'Sample_Size': '125',
        'Estimate': round(qc['reextract_primary_pass']['dice'], 4),
        'CI_95_Low': '',
        'CI_95_High': '',
        'Kappa': round(qc['reextract_primary_pass']['kappa'], 4),
    },
    {
        'Metric': 'Independent re-extraction agreement, independent secondary-specification pass (Dice and abstract kappa)',
        'Sample_Size': '125',
        'Estimate': round(qc['reextract_secondary_pass']['dice'], 4),
        'CI_95_Low': '',
        'CI_95_High': '',
        'Kappa': round(qc['reextract_secondary_pass']['kappa'], 4),
    },
]
ru = qc['rule']
n_ex = ru['n_extracted']
p_ru = ru.get('precision', ru['shared'] / ru['n_rule'])
r_ru = ru.get('recall', ru['shared'] / n_ex)
rows_s1.extend(
    [
        {
            'Metric': 'Rule-based sentence extractor vs structured dataset: precision',
            'Sample_Size': str(ru['n_rule']),
            'Estimate': round(p_ru, 4),
            'CI_95_Low': '',
            'CI_95_High': '',
            'Kappa': '',
        },
        {
            'Metric': 'Rule-based sentence extractor vs structured dataset: recall',
            'Sample_Size': str(n_ex),
            'Estimate': round(r_ru, 4),
            'CI_95_Low': '',
            'CI_95_High': '',
            'Kappa': '',
        },
    ],
)
a = qc['audit_200']
rows_s1.extend(
    [
        {
            'Metric': 'Blinded precision audit (n=200 primary claims): Investigator 1',
            'Sample_Size': str(a['n']),
            'Estimate': round(a['p1'], 4),
            'CI_95_Low': round(a['ci1'][0], 4),
            'CI_95_High': round(a['ci1'][1], 4),
            'Kappa': '',
        },
        {
            'Metric': 'Blinded precision audit (n=200 primary claims): Investigator 2',
            'Sample_Size': str(a['n']),
            'Estimate': round(a['p2'], 4),
            'CI_95_Low': round(a['ci2'][0], 4),
            'CI_95_High': round(a['ci2'][1], 4),
            'Kappa': '',
        },
        {
            'Metric': 'Blinded precision audit inter-rater raw agreement and Cohen kappa',
            'Sample_Size': str(a['n']),
            'Estimate': round(a['agree'], 4),
            'CI_95_Low': '',
            'CI_95_High': '',
            'Kappa': round(a['kappa'], 4),
        },
        {
            'Metric': 'Blinded precision audit adjudicated consensus (third-investigator adjudication, all primary claims)',
            'Sample_Size': str(a['n']),
            'Estimate': round(a['p_cons'], 4),
            'CI_95_Low': round(a['ci_cons'][0], 4),
            'CI_95_High': round(a['ci_cons'][1], 4),
            'Kappa': '',
        },
        {
            'Metric': 'Blinded precision audit adjudicated consensus (in-vitro screened comparison set)',
            'Sample_Size': str(a['n_comp']),
            'Estimate': round(a['p_comp'], 4),
            'CI_95_Low': round(a['ci_comp'][0], 4),
            'CI_95_High': round(a['ci_comp'][1], 4),
            'Kappa': '',
        },
    ],
)
r = qc['recall_150']
rows_s1.extend(
    [
        {
            'Metric': 'Blinded recall evaluation (150 candidate abstracts): inter-annotator Dice and abstract kappa',
            'Sample_Size': str(r['n_abs']),
            'Estimate': round(r['dice_12'], 4),
            'CI_95_Low': '',
            'CI_95_High': '',
            'Kappa': round(r['kappa_12'], 4),
        },
        {
            'Metric': 'Blinded recall evaluation: recall against adjudicated reference claims',
            'Sample_Size': str(r['n_ref']),
            'Estimate': round(r['recall'], 4),
            'CI_95_Low': round(r['recall_ci'][0], 4),
            'CI_95_High': round(r['recall_ci'][1], 4),
            'Kappa': '',
        },
        {
            'Metric': 'Blinded recall evaluation: sample precision across 150 candidate abstracts',
            'Sample_Size': str(r['n_ext']),
            'Estimate': round(r['prec'], 4),
            'CI_95_Low': round(r['prec_ci'][0], 4),
            'CI_95_High': round(r['prec_ci'][1], 4),
            'Kappa': '',
        },
        {
            'Metric': 'Blinded recall evaluation: F1 score (reference vs extracted claims)',
            'Sample_Size': f"{r['n_ref']} ref / {r['n_ext']} ext",
            'Estimate': round(r['f1'], 4),
            'CI_95_Low': '',
            'CI_95_High': '',
            'Kappa': '',
        },
    ],
)
pd.DataFrame(rows_s1).to_csv(f'{OUT}/TableS1_extraction_validation.csv', index=False)
gl = pd.read_csv('results/gene_level_claims.csv')
gl.columns = [
    'Gene_Symbol',
    'N_Claiming_Papers',
    'Median_Chronos_72_HNSCC',
    'Fraction_Dependent_72_HNSCC',
    'Common_Essential',
]
gl.round(4).to_csv(f'{OUT}/TableS2_claimed_genes_1090.csv', index=False)
st = pd.read_csv('results/strata.csv')
st.round(4).to_csv(f'{OUT}/TableS3_subgroups_strata.csv', index=False)
rob = json.load(open('results/robustness.json'))
tier_order = [
    'tier_genetic LOF, growth decreased (in vitro or in vivo)',
    'tier_genetic LOF, apoptosis increased (any)',
    'tier_genetic LOF, apoptosis increased only',
    'tier_inhibitor/antibody LOF, growth decreased',
    'tier_miRNA-mediated target, growth decreased',
    'tier_GOF (overexpression) increases growth',
    'tier_unspecified "promotes proliferation"',
    'tier_genetic LOF increases growth (suppressor claim)',
    'tier_GOF decreases growth (suppressor claim)',
]
seen_t = set()
rows_s4 = []
for k in tier_order + [k for k in rob if k.startswith('tier_')]:
    if k in rob and k not in seen_t:
        seen_t.add(k)
        v = rob[k]
        rows_s4.append(
            {
                'Claim_Tier': k.replace('tier_', ''),
                'N_Claims': v['n'],
                'Observed_Rate': round(v['obs'], 4),
                'Expression_Matched_Null': round(v['null'], 4),
                'Null_95CI_Low': round(v['null_ci'][0], 4),
                'Null_95CI_High': round(v['null_ci'][1], 4),
                'Ratio_Obs_to_Null': round(v['obs'] / v['null'], 2) if v['null'] > 0 else np.nan,
            },
        )
pd.DataFrame(rows_s4).to_csv(f'{OUT}/TableS4_alternative_claim_tiers.csv', index=False)
ds = pd.read_csv('results/design_simulation.csv')
ds['Positive_Likelihood_Ratio'] = ds['P_pos_dep'] / ds['P_pos_nondep']
ds = ds[
    [
        'lib',
        'k',
        'm',
        'base_rate',
        'P_pos_dep',
        'P_pos_nondep',
        'Positive_Likelihood_Ratio',
        'PPV',
        'positive_rate',
    ]
]
ds.columns = [
    'shRNA_Library',
    'Reagents_Tested_k',
    'Reagents_Required_m',
    'Base_Rate_Dependencies',
    'Sensitivity_True_Dep',
    'False_Positive_Rate_NonDep',
    'Positive_Likelihood_Ratio',
    'Positive_Predictive_Value',
    'Overall_Positive_Call_Rate',
]
ds.round(4).to_csv(f'{OUT}/TableS5_design_simulation.csv', index=False)
s6a_labels = {
    'n_lines': 'HNSCC cell lines screened (n)',
    'n_null_hp': 'Hairpins targeting unexpressed, never-dependent genes (n)',
    'n_nondep_hp': 'Hairpins targeting never-dependent genes (n)',
    'n_dep_hp': 'Hairpins targeting pan-HNSCC CRISPR dependencies (n)',
    'sd_null': 'SD of line-averaged z across unexpressed non-dependent hairpins',
    'null<-0.3': 'Share of unexpressed non-dependent hairpins with mean z < -0.3',
    'nondep<-0.3': 'Share of never-dependent hairpins with mean z < -0.3',
    'dep<-0.3': 'Share of CRISPR-dependency hairpins with mean z < -0.3',
    'null<-0.5': 'Share of unexpressed non-dependent hairpins with mean z < -0.5',
    'nondep<-0.5': 'Share of never-dependent hairpins with mean z < -0.5',
    'dep<-0.5': 'Share of CRISPR-dependency hairpins with mean z < -0.5',
    'null<-1.0': 'Share of unexpressed non-dependent hairpins with mean z < -1.0',
    'nondep<-1.0': 'Share of never-dependent hairpins with mean z < -1.0',
    'dep<-1.0': 'Share of CRISPR-dependency hairpins with mean z < -1.0',
    'null_ngenes': 'Unexpressed non-dependent genes with >=3 hairpins (n)',
    'null_median_hp_per_gene': 'Median hairpins per unexpressed non-dependent gene',
    'null_gene_any1of3<-0.3': 'Unexpressed non-dependent genes: P(>=1 of 3 random hairpins < -0.3)',
    'null_gene_2of3<-0.3': 'Unexpressed non-dependent genes: P(>=2 of 3 random hairpins < -0.3)',
    'null_gene_best2ofALL<-0.3': 'Unexpressed non-dependent genes: share with >=2 library hairpins < -0.3',
    'null_gene_any1of3<-0.5': 'Unexpressed non-dependent genes: P(>=1 of 3 random hairpins < -0.5)',
    'null_gene_2of3<-0.5': 'Unexpressed non-dependent genes: P(>=2 of 3 random hairpins < -0.5)',
    'null_gene_best2ofALL<-0.5': 'Unexpressed non-dependent genes: share with >=2 library hairpins < -0.5',
    'dep_ngenes': 'CRISPR-dependency genes with >=3 hairpins (n)',
    'dep_median_hp_per_gene': 'Median hairpins per CRISPR-dependency gene',
    'dep_gene_any1of3<-0.3': 'CRISPR-dependency genes: P(>=1 of 3 random hairpins < -0.3)',
    'dep_gene_2of3<-0.3': 'CRISPR-dependency genes: P(>=2 of 3 random hairpins < -0.3)',
    'dep_gene_best2ofALL<-0.3': 'CRISPR-dependency genes: share with >=2 library hairpins < -0.3',
    'dep_gene_any1of3<-0.5': 'CRISPR-dependency genes: P(>=1 of 3 random hairpins < -0.5)',
    'dep_gene_2of3<-0.5': 'CRISPR-dependency genes: P(>=2 of 3 random hairpins < -0.5)',
    'dep_gene_best2ofALL<-0.5': 'CRISPR-dependency genes: share with >=2 library hairpins < -0.5',
}


def _fmt_metric_table(df, int_keys, label_map):
    rows_fmt = []
    for k, row in df.iterrows():
        rec = {'Metric': label_map.get(k, k)}
        for col in df.columns:
            val = row[col]
            rec[col] = (
                str(int(round(val)))
                if k in int_keys
                else f'{val:.4f}'.rstrip('0').rstrip('.') if pd.notna(val) else ''
            )
        rows_fmt.append(rec)
    return pd.DataFrame(rows_fmt)


ot_up = pd.read_csv('results/reagent_reproducible_offtarget.csv', index_col=0)
_fmt_metric_table(
    ot_up,
    {
        'n_lines',
        'n_null_hp',
        'n_nondep_hp',
        'n_dep_hp',
        'null_ngenes',
        'null_median_hp_per_gene',
        'dep_ngenes',
        'dep_median_hp_per_gene',
    },
    s6a_labels,
).to_csv(
    f'{OUT}/TableS6a_reproducible_offtarget_upper_bound.csv',
    index=False,
)
s6b_labels = {
    'n_lines': 'UADT cell lines modeled (n)',
    'n_hairpins': 'Total library hairpins evaluated (n)',
    'sd_offtarget': 'SD of DEMETER2 seed-mediated off-target effect',
    'frac_hairpins_offtarget<-0.3': 'Share of hairpins with predicted seed off-target effect < -0.3',
    'frac_hairpins_offtarget<-0.5': 'Share of hairpins with predicted seed off-target effect < -0.5',
    'frac_hairpins_offtarget<-1.0': 'Share of hairpins with predicted seed off-target effect < -1.0',
    'gene_dep_sd': 'SD of DEMETER2 on-target gene dependency score',
    'frac_genes_dep<-0.5': 'Share of gene-line pairs with DEMETER2 gene score < -0.5',
}
ot_lo = pd.read_csv('results/seed_offtarget_summary.csv', index_col=0)
_fmt_metric_table(ot_lo, {'n_lines', 'n_hairpins'}, s6b_labels).to_csv(
    f'{OUT}/TableS6b_seed_offtarget_lower_bound.csv',
    index=False,
)
sd = pd.read_csv('results/selective_dependencies.csv').sort_values('hn_specific', ascending=False)
sd.rename(
    columns={
        sd.columns[0]: 'Gene_Symbol',
        'med_hn': 'Median_Chronos_72_HNSCC',
        'frac_dep_hn': 'Fraction_Dependent_72_HNSCC',
        'frac_dep_Avana': 'Fraction_Dependent_Avana_55_HNSCC',
        'frac_dep_KY': 'Fraction_Dependent_KY_32_HNSCC',
        'both_libs_ge25': 'Both_Libraries_Ge25Pct',
        'frac_dep_nonhn': 'Fraction_Dependent_NonHNSCC',
        'hn_specific': 'HNSCC_Specificity_Delta',
        'expr_med_hn': 'Median_Log2_TPM_plus_1_HNSCC',
        'lfc_TN': 'TCGA_HNSC_Log2FC_Tumor_vs_Normal',
        'n_claim_papers': 'N_LOF_Growth_Claim_Papers',
        'n_corpus_abs': 'N_Corpus_Abstracts_Mentioning_Gene',
        'n_all_pubmed': 'N_All_PubMed_Articles_Gene2PubMed',
    },
).to_csv(f'{OUT}/TableS7_selective_HNSCC_dependencies_442.csv', index=False)
c200 = pd.read_csv('results/audit_200_merged.csv', dtype={'pmid': str}).fillna('')
t8 = c200[
    [
        'claim_uid', 'pmid', 'symbol', 'review_order_1', 'verdict_1', 'review_order_2',
        'verdict_2', 'adjudicated_verdict', 'adjudication_notes', 'consensus_verdict'
    ]
].rename(
    columns={
        'claim_uid': 'Claim_UID',
        'pmid': 'PMID',
        'symbol': 'Gene_Symbol',
        'review_order_1': 'Investigator_1_Blind_Order',
        'verdict_1': 'Investigator_1_Verdict',
        'review_order_2': 'Investigator_2_Blind_Order',
        'verdict_2': 'Investigator_2_Verdict',
        'adjudicated_verdict': 'Adjudicated_Verdict',
        'adjudication_notes': 'Adjudication_Notes',
        'consensus_verdict': 'Final_Consensus_Verdict',
    },
)
t8.to_csv(f'{OUT}/TableS8_dual_investigator_audit_200.csv', index=False)
r1 = pd.read_csv('data/curation/recall_150_Investigator_1.csv', dtype={'pmid': str}).fillna('')
r2 = pd.read_csv('data/curation/recall_150_Investigator_2.csv', dtype={'pmid': str}).fillna('')
rkey = r1[['abs_uid', 'pmid']].sort_values('abs_uid').reset_index(drop=True)
rm = (
    rkey.merge(r1[['abs_uid', 'review_order', 'has_primary_claim', 'hgnc_genes']], on='abs_uid')
    .merge(
        r2[['abs_uid', 'review_order', 'has_primary_claim', 'hgnc_genes']],
        on='abs_uid',
        suffixes=('_1', '_2'),
    )
)
adj_map = {}
adj_inc = set()
r_adj = pd.read_csv('data/curation/recall_150_adjudication.csv', dtype={'pmid': str}).fillna('')
for _, rc in r_adj.iterrows():
    pm_c = str(rc.pmid)
    (
        adj_map.setdefault(pm_c, [])
        .append((str(rc.symbol), str(rc.adjudicated_decision), str(rc.adjudication_rationale)))
    )
    if str(rc.adjudicated_decision) == 'include':
        adj_inc.add((pm_c, str(rc.symbol)))


def _split_genes(s):
    return {g.strip() for g in str(s).split(';') if g.strip()}


c_genes_col = []
c_dec_col = []
c_notes_col = []
fin_has_col = []
fin_genes_col = []
for _, row in rm.iterrows():
    pm_id = str(row.pmid)
    g1 = _split_genes(row.hgnc_genes_1) if row.has_primary_claim_1 == 'yes' else set()
    g2 = _split_genes(row.hgnc_genes_2) if row.has_primary_claim_2 == 'yes' else set()
    cons_g = sorted(g1 & g2 | {sym_c for p_c, sym_c in adj_inc if p_c == pm_id})
    fin_has_col.append('yes' if cons_g else 'no')
    fin_genes_col.append(';'.join(cons_g))
    if pm_id in adj_map:
        items = adj_map[pm_id]
        c_genes_col.append(';'.join(x[0] for x in items))
        c_dec_col.append(';'.join(f'{x[0]}:{x[1]}' if len(items) > 1 else x[1] for x in items))
        c_notes_col.append(' | '.join(x[2] for x in items))
    else:
        c_genes_col.append('')
        c_dec_col.append('')
        c_notes_col.append('')
rm['Adjudicated_Gene'] = c_genes_col
rm['Adjudicated_Decision'] = c_dec_col
rm['Adjudication_Rationale'] = c_notes_col
rm['Final_Consensus_Has_Claim'] = fin_has_col
rm['Final_Consensus_HGNC_Genes'] = fin_genes_col
rm.columns = [
    'Abstract_UID',
    'PMID',
    'Investigator_1_Blind_Order',
    'Investigator_1_Has_Claim',
    'Investigator_1_HGNC_Genes',
    'Investigator_2_Blind_Order',
    'Investigator_2_Has_Claim',
    'Investigator_2_HGNC_Genes',
    'Adjudicated_Gene',
    'Adjudicated_Decision',
    'Adjudication_Rationale',
    'Final_Consensus_Has_Claim',
    'Final_Consensus_HGNC_Genes',
]
rm.to_csv(f'{OUT}/TableS9_dual_investigator_recall_150.csv', index=False)
pl = pd.read_csv('results/panlineage_design.csv')
pl.round(4).to_csv(f'{OUT}/TableS10_panlineage_design_simulation.csv', index=False)
ru_j = json.load(open('results/resource_uptake.json'))
rows_s11 = []
for k_lbl, d_sub in [
    ('OpenAlex reference citation: all articles (>=10 refs)', ru_j['openalex_refs']['all_ge10']),
    (
        'OpenAlex reference citation: pre-2020 articles (>=10 refs)',
        ru_j['openalex_refs']['pre2020_ge10'],
    ),
    (
        'OpenAlex reference citation: 2020-2026 articles (>=10 refs)',
        ru_j['openalex_refs']['2020_2026_ge10'],
    ),
    (
        'OpenAlex reference citation: 2024-2026 articles (>=10 refs)',
        ru_j['openalex_refs']['2024_2026_ge10'],
    ),
    (
        'Europe PMC full-text mention: all PMCID-linked articles',
        ru_j['epmc_fulltext']['all_pmcid'],
    ),
    (
        'Europe PMC full-text mention: pre-2020 PMCID-linked articles',
        ru_j['epmc_fulltext']['pre2020_pmcid'],
    ),
    (
        'Europe PMC full-text mention: 2020-2026 PMCID-linked articles',
        ru_j['epmc_fulltext']['2020_2026_pmcid'],
    ),
    (
        'Europe PMC full-text mention: 2024-2026 PMCID-linked articles',
        ru_j['epmc_fulltext']['2024_2026_pmcid'],
    ),
]:
    rows_s11.append(
        {
            'Category': k_lbl,
            'Count_or_Median': str(d_sub['k']),
            'Denominator_N': str(d_sub['n']),
            'Proportion_or_IQR': f"{d_sub['rate']:.4f}",
            'Notes': '',
        },
    )
uc = ru_j['uptake_claims']
rows_s11.extend(
    [
        {
            'Category': 'Claims in resource-citing/mentioning articles: total CRISPR dependencies',
            'Count_or_Median': str(uc['n_crispr_dep']),
            'Denominator_N': str(uc['n_claims']),
            'Proportion_or_IQR': f"{uc['n_crispr_dep'] / max(1, uc['n_claims']):.4f}",
            'Notes': f"{uc['n_articles']} unique articles",
        },
        {
            'Category': 'Claims in resource-citing/mentioning articles: pan-essential share of hits',
            'Count_or_Median': str(uc['n_common_essential_dep']),
            'Denominator_N': str(uc['n_crispr_dep']),
            'Proportion_or_IQR': f"{uc['n_common_essential_dep'] / max(1, uc['n_crispr_dep']):.4f}",
            'Notes': f"{uc['n_selective_dep']} selective dependency hits",
        },
    ],
)
cp = ru_j['citation_percentile']
rows_s11.extend(
    [
        {
            'Category': 'Within-year OpenAlex citation percentile: CRISPR-dependent claims',
            'Count_or_Median': f"{cp['med_pct_dep']:.4f}",
            'Denominator_N': str(cp['n_dep']),
            'Proportion_or_IQR': f"{cp['iqr_pct_dep'][0]:.4f}-{cp['iqr_pct_dep'][1]:.4f}",
            'Notes': f"Raw median citations = {cp['med_raw_dep']:.1f}",
        },
        {
            'Category': 'Within-year OpenAlex citation percentile: CRISPR-non-dependent claims',
            'Count_or_Median': f"{cp['med_pct_nondep']:.4f}",
            'Denominator_N': str(cp['n_nondep']),
            'Proportion_or_IQR': f"{cp['iqr_pct_nondep'][0]:.4f}-{cp['iqr_pct_nondep'][1]:.4f}",
            'Notes': f"Raw median citations = {cp['med_raw_nondep']:.1f}; Mann-Whitney P = {cp['mannwhitney_p']:.4f}",
        },
    ],
)
pd.DataFrame(rows_s11).to_csv(f'{OUT}/TableS11_resource_uptake_and_citations.csv', index=False)
dep = pd.read_parquet('results/dep_claims_scored.parquet')
dep_export = dep[
    [
        'pmid', 'symbol', 'year', 'journal', 'retracted', 'perts', 'phen', 'ctx', 'invivo',
        'cells', 'dm_any', 'med_hn', 'frac_dep_hn', 'common_ess', 'eff_named', 'min_named',
        'prob_named', 'tpm_named', 'evidence'
    ]
].copy()
dep_export['cells'] = dep_export['cells'].apply(
    lambda x: ';'.join(x) if isinstance(x, (list, np.ndarray)) else '',
)
dep_export['dm_any'] = dep_export['dm_any'].apply(
    lambda x: ';'.join(x) if isinstance(x, (list, np.ndarray)) else '',
)
dep_export.round(4).to_csv(f'{OUT}/DataS1_scored_primary_claims_1685.csv', index=False)
print('Supplementary tables exported to', OUT)
