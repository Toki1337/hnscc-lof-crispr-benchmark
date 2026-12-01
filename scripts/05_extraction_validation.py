"""Evaluate extraction fidelity across six validation checks:
(1) contiguous 60-character evidence substring verification,
(2) HGNC vs PubTator 3.0 Entrez gene normalization concordance,
(3) independent second-pass re-extraction agreement on 250 candidate abstracts,
(4) comparison against deterministic rule-based sentence extraction,
(5) blinded dual-investigator precision audit (n = 200 primary claims), and
(6) blinded dual-investigator recall audit (n = 150 candidate abstracts)."""
import json
import re

from scipy import stats
import numpy as np
import pandas as pd

def wilson(k, n):
    lo, hi = stats.binomtest(int(k), int(n)).proportion_ci(method='wilson')
    return (float(lo), float(hi))


meta = pd.read_parquet('data/pubmed_meta.parquet').set_index('pmid')
c = pd.read_parquet('results/claims_all.parquet')


def norm(s):
    return re.sub('[^a-z0-9]', '', str(s).lower())


txt = (meta.title.fillna('') + ' ' + meta.abstract.fillna('')).map(norm)
ev = c.evidence.map(norm)
ok = [e[:60] in txt.get(p, '') if len(e) >= 15 else np.nan for e, p in zip(ev, c.pmid)]
c['ev_verbatim'] = ok

print(
    '(1) contiguous 60-char evidence span matched in source abstract: %.3f (n=%d)'
    % (np.nanmean(ok), np.sum(~np.isnan(np.array(ok, dtype=float))))
)
out = {
    'verbatim': float(np.nanmean(ok)),
    'gene_norm': dict(n=int(c.sym_agree.notna().sum()), agree=float(c.sym_agree.mean())),
}
GEN = {'siRNA', 'shRNA', 'knockdown_unspecified', 'CRISPR', 'knockout_unspecified', 'antisense'}
GROW = {
    'proliferation', 'viability', 'colony_formation', 'cell_cycle', 'xenograft_growth',
    'growth_other'
}


def keyset(d):
    d = d[d.get('no_claim').isna()] if 'no_claim' in d else d
    d = d.dropna(subset=['gene_as_written'])
    d = d[
        (
            d.perturbation.isin(GEN)
            & (d.direction == 'LOF')
            & d.phenotype.isin(GROW)
            & (d.effect == 'decreased')
            & (d.target_class == 'protein_coding')
        )
    ]
    syms = (
        d.gene_symbol.fillna('').str.upper()
        .where(d.gene_symbol.fillna('') != '', d.gene_as_written.str.upper())
    )
    return set(zip(d.pmid.astype(str), syms))


main_rows = [
    json.loads(line)
    for line in open('data/extracted_records.jsonl', encoding='utf-8') if line.strip()
]
main_df = pd.DataFrame(main_rows)
main_df['pmid'] = main_df.pmid.astype(str)
rel_rows = [
    json.loads(line)
    for line in open('data/reextraction_250.jsonl', encoding='utf-8') if line.strip()
]
rel_df = pd.DataFrame(rel_rows)
rel_df['pmid'] = rel_df.pmid.astype(str)
for pass_tag, out_key in [
    ('primary_repeat', 'reextract_primary_pass'),
    ('secondary_spec', 'reextract_secondary_pass'),
]:
    r_sub = rel_df[rel_df['pass'] == pass_tag].copy()
    pm = set(r_sub.pmid)
    s1 = keyset(main_df[main_df.pmid.isin(pm)])
    s2 = keyset(r_sub)
    inter = len(s1 & s2)
    dice = 2 * inter / (len(s1) + len(s2))
    a1 = {p for p, _ in s1}
    a2 = {p for p, _ in s2}
    n_abs = len(pm)
    po = (len(a1 & a2) + len(pm - a1 - a2)) / n_abs
    pe = len(a1) / n_abs * (len(a2) / n_abs) + (1 - len(a1) / n_abs) * (1 - len(a2) / n_abs)
    kap = (po - pe) / (1 - pe)
    print(
        f'(2) {out_key}: abstracts={n_abs}, pass1={len(s1)}, pass2={len(s2)}, shared={inter}, '
        f'Dice={dice:.3f}, kappa={kap:.3f}'
    )
    out[out_key] = dict(dice=dice, kappa=kap, n1=len(s1), n2=len(s2))
rule_df = pd.read_csv('data/rule_baseline_pairs.csv', dtype=str)
rule_df = rule_df[rule_df.dir == 'LOF_down']
e2s_df = pd.read_csv('data/depmap/entrez2symbol.csv', dtype=str)
e2s = dict(zip(e2s_df.iloc[:, 0], e2s_df.symbol))
cand_pmids = set(main_df.pmid)
R = {(p, e2s.get(g)) for p, g in zip(rule_df.pmid, rule_df.gene_id) if p in cand_pmids}
R = {x for x in R if isinstance(x[1], str)}
P = pd.read_parquet('results/claims_primary.parquet')
P['pmid'] = P.pmid.astype(str)
L = set(zip(P.pmid[P.dep], P.symbol[P.dep]))

print(
    f'(3) rule-based extractor claims {len(R)}; primary dependency claims {len(L)}; shared '
    f'{len(R & L)}; precision {len(R & L) / len(R):.3f}; recall {len(R & L) / len(L):.3f}'
)
out['rule'] = dict(
    n_rule=len(R),
    n_extracted=len(L),
    shared=len(R & L),
    precision=len(R & L) / len(R),
    recall=len(R & L) / len(L),
)
p1 = pd.read_csv('data/curation/precision_200_Investigator_1.csv', dtype={'pmid': str})
p2 = pd.read_csv('data/curation/precision_200_Investigator_2.csv', dtype={'pmid': str})
p_adj = pd.read_csv('data/curation/precision_200_adjudication.csv', dtype={'pmid': str})
base_200 = (
    p1[['claim_uid', 'pmid', 'symbol']].sort_values('claim_uid')
    .reset_index(drop=True)
    .merge(P[['pmid', 'symbol', 'invitro']], on=['pmid', 'symbol'], how='left')
)
merged = (
    base_200.merge(p1[['claim_uid', 'review_order', 'verdict']], on='claim_uid')
    .merge(p2[['claim_uid', 'review_order', 'verdict']], on='claim_uid', suffixes=('_1', '_2'))
    .merge(
        p_adj[['claim_uid', 'adjudicated_verdict', 'adjudication_notes']],
        on='claim_uid',
        how='left',
    )
)
merged['consensus_verdict'] = np.where(
    merged.verdict_1 == merged.verdict_2,
    merged.verdict_1,
    merged.adjudicated_verdict,
)
ge_idx = set(pd.read_parquet('data/depmap/hn_gene_effect.parquet').index)
merged['in_comp'] = merged.invitro & merged.symbol.isin(ge_idx)
n = len(merged)
k1 = int((merged.verdict_1 == 'yes').sum())
k2 = int((merged.verdict_2 == 'yes').sum())
k_cons = int((merged.consensus_verdict == 'yes').sum())
lo1, hi1 = wilson(k1, n)
lo2, hi2 = wilson(k2, n)
loc_all, hic_all = wilson(k_cons, n)
i1_yes_i2_no = int(((merged.verdict_1 == 'yes') & (merged.verdict_2 == 'no')).sum())
i1_no_i2_yes = int(((merged.verdict_1 == 'no') & (merged.verdict_2 == 'yes')).sum())
po = float((merged.verdict_1 == merged.verdict_2).mean())
pe = k1 / n * (k2 / n) + (1 - k1 / n) * (1 - k2 / n)
kap = float((po - pe) / (1 - pe))
comp = merged[merged.in_comp]
k_comp = int((comp.consensus_verdict == 'yes').sum())
lo_comp, hi_comp = wilson(k_comp, len(comp))
merged.to_csv('results/audit_200_merged.csv', index=False)
print(
    f'(5a) blinded precision audit (n={n}): Investigator 1 {k1}/{n} = {k1 / n:.3f} [{lo1:.3f}-'
    f'{hi1:.3f}]; Investigator 2 {k2}/{n} = {k2 / n:.3f} [{lo2:.3f}-{hi2:.3f}]; discordant='
    f'{i1_yes_i2_no + i1_no_i2_yes} (i1_only={i1_yes_i2_no}, i2_only={i1_no_i2_yes}); agreement '
    f'{po:.3f}, kappa {kap:.3f}; adjudicated consensus {k_cons}/{n} = {k_cons / n:.3f} ['
    f'{loc_all:.3f}-{hic_all:.3f}]; in-vitro comparison subset {k_comp}/{len(comp)} = '
    f'{k_comp / len(comp):.3f} [{lo_comp:.3f}-{hi_comp:.3f}]'
)
out['audit_200'] = dict(
    n=int(n),
    k1=k1,
    p1=k1 / n,
    ci1=[lo1, hi1],
    k2=k2,
    p2=k2 / n,
    ci2=[lo2, hi2],
    i1_yes_i2_no=i1_yes_i2_no,
    i1_no_i2_yes=i1_no_i2_yes,
    agree=po,
    kappa=kap,
    k_cons=k_cons,
    p_cons=k_cons / n,
    ci_cons=[loc_all, hic_all],
    n_comp=int(len(comp)),
    k_comp=k_comp,
    p_comp=k_comp / len(comp),
    ci_comp=[lo_comp, hi_comp],
)
r1 = pd.read_csv('data/curation/recall_150_Investigator_1.csv', dtype={'pmid': str}).fillna('')
r2 = pd.read_csv('data/curation/recall_150_Investigator_2.csv', dtype={'pmid': str}).fillna('')
r_adj = pd.read_csv('data/curation/recall_150_adjudication.csv', dtype={'pmid': str}).fillna('')


def to_set(df):
    s = set()
    for _, row in df[df.has_primary_claim == 'yes'].iterrows():
        for g in str(row.hgnc_genes).split(';'):
            g = g.strip()
            if g:
                s.add((str(row.pmid), g))
    return s


set1 = to_set(r1)
set2 = to_set(r2)
adj_inc = set(
    zip(
        r_adj[r_adj.adjudicated_decision == 'include'].pmid.astype(str),
        r_adj[r_adj.adjudicated_decision == 'include'].symbol.astype(str),
    ),
)
set_cons = set1 & set2 | adj_inc
pm150 = set(r1.pmid.astype(str))
inter12 = len(set1 & set2)
dice12 = 2 * inter12 / (len(set1) + len(set2))
p1_pm = {p for p, _ in set1}
p2_pm = {p for p, _ in set2}
po_pm = (len(p1_pm & p2_pm) + len(pm150 - p1_pm - p2_pm)) / len(pm150)
pe_pm = len(p1_pm) / 150 * (len(p2_pm) / 150) + (1 - len(p1_pm) / 150) * (1 - len(p2_pm) / 150)
kap_pm = (po_pm - pe_pm) / (1 - pe_pm)
P_sub = P[P.dep & P.pmid.isin(pm150)]
ext_set = set(zip(P_sub.pmid, P_sub.symbol.astype(str)))
tp = len(set_cons & ext_set)
fn = len(set_cons - ext_set)
fp = len(ext_set - set_cons)
rec = tp / len(set_cons)
rlo, rhi = wilson(tp, len(set_cons))
prc = tp / len(ext_set)
plo, phi = wilson(tp, len(ext_set))
f1 = 2 * tp / (len(set_cons) + len(ext_set))
print(
    f'(5b) blinded recall evaluation (150 candidate abstracts): Investigator 1={len(set1)}, '
    f'Investigator 2={len(set2)} (only_i1={len(set1 - set2)}, only_i2={len(set2 - set1)}, Dice='
    f'{dice12:.3f}, abstract agreement={po_pm:.3f}, kappa={kap_pm:.3f}); consensus reference='
    f'{len(set_cons)} claims -> recall {tp}/{len(set_cons)} = {rec:.3f} [{rlo:.3f}-{rhi:.3f}], '
    f'sample precision {tp}/{len(ext_set)} = {prc:.3f} [{plo:.3f}-{phi:.3f}], F1={f1:.3f}'
)
out['recall_150'] = dict(
    n_abs=150,
    n1=len(set1),
    n2=len(set2),
    only_1=len(set1 - set2),
    only_2=len(set2 - set1),
    n_ref=len(set_cons),
    n_ref_abs=len({p for p, _ in set_cons}),
    n_ext=len(ext_set),
    tp=tp,
    fn=fn,
    fp=fp,
    recall=rec,
    recall_ci=[rlo, rhi],
    prec=prc,
    prec_ci=[plo, phi],
    f1=f1,
    dice_12=dice12,
    agree_12=po_pm,
    kappa_12=kap_pm,
)
json.dump(out, open('results/extraction_qc.json', 'w'), indent=1)
