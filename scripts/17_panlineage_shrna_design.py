"""Extend expressed-gene CRISPR dependency base rates and exact hypergeometric multi-reagent shRNA design
simulations across all Oncotree cancer lineages with >=5 screened cell lines in Broad Achilles 98k and Novartis Project DRIVE."""
from math import comb
import json

import numpy as np
import pandas as pd

D = 'data/depmap/'
R = 'data/demeter2/'
mod = pd.read_csv(D + 'Model.csv', index_col=0)
ge_all = pd.read_csv(D + 'CRISPRGeneEffect.csv', index_col=0)
ge_all.columns = [c.split(' (')[0] for c in ge_all.columns]
ge_all = ge_all.loc[:, ~ge_all.columns.duplicated()]
gd_all = pd.read_csv(D + 'CRISPRGeneDependency.csv', index_col=0)
gd_all.columns = [c.split(' (')[0] for c in gd_all.columns]
gd_all = gd_all.loc[:, ~gd_all.columns.duplicated()]
ex_mat = pd.read_csv(D + 'OmicsExpressionProteinCodingGenesTPMLogp1.csv', index_col=0)
ex_mat.columns = [c.split(' (')[0] for c in ex_mat.columns]
ex_mat = ex_mat.loc[:, ~ex_mat.columns.duplicated()]
mod_v = mod[mod.index.isin(ge_all.index) & mod.index.isin(ex_mat.index)].copy()
strip2mid = dict(zip(mod_v.StrippedCellLineName, mod_v.index))
mp = pd.read_csv(R + 'shRNA-mapping.csv')
mp.columns = ['seq', 'gene', 'gid']
ng = mp.groupby('seq').gene.nunique()
mp = (
    mp[mp.seq.isin(ng[ng == 1].index) & ~mp.gene.str.startswith('NO_CURRENT')].set_index('seq').gene
)
pos = set(pd.read_csv(R + 'Hart-pos-controls.csv').Gene_Symbol)
neg = set(pd.read_csv(R + 'Hart-neg-controls.csv').Gene_Symbol)
lin_map = mod_v['OncotreeLineage'].copy()
is_hn_non_sq = (
    (mod_v.OncotreeLineage == 'Head and Neck')
    & ~mod_v.OncotreeSubtype.fillna('').str.contains('Squamous')
)
lin_map.loc[is_hn_non_sq] = 'Head and Neck (Non-squamous)'
lin_map = lin_map.replace({'Head and Neck': 'Head and Neck (HNSCC)'})
designs = [
    (5, 1, '1of5'), (3, 1, '1of3'), (1, 1, '1of1'), (3, 2, '2of3'), (2, 2, '2of2'), (3, 3, '3of3')
]
ppos_lut = {}
for k, m, _ in designs:
    for n_hp in range(3, 80):
        for h_hp in range(0, n_hp + 1):
            if n_hp < k:
                ppos_lut[k, m, n_hp, h_hp] = np.nan
            else:
                ppos_lut[k, m, n_hp, h_hp] = (
                    sum(comb(h_hp, j) * comb(n_hp - h_hp, k - j) for j in range(m, k + 1) if j <= h_hp and k - j <= n_hp - h_hp) / comb(n_hp, k)
                )
all_rows = []
summary_out = {}
for lib_name, files in [
    ('Achilles98k', ['achilles-98k-repcollapsed-lfc.csv']),
    ('DRIVE', ['drive-bgpd-lfc-mat.csv', 'drive-poola-lfc-mat.csv', 'drive-poolb-lfc-mat.csv']),
]:
    n_acc = None
    h_acc = None
    for fn in files:
        mat = pd.read_csv(R + fn, index_col=0)
        mat = mat.loc[mat.index.intersection(mp.index)]
        genes_seq = mp.loc[mat.index]
        is_pos = genes_seq.isin(pos).values
        is_neg = genes_seq.isin(neg).values
        keep_cols = [c for c in mat.columns if c.split('_')[0] in strip2mid]
        sub_m = mat[keep_cols]
        z_cols = {}
        for c in keep_cols:
            mid = strip2mid[c.split('_')[0]]
            if lin_map.loc[mid] == 'Head and Neck (HNSCC)' and 'UPPER_AERODIGESTIVE' not in c:
                continue
            v = sub_m[c]
            vv = v.notna().values
            m0 = v.iloc[vv & is_neg].median()
            m1 = v.iloc[vv & is_pos].median()
            z_cols[mid] = (v - m0) / abs(m1 - m0)
        z_df = pd.DataFrame(z_cols, index=mat.index)
        v_mask = z_df.notna()
        h_mask = (z_df < -0.5) & v_mask
        n_part = v_mask.groupby(genes_seq).sum()
        h_part = h_mask.groupby(genes_seq).sum()
        n_acc = n_part if n_acc is None else n_acc.add(n_part, fill_value=0)
        h_acc = h_part if h_acc is None else h_acc.add(h_part, fill_value=0)
    common_genes = n_acc.index.intersection(ge_all.columns).intersection(ex_mat.columns)
    n_mat = n_acc.loc[common_genes].fillna(0).astype(int)
    h_mat = h_acc.loc[common_genes].fillna(0).astype(int)
    line_ids = [c for c in n_mat.columns if (n_mat[c] >= 3).sum() > 0]
    ls = lin_map.loc[line_ids]
    rows_lib = []
    for lin, mids in ls.groupby(ls).groups.items():
        if len(mids) < 5 or 'Non-squamous' in lin:
            continue
        mids = sorted(mids)
        n_sub = n_mat[mids].values
        h_sub = h_mat[mids].values
        ce_sub = ge_all.loc[mids, common_genes].T.values
        cp_sub = gd_all.loc[mids, common_genes].T.values
        tpm_sub = 2 ** ex_mat.loc[mids, common_genes].T.values - 1.0
        mask_ex = (n_sub >= 3) & (tpm_sub > 5.0) & ~np.isnan(ce_sub) & ~np.isnan(cp_sub)
        is_dep = (ce_sub < -0.5) & (cp_sub > 0.5)
        n_v = np.minimum(n_sub[mask_ex], 79)
        h_v = np.minimum(h_sub[mask_ex], n_v)
        d_v = is_dep[mask_ex]
        pi = float(d_v.mean())
        rec = {
            'Library': lib_name,
            'Lineage': lin,
            'N_Lines': len(mids),
            'Base_Rate': round(pi, 4),
        }
        for k, m, tag in designs:
            probs = np.array([ppos_lut[k, m, int(nn), int(hh)] for nn, hh in zip(n_v, h_v)])
            pd_ = float(np.nanmean(probs[d_v]))
            pn_ = float(np.nanmean(probs[~d_v]))
            ppv = pi * pd_ / (pi * pd_ + (1 - pi) * pn_)
            rec[f'PPV_{tag}'] = round(ppv, 4)
            if tag in ('1of5', '3of3'):
                rec[f'Sens_{tag}'] = round(pd_, 4)
        rows_lib.append(rec)
        all_rows.append(rec)
    df_lib = pd.DataFrame(rows_lib).sort_values(['N_Lines', 'Lineage'], ascending=[False, True])
    summary_out[lib_name] = {
        'n_lineages': int(len(df_lib)),
        'n_lines': int(df_lib.N_Lines.sum()),
        'base_rate_range': [float(df_lib.Base_Rate.min()), float(df_lib.Base_Rate.max())],
        'ppv_1of5_range': [float(df_lib.PPV_1of5.min()), float(df_lib.PPV_1of5.max())],
        'ppv_1of3_range': [float(df_lib.PPV_1of3.min()), float(df_lib.PPV_1of3.max())],
        'ppv_3of3_range': [float(df_lib.PPV_3of3.min()), float(df_lib.PPV_3of3.max())],
    }
    print(f'== {lib_name}: {len(df_lib)} lineages, {df_lib.N_Lines.sum()} cell lines ==')
    print(
        f'  base rate range: {df_lib.Base_Rate.min() * 100:.1f}%-'
        f'{df_lib.Base_Rate.max() * 100:.1f}% | >=1/5 PPV: {df_lib.PPV_1of5.min() * 100:.1f}%-'
        f'{df_lib.PPV_1of5.max() * 100:.1f}% | >=1/3 PPV: {df_lib.PPV_1of3.min() * 100:.1f}%-'
        f'{df_lib.PPV_1of3.max() * 100:.1f}% | 3/3 PPV: {df_lib.PPV_3of3.min() * 100:.1f}%-'
        f'{df_lib.PPV_3of3.max() * 100:.1f}%'
    )
    print(df_lib.to_string(index=False))
df_all = (
    pd.DataFrame(all_rows)
    .sort_values(['Library', 'N_Lines', 'Lineage'], ascending=[True, False, True])
)
df_all.to_csv('results/panlineage_design.csv', index=False)
summary_out['n_unique_lineages'] = int(df_all.Lineage.nunique())
json.dump(summary_out, open('results/panlineage_design.json', 'w'), indent=1)
