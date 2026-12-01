"""Expression-matched version of the reagent-level comparison, and mixture estimate of the share of claims supported
by independent shRNAs."""
import json

import numpy as np
import pandas as pd

rng = np.random.default_rng(3)
G = pd.read_parquet('results/gene_line_hairpin_summary.parquet')
V = pd.read_csv('results/virtual_replication_claims.csv')
G['ltpm'] = np.log2(G.tpm.fillna(0) + 1)
out = {}
for lib in ['Achilles98k', 'DRIVE']:
    v = V[V.lib == lib].merge(
        G[G.libg == lib][['line', 'gene', 'ltpm']],
        left_on=['line', 'symbol'],
        right_on=['line', 'gene'],
        how='left',
    )
    ref = G[(G.libg == lib) & G.line.isin(v.line.unique())].copy()
    ref['bin'] = pd.cut(ref.ltpm, [-1, 0.6, 2, 3, 4, 5, 6, 7, 20], labels=False)
    v['bin'] = pd.cut(v.ltpm, [-1, 0.6, 2, 3, 4, 5, 6, 7, 20], labels=False)
    print(
        lib,
        'non-dependency hit share by expression bin:',
        ref[ref.cls == 'nondep'].groupby('bin').hit.mean().round(3).to_dict(),
    )
    print('   class shares among claimed:', v.cls.value_counts(normalize=True).round(3).to_dict())
    key = ref.groupby(['line', 'cls', 'bin'])
    idx = {k: g.hit.values for k, g in key}
    idx2 = {k: g.hit.values for k, g in ref.groupby(['line', 'bin'])}
    sims = []
    sims_nd = []
    sims_any = []
    vn = v[v.cls == 'nondep']
    for i in range(1000):
        sims.append(
            np.mean(
                [
                    rng.choice(idx[l, c, b])
                    for l, c, b in zip(v.line, v.cls, v.bin) if (l, c, b) in idx
                ],
            ),
        )
        sims_nd.append(
            np.mean(
                [
                    rng.choice(idx[l, 'nondep', b])
                    for l, b in zip(vn.line, vn.bin) if (l, 'nondep', b) in idx
                ],
            ),
        )
        sims_any.append(
            np.mean([rng.choice(idx2[l, b]) for l, b in zip(v.line, v.bin) if (l, b) in idx2]),
        )
    sims = np.array(sims)
    sims_nd = np.array(sims_nd)
    sims_any = np.array(sims_any)
    dpm = ref[ref.cls == 'dep'].hit.mean()
    print(
        f'   claimed: observed mean hit share {v.hit.mean():.3f} | expected from CRISPR '
        f'class+expression+line {sims.mean():.3f} [{np.quantile(sims, 0.025):.3f}-'
        f'{np.quantile(sims, 0.975):.3f}] | random expressed-matched genes regardless of class '
        f'{sims_any.mean():.3f} [{np.quantile(sims_any, 0.025):.3f}-'
        f'{np.quantile(sims_any, 0.975):.3f}]'
    )
    print(
        f'   claimed & CRISPR non-dependency (n={len(vn)}): observed {vn.hit.mean():.3f} | '
        f'expression-matched non-dependencies {sims_nd.mean():.3f} ['
        f'{np.quantile(sims_nd, 0.025):.3f}-{np.quantile(sims_nd, 0.975):.3f}]; P='
        f'{np.mean(sims_nd >= vn.hit.mean()):.4f}'
    )
    w = (vn.hit.mean() - sims_nd.mean()) / (dpm - sims_nd.mean())
    print(
        '   mixture estimate: share of CRISPR-negative claims that behave like dependencies in '
        f'RNAi = {w:.3f}; majority-rule replication (>=50% shRNAs score): claimed '
        f'{(v.hit >= 0.5).mean():.3f}, claimed non-dep {(vn.hit >= 0.5).mean():.3f}'
    )
    out[lib] = dict(
        n=len(v),
        obs=float(v.hit.mean()),
        exp_class=float(sims.mean()),
        exp_class_ci=[float(np.quantile(sims, 0.025)), float(np.quantile(sims, 0.975))],
        exp_any=float(sims_any.mean()),
        exp_any_ci=[float(np.quantile(sims_any, 0.025)), float(np.quantile(sims_any, 0.975))],
        nd_n=len(vn),
        nd_obs=float(vn.hit.mean()),
        nd_exp=float(sims_nd.mean()),
        nd_ci=[float(np.quantile(sims_nd, 0.025)), float(np.quantile(sims_nd, 0.975))],
        nd_p=float(np.mean(sims_nd >= vn.hit.mean())),
        mix=float(w),
        major=float((v.hit >= 0.5).mean()),
        dep_share=float((v.cls == 'dep').mean()),
    )
json.dump(out, open('results/virtual_matched.json', 'w'), indent=1)
