"""Model-based (DEMETER2) off-target seed effects of shRNAs in head-and-neck lines, on the gene-dependency scale
(0 = no effect, -1 = median core-essential gene). Predicted off-target contribution of a hairpin =
Seff * (seed1 + seed2 effects)."""
import numpy as np
import pandas as pd

R = 'data/demeter2/'
out = []
for ds in ['Achilles', 'DRIVE']:
    sd = pd.read_csv(R + f'D2_{ds}_seed_dep_scores.csv', index_col=0)
    ua = [c for c in sd.columns if 'UPPER_AERODIGESTIVE' in c]
    hp = pd.read_csv(R + f'D2_{ds}_hp_data.csv', index_col=0)
    gd = pd.read_csv(R + f'D2_{ds}_gene_dep_scores.csv', index_col=0)
    print(ds, sd.shape, len(ua), 'seed index example', sd.index[:3].tolist(), 'hp', hp.shape)
    L = len(sd.index[0])
    seqs = pd.Series(hp.index, index=hp.index)
    idx = set(sd.index)
    best = None
    for a in range(0, 21 - L + 1):
        frac = np.mean([s[a:a + L] in idx for s in seqs.iloc[:3000]])
        if best is None or frac > best[1]:
            best = (a, frac)
        if frac > 0.5:
            print('  offset', a, 'frac in index %.3f' % frac)
    offs = [10, 11]
    print('  seed offsets used', offs)
    S = sd[ua]
    tot = None
    for a in offs:
        k = seqs.str[a:a + L]
        v = S.reindex(k.values)
        v.index = seqs.index
        tot = v if tot is None else tot.add(v, fill_value=0)
    pred = tot.mul(hp.Seff.reindex(tot.index), axis=0)
    pred = pred - np.nanmedian(pred.values)
    r = dict(
        dataset=ds,
        n_lines=len(ua),
        n_hairpins=len(pred),
        sd_offtarget=np.nanstd(pred.values),
    )
    for t in [-0.3, -0.5, -1.0]:
        r[f'frac_hairpins_offtarget<{t}'] = float(np.nanmean(pred.values < t))
    G = gd[[c for c in gd.columns if c in ua]]
    r['gene_dep_sd'] = float(np.nanstd(G.values))
    r['frac_genes_dep<-0.5'] = float(np.nanmean(G.values < -0.5))
    out.append(r)
    pred.to_parquet(f'results/seed_offtarget_{ds}.parquet')
res = pd.DataFrame(out).set_index('dataset').T

print(res.round(4).to_string())
res.to_csv('results/seed_offtarget_summary.csv')
