"""Extract Broad Avana and Sanger KY screen-level HNSCC matrices and DEMETER2 UADT RNAi scores."""
import pandas as pd

D = 'data/depmap/'
R = 'data/demeter2/'
hn = pd.read_csv(D + 'hn_models.csv', index_col=0)
sm = pd.read_csv(D + 'ScreenSequenceMap.csv').drop_duplicates('ScreenID').set_index('ScreenID')
ids = sm.index[sm.ModelID.isin(hn.index)]
print(
    sm.loc[ids].Library.value_counts().to_dict(),
    sm.loc[ids].ScreenType.value_counts().to_dict(),
    sm.loc[ids].DrugTreated.value_counts().to_dict(),
)
parts = []
for ch in pd.read_csv(D + 'ScreenGeneEffect.csv', index_col=0, chunksize=200):
    k = ch.index.intersection(ids)
    if len(k):
        parts.append(ch.loc[k])
sg = pd.concat(parts)
sg.columns = [c.split(' (')[0] for c in sg.columns]
sg = sg.loc[:, ~sg.columns.duplicated()]
sg['ModelID'] = sm.loc[sg.index, 'ModelID']
sg['Library'] = sm.loc[sg.index, 'Library']
print(sg.groupby('Library').ModelID.nunique())
for lib in sorted(sg.Library.unique()):
    x = sg[sg.Library == lib].drop(columns='Library').groupby('ModelID').mean()
    x.T.to_parquet(f'{D}hn_screen_{lib}.parquet')
    print(lib, x.shape)
both = sorted(set(sg[sg.Library == 'Avana'].ModelID) & set(sg[sg.Library == 'KY'].ModelID))
print(
    'lines with both libraries',
    len(both),
    sorted([hn.loc[b, 'StrippedCellLineName'] for b in both]),
)
d2 = pd.read_csv(R + 'D2_combined_gene_dep_scores.csv', index_col=0)
d2.index = [i.split(' (')[0] for i in d2.index]
ua = [c for c in d2.columns if 'UPPER_AERODIGESTIVE' in c]
print('D2_combined_gene_dep_scores.csv', d2.shape, 'UADT lines', len(ua), ua[:60])
d2 = d2[~d2.index.duplicated()]
d2[ua].to_parquet(R + 'D2_combined_gene_dep_scores_UADT.parquet')
