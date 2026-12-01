"""Assemble structured claim records, normalize gene symbols against HGNC and PubTator 3.0 Entrez annotations,
harmonize cell-line identifiers, and aggregate primary article-by-gene claim tiers."""
import json
import re

import numpy as np
import pandas as pd

hg = pd.read_csv('data/ref/hgnc_complete_set.txt', sep='\t', low_memory=False)
hg = hg[hg.status == 'Approved']
sym = set(hg.symbol)
ltype = dict(zip(hg.symbol, hg.locus_group))
ent2sym = {str(int(e)): s for e, s in zip(hg.entrez_id, hg.symbol) if pd.notna(e)}
alias = {}
for s, a, p in zip(hg.symbol, hg.alias_symbol, hg.prev_symbol):
    for x in str(a).split('|') + str(p).split('|'):
        if x and x != 'nan':
            alias.setdefault(x.upper(), set()).add(s)
upper = {s.upper(): s for s in sym}
ents = json.load(open('data/pubtator_entities.json', encoding='utf-8'))
rows = []
with open('data/extracted_records.jsonl', encoding='utf-8') as fh:
    for line in fh:
        line = line.strip()
        if line:
            rows.append(json.loads(line))
d = pd.DataFrame(rows)
d['pmid'] = d.pmid.astype(str)
print('records_total', len(d), 'pmids', d.pmid.nunique())
c = d[d.get('no_claim').isna()].copy() if 'no_claim' in d else d.copy()
c = c.dropna(subset=['gene_as_written']).copy()


def norm_gene(r):
    g = str(r.gene_symbol or '').strip()
    w = str(r.gene_as_written).strip()
    pt = ents.get(r.pmid, {}).get('genes', {})
    pid = None
    for k, v in pt.items():
        if k.lower() == w.lower():
            pid = v
            break
    pts = ent2sym.get(str(pid).split(';')[0]) if pid else None
    hgs = None
    if g in sym:
        hgs = g
    elif g.upper() in upper:
        hgs = upper[g.upper()]
    elif g.upper() in alias and len(alias[g.upper()]) == 1:
        hgs = list(alias[g.upper()])[0]
    elif w.upper() in upper:
        hgs = upper[w.upper()]
    elif w.upper() in alias and len(alias[w.upper()]) == 1:
        hgs = list(alias[w.upper()])[0]
    return pd.Series({'sym_hgnc': hgs, 'sym_pubtator': pts})


c[['sym_hgnc', 'sym_pubtator']] = c.apply(norm_gene, axis=1)
c['symbol'] = c.sym_hgnc.fillna(c.sym_pubtator)
c['sym_agree'] = np.where(
    c.sym_hgnc.notna() & c.sym_pubtator.notna(),
    c.sym_hgnc == c.sym_pubtator,
    np.nan,
)
c['locus_group'] = c.symbol.map(ltype)


def ncell(s):
    return re.sub('[^A-Z0-9]', '', str(s).upper())


SYN = {
    'CAL': 'CAL27',
    'CA922': 'CA922',
    'CA9': 'CA922',
    'HSC': '',
    'FADU': 'FADU',
    'DETROIT': 'DETROIT562',
    'TCA': 'TCA8113',
    'SCC090': 'UPCISCC090',
    'UPCISCC90': 'UPCISCC090',
    'SCC154': 'UPCISCC154',
    'UMSCC090': 'UPCISCC090',
    'PECAPJ15': 'PECAPJ15',
    'HO1U1': 'HO1U1',
    'HO1N1': 'HO1N1',
    'SNU1041': 'SNU1041',
}


def cl_list(x):
    if not isinstance(x, (list, np.ndarray)):
        return []
    out = []
    for s in x:
        n = ncell(s)
        n = re.sub('(CELLS?|CELLLINES?)$', '', n)
        n = SYN.get(n, n)
        if n:
            out.append(n)
    return sorted(set(out))


c['cells_norm'] = c.cell_lines.apply(cl_list)
print(c.target_class.value_counts().to_dict())
print(
    'symbol resolved: %.3f; HGNC/PubTator agreement where both: %.3f (n=%d)'
    % (c.symbol.notna().mean(), c.sym_agree.mean(), c.sym_agree.notna().sum())
)
GEN = {'siRNA', 'shRNA', 'knockdown_unspecified', 'CRISPR', 'knockout_unspecified', 'antisense'}
GROW = {
    'proliferation', 'viability', 'colony_formation', 'cell_cycle', 'xenograft_growth',
    'growth_other'
}
c['genetic_lof'] = c.perturbation.isin(GEN) & (c.direction == 'LOF')
c['dep_claim'] = (
    c.phenotype.isin(GROW) & (c.effect == 'decreased')
    | (c.phenotype == 'apoptosis') & (c.effect == 'increased')
)
c['growth_dep_claim'] = c.phenotype.isin(GROW) & (c.effect == 'decreased')
c['sup_claim'] = (
    c.phenotype.isin(GROW) & (c.effect == 'increased')
    | (c.phenotype == 'apoptosis') & (c.effect == 'decreased')
)
c['null_claim'] = c.effect == 'no_change'
c['pc'] = (c.locus_group == 'protein-coding gene') & (c.target_class == 'protein_coding')
c['hn'] = c.disease_context.isin(['OSCC', 'HNSCC_other'])
c.to_parquet('results/claims_all.parquet')
P = c[c.pc & c.genetic_lof & c.hn & (c.sensitization_only != True)].copy()
print(
    'protein-coding genetic-LOF HN baseline claim lines',
    len(P),
    'papers',
    P.pmid.nunique(),
    'genes',
    P.symbol.nunique(),
)
print(
    ' growth decreased:',
    P.growth_dep_claim.sum(),
    ' apoptosis-only inc:',
    (P.dep_claim & ~P.growth_dep_claim).sum(),
    ' suppressor-type:',
    P.sup_claim.sum(),
    ' no_change:',
    P.null_claim.sum(),
)


def agg(g):
    return pd.Series(
        dict(
            dep=g.growth_dep_claim.any(),
            dep_apop=g.dep_claim.any(),
            sup=g.sup_claim.any(),
            null=g.null_claim.any(),
            invitro=g.model.isin(['in_vitro', 'both']).any(),
            invivo=g.model.isin(['in_vivo', 'both']).any(),
            perts='|'.join(sorted(set(g.perturbation))),
            phen='|'.join(sorted(set(g.phenotype))),
            cells=sorted(set(x for l in g.cells_norm for x in l)),
            ctx='|'.join(sorted(set(g.disease_context))),
            evidence=g.evidence.iloc[0],
        ),
    )


PG = P.groupby(['pmid', 'symbol']).apply(agg, include_groups=False).reset_index()
PG.to_parquet('results/claims_primary.parquet')
print(
    'paper x gene:',
    len(PG),
    ' dep:',
    PG.dep.sum(),
    ' sup only:',
    (PG.sup & ~PG.dep).sum(),
    ' null only:',
    (PG.null & ~PG.dep & ~PG.sup).sum(),
    ' both dep&sup:',
    (PG.dep & PG.sup).sum(),
)
print('with >=1 named cell line: %.3f' % (PG.cells.apply(len) > 0).mean())
