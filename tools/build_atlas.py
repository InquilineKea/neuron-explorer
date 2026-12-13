#!/usr/bin/env python3
"""Condense public neuron transcriptomics into assets/atlas.json.

Inputs (downloaded to ~/data, see README):
  * Allen Brain Cell Atlas, Zhuang-ABCA-4 MERFISH (mouse, sagittal sections, 1122 genes):
    per-cell log2 expression + cell-type annotation + x/y coordinates.
  * GEO GSE155540 (rat hippocampal neurons, somata vs processes RNA-seq counts).
"""
import json, os, sys
import numpy as np, pandas as pd, h5py
from scipy import sparse

D = os.path.expanduser('~/data'); OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets', 'atlas.json')

# ---------------------------------------------------------------- MERFISH atlas
f = h5py.File(f'{D}/Zhuang-ABCA-4-log2.h5ad', 'r')
X = f['X']
if isinstance(X, h5py.Group):
    X = sparse.csr_matrix((X['data'][:], X['indices'][:], X['indptr'][:]), shape=tuple(X.attrs['shape'])).toarray()
else:
    X = X[:]
dec = lambda a: [x.decode() if isinstance(x, bytes) else x for x in a]
def col(g, k):
    o = g[k]
    return dec(o['categories'][:][o['codes'][:]]) if isinstance(o, h5py.Group) else dec(o[:])
cells = col(f['obs'], 'cell_label') if 'cell_label' in f['obs'] else dec(f['obs']['_index'][:])
genes = col(f['var'], 'gene_symbol')
meta = pd.read_csv(f'{D}/cell_metadata_with_cluster_annotation.csv', dtype={'cell_label': str}).set_index('cell_label')
meta = meta.reindex(cells); ok = meta['class'].notna().values
X = X[ok]; meta = meta[ok]
neuron = meta['neurotransmitter'].notna().values
vc = meta[neuron]['subclass'].value_counts(); keep = [s for s, n in vc.items() if n >= 120]
allmean = X[neuron].mean(0)
types = []
for s in keep:
    m = (meta['subclass'] == s).values; r = meta[m].iloc[0]; mu = X[m].mean(0); frac = (X[m] > 0).mean(0)
    rest = X[neuron & ~m].mean(0); top = np.argsort(-(mu - rest))[:14]
    types.append(dict(name=s.split(' ', 1)[1], cls=r['class'].split(' ', 1)[1], nt=str(meta[m]['neurotransmitter'].mode().iloc[0]), col=r['subclass_color'], n=int(m.sum()),
                      mean=[round(float(v), 2) for v in mu], top=[[int(i), round(float(mu[i]), 2), round(float(mu[i] - rest[i]), 2), round(float(frac[i]), 2)] for i in top]))
types.sort(key=lambda t: -t['n'])
# one sagittal section as a map: x, y (quantised) and type index (255 = non-neuronal)
sec = meta['brain_section_label'].value_counts().index[0]; ms = (meta['brain_section_label'] == sec).values
sm = meta[ms]; rng = np.random.default_rng(1); pick = rng.choice(len(sm), min(len(sm), 30000), replace=False); sm = sm.iloc[pick]
tix = {t['name']: i for i, t in enumerate(types)}
x, y = sm['x'].values, sm['y'].values; x0, x1, y0, y1 = x.min(), x.max(), y.min(), y.max()
pts = []
for xi, yi, sc, nt in zip(x, y, sm['subclass'], sm['neurotransmitter']):
    pts += [int((xi - x0) / (x1 - x0) * 1000), int((yi - y0) / (y1 - y0) * 1000), tix.get(sc.split(' ', 1)[1], 254 if isinstance(nt, str) else 255)]
merfish = dict(source='Allen Brain Cell Atlas · Zhuang-ABCA-4 MERFISH (mouse brain, sagittal)', section=sec, cells=int(len(meta)), neurons=int(neuron.sum()),
               genes=genes, mean=[round(float(v), 2) for v in allmean], types=types, map=pts, aspect=float((y1 - y0) / (x1 - x0)))

# ---------------------------------------------------------------- soma vs neurites
c = pd.read_csv(f'{D}/GSE155540_Counts.csv.gz', index_col=0)
cpm = c / c.sum(0) * 1e6
so = cpm[['somata_control_rep1', 'somata_control_rep2']].mean(1); pr = cpm[['processes_control_rep1', 'processes_control_rep2']].mean(1)
raw = c[['somata_control_rep1', 'somata_control_rep2', 'processes_control_rep1', 'processes_control_rep2']].sum(1)
k = (raw >= 40) & ~c.index.str.startswith(('mt-', 'Mt-', 'LOC', 'RGD', 'AABR', 'Rn', 'Gm', 'RF0', 'AY', 'AC', 'AABR', 'Rpl', 'Rps', 'Mrp'))
lfc = np.log2((pr + 2) / (so + 2))
loc = {g: [round(float(so[g]), 1), round(float(pr[g]), 1), round(float(lfc[g]), 2)] for g in c.index[k]}
local = dict(source='GEO GSE155540 · rat hippocampal neurons, somata vs processes (dendrites + axons) RNA-seq, control', n=len(loc), genes=loc,
             neurite=[g for g in lfc[k].sort_values(ascending=False).index if pr[g] > 30][:40], soma=[g for g in lfc[k].sort_values().index if so[g] > 30][:40],
             abundant=[g for g in pr[k].sort_values(ascending=False).index[:40]])
json.dump(dict(merfish=merfish, local=local), open(OUT, 'w'), separators=(',', ':'), allow_nan=False)
print('wrote', OUT, os.path.getsize(OUT) // 1024, 'KB;', len(types), 'neuron types;', len(genes), 'MERFISH genes;', len(loc), 'soma/neurite genes')
print('types:', [(t['name'], t['n']) for t in types][:12])
print('neurite-enriched:', local['neurite'][:25]); print('soma-enriched:', local['soma'][:15])
