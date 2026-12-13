#!/usr/bin/env python3
"""Dopamine-neuron data -> assets/dopamine.json

  * Allen Brain Cell Atlas, Zhuang-ABCA-2 MERFISH (mouse, coronal): every cell of subclass
    "SNc-VTA-RAmb Foxa1 Dopa" with its position and 1,122-gene expression profile.
  * NeuroMorpho.org, Henny archive: in-vivo labelled, fully reconstructed mouse substantia nigra pars compacta
    dopamine neurons (Henny et al. 2012, Nat Neurosci).
"""
import json, os, sys, glob, collections
import numpy as np, pandas as pd, anndata as ad
D = os.path.expanduser('~/data'); HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, '..', 'assets', 'dopamine.json')
meta = pd.read_csv(f'{D}/abca2_meta.csv', low_memory=False).set_index('cell_label')
A = ad.read_h5ad(f'{D}/Zhuang-ABCA-2-log2.h5ad'); meta = meta.loc[meta.index.intersection(A.obs_names)]
A = A[meta.index]; genes = list(A.var['gene_symbol']) if 'gene_symbol' in A.var else list(A.var_names)
da = (meta['subclass'] == '215 SNc-VTA-RAmb Foxa1 Dopa').values; neuron = meta['neurotransmitter'].notna().values
X = A.X
mean = lambda m: np.asarray(X[np.where(m)[0]].mean(0)).ravel()
mu = mean(da); rest = mean(neuron & ~da); frac = np.asarray((X[np.where(da)[0]] > 0).mean(0)).ravel()
top = np.argsort(-(mu - rest))[:24]
types = []
for st, n in meta[da]['supertype'].value_counts().items():
    m = (meta['supertype'] == st).values & da
    if n < 15: continue
    ms = mean(m); t = np.argsort(-(ms - mu))[:6]
    types.append(dict(name=st.split(' ', 1)[1], n=int(n), top=[[genes[i], round(float(ms[i]), 2), round(float(ms[i] - mu[i]), 2)] for i in t]))
# the coronal section with most dopamine neurons, as a map
sec = meta[da]['brain_section_label'].value_counts().index[0]; ms = (meta['brain_section_label'] == sec).values; sm = meta[ms]
x, y = sm['x'].values, sm['y'].values; x0, x1, y0, y1 = x.min(), x.max(), y.min(), y.max(); sc = 1000 / max(x1 - x0, y1 - y0)
isda = (sm['subclass'] == '215 SNc-VTA-RAmb Foxa1 Dopa').values; rng = np.random.default_rng(1)
keep = isda | (rng.random(len(sm)) < 26000 / len(sm))
cls = np.where(isda, 2, np.where(sm['neurotransmitter'].notna().values, 1, 0))
pts = []
for xi, yi, c in zip(x[keep], y[keep], cls[keep]): pts += [int((xi - x0) * sc), int((yi - y0) * sc), int(c)]
merfish = dict(source='Allen Brain Cell Atlas · Zhuang-ABCA-2 MERFISH (mouse brain, coronal)', section=sec, cells=int(len(meta)), nDA=int(da.sum()), nSec=int(isda.sum()),
    genes=genes, mean=[round(float(v), 2) for v in mu], rest=[round(float(v), 2) for v in rest],
    top=[[genes[i], round(float(mu[i]), 2), round(float(mu[i] - rest[i]), 2), round(float(frac[i]), 2)] for i in top], types=types, pts=pts)

def swc(p):
    rows = [l.split() for l in open(p) if l.strip() and not l.startswith('#')]
    N = {int(r[0]): (int(r[1]), float(r[2]), float(r[3]), float(r[4]), float(r[5]), int(r[6])) for r in rows}
    kids = collections.Counter(v[5] for v in N.values()); root = next(i for i, v in N.items() if v[5] == -1); sx, sy, sz = N[root][1:4]
    keep = {i for i, v in N.items() if v[5] == -1 or kids[i] != 1}; depth = {}
    for i in sorted(N):
        par = N[i][5]; depth[i] = 0 if par not in depth else depth[par] + 1
        if depth[i] % 3 == 0: keep.add(i)
    idx = {}; out = []
    for i in sorted(keep):
        t, x, y, z, r, par = N[i]
        while par != -1 and par not in keep: par = N[par][5]
        idx[i] = len(idx); out += [t, round(x - sx), round(y - sy), round(z - sz), round(r * 10), idx.get(par, -1)]
    L = lambda ty: round(float(sum(np.linalg.norm(np.array(v[1:4]) - np.array(N[v[5]][1:4])) for v in N.values() if v[5] in N and v[0] in ty)))
    stems = sum(1 for v in N.values() if v[5] == root and v[0] in (3, 4)); bif = sum(1 for i, v in N.items() if kids[i] > 1 and v[0] in (3, 4))
    reach = round(float(max(np.linalg.norm(np.array(v[1:4]) - np.array([sx, sy, sz])) for v in N.values())))
    # where the axon leaves: path length from the soma to the first axon node's parent
    first = min((i for i, v in N.items() if v[0] == 2), default=None); aod = None
    if first is not None:
        par = N[first][5]; d = 0.0; cur = par
        while cur in N and N[cur][0] != 1 and N[cur][5] in N: d += float(np.linalg.norm(np.array(N[cur][1:4]) - np.array(N[N[cur][5]][1:4]))); cur = N[cur][5]
        aod = round(d, 1) if par in N and N[par][0] != 1 else 0
    return out, dict(dendLen=L((3, 4)), axonLen=L((2,)), stems=stems, bif=bif, reach=reach, somaR=round(N[root][4], 1), axonFromDendrite=aod)
neurons = []
for p in sorted(glob.glob(f'{D}/da_swc/*.swc')):
    j = json.load(open(p[:-4] + '.json')); nodes, st = swc(p)
    neurons.append(dict(name=j['neuron_name'].split('-RECON')[0], region=' · '.join(j['brain_region'][1:]), species=j['species'], strain=j.get('strain'), sex=j.get('gender'), age=j.get('age_classification'),
        method=f"{j.get('protocol')} labelling, {j.get('stain')}", swc=nodes, **st))
    print(neurons[-1]['name'], st, file=sys.stderr)
json.dump(dict(merfish=merfish, source='NeuroMorpho.org · Henny archive (Henny et al. 2012): mouse substantia nigra pars compacta dopamine neurons, juxtacellularly labelled in vivo', neurons=neurons), open(OUT, 'w'), separators=(',', ':'), allow_nan=False)
print('wrote', OUT, os.path.getsize(OUT) // 1024, 'KB', int(da.sum()), 'DA cells', len(types), 'supertypes; top:', ' '.join(genes[i] for i in top[:14]))
