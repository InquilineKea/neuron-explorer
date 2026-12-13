#!/usr/bin/env python3
"""Human neuron data -> assets/human.json

  * Allen Cell Types Database (api.brain-map.org): human cortical neurons recorded in living neurosurgical
    tissue, with electrophysiology features and full 3D morphology reconstructions (SWC).
  * Allen Human Multiple Cortical Areas SMART-seq: trimmed-mean expression per transcriptomic cell type.
"""
import json, os, sys, urllib.request, collections
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
D = os.path.expanduser('~/data'); HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, '..', 'assets', 'human.json')
os.makedirs(f'{D}/swc', exist_ok=True)

cells = json.load(open(f'{D}/human_cells.json'))['msg']
full = [c for c in cells if c.get('nr__reconstruction_type') == 'full' and c.get('nrwkf__id') and c.get('ef__vrest') is not None]
want = [('2', 'spiny', 2), ('3', 'spiny', 4), ('4', 'spiny', 2), ('5', 'spiny', 3), ('6', 'spiny', 2), ('1', 'sparsely spiny', 1), ('3', 'aspiny', 3), ('5', 'aspiny', 1)]
chosen = []
for layer, dt, n in want:
    c = [x for x in full if x['structure__layer'] == layer and x['tag__dendrite_type'] == dt and x['structure__acronym'] == 'MTG']
    c.sort(key=lambda x: -(x.get('nr__max_euclidean_distance') or 0) * (1.5 if x.get('tag__apical') == 'intact' else 1)); chosen += c[:n]

def swc(c):
    p = f"{D}/swc/{c['specimen__id']}.swc"
    if not os.path.exists(p): urllib.request.urlretrieve(f"https://api.brain-map.org/api/v2/well_known_file_download/{c['nrwkf__id']}", p)
    rows = [l.split() for l in open(p) if l.strip() and not l.startswith('#')]
    N = {int(r[0]): (int(r[1]), float(r[2]), float(r[3]), float(r[4]), float(r[5]), int(r[6])) for r in rows}
    kids = collections.Counter(v[5] for v in N.values())
    root = next(i for i, v in N.items() if v[5] == -1); sx, sy, sz = N[root][1:4]
    keep = {i for i, v in N.items() if v[5] == -1 or kids[i] != 1}
    # keep every 4th node along unbranched runs
    depth = {}
    for i in sorted(N):
        par = N[i][5]; depth[i] = 0 if par not in depth else depth[par] + 1
        if depth[i] % 4 == 0: keep.add(i)
    idx = {}; out = []
    for i in sorted(keep):
        t, x, y, z, r, par = N[i]
        while par != -1 and par not in keep: par = N[par][5]
        idx[i] = len(idx); out += [t, round(x - sx), round(sy - y), round(z - sz), round(r * 10), idx.get(par, -1)]
    length = sum(np.hypot(np.hypot(v[1] - N[v[5]][1], v[2] - N[v[5]][2]), v[3] - N[v[5]][3]) for v in N.values() if v[5] in N and v[0] in (3, 4))
    return out, round(float(length)), round(N[root][4], 1)

neurons = []
for c in chosen:
    nodes, dl, sr = swc(c)
    g = lambda k, d=1: None if c.get(k) is None else round(float(c[k]), d)
    neurons.append(dict(id=c['specimen__id'], name=c['specimen__name'], area=c['structure__name'].strip('"'), layer=c['structure__layer'], spiny=c['tag__dendrite_type'], apical=c.get('tag__apical'),
        hemi=c.get('specimen__hemisphere'), age=c.get('donor__age'), sex=c.get('donor__sex'), dx=c.get('donor__disease_state'),
        vrest=g('ef__vrest'), ri=g('ef__ri', 0), tau=g('ef__tau'), rheo=g('ef__threshold_i_long_square', 0), rate=g('ef__avg_firing_rate'), fi=g('ef__f_i_curve_slope', 3), adapt=g('ef__adaptation', 3),
        udr=g('ef__upstroke_downstroke_ratio_long_square', 2), trough=g('ef__fast_trough_v_long_square'), bif=c.get('nr__number_bifurcations'), stems=c.get('nr__number_stems'),
        reach=g('nr__max_euclidean_distance', 0), dendLen=dl, somaR=sr, swc=nodes))
    print(neurons[-1]['name'], 'L' + neurons[-1]['layer'], neurons[-1]['spiny'], len(nodes) // 6, 'nodes', dl, 'um dendrite', file=sys.stderr)
# population summary of all human cells with ephys
ef = pd.DataFrame(cells); pop = {}
for dt in ['spiny', 'aspiny']:
    s = ef[ef['tag__dendrite_type'] == dt]
    pop[dt] = dict(n=int(len(s)), **{k: [round(float(s['ef__' + k].quantile(q)), 2) for q in (.25, .5, .75)] for k in ['vrest', 'ri', 'tau', 'avg_firing_rate', 'upstroke_downstroke_ratio_long_square']})

# ---------------- human cortical transcriptomic types
from importlib import import_module
T = pd.read_csv(f'{D}/human_ctx_trimmed_means.csv', index_col=0)
neur = [c for c in T.columns if c.startswith(('Exc', 'Inh'))]
X = T[neur]; mu = X.mean(1)
src = open(os.path.join(HERE, '..', 'src', 'atlas.js')).read(); import re
gmap = dict(re.findall(r"(\w+): '(\w+)'", src[src.index('export const GENE'):src.index('};', src.index('export const GENE'))]))
special = {'H3f3b': 'H3-3B', 'Atp5f1a': 'ATP5F1A', 'Hsp90ab1': 'HSP90AB1'}
hs = {m: special.get(m, m.upper()) for m in set(gmap.values())}
alias = {'H3-3B': 'H3F3B', 'ATP5F1A': 'ATP5A1'}
for m, h in list(hs.items()):
    if h not in T.index and alias.get(h) in T.index: hs[m] = alias[h]
panel = sorted({h for h in hs.values() if h in T.index})
okg = ~T.index.str.match(r'^(LOC|LINC|MT-|RP[LS]|MIR|SNOR)') & ~T.index.str.contains(r'\.|-AS|P\d+$')
types = []
for c in neur:
    d = (X[c] - X.drop(columns=c).mean(1))[okg]; top = d.sort_values(ascending=False).index[:12]
    types.append(dict(name=c, top=[[g, round(float(X.at[g, c]), 2), round(float(d[g]), 2)] for g in top], expr=[round(float(X.at[g, c]), 2) for g in panel]))
types.sort(key=lambda t: t['name'])
tx = dict(source='Allen Institute · Human Multiple Cortical Areas SMART-seq (trimmed-mean log2 CPM per cell type)', genes=panel, mean=[round(float(mu[g]), 2) for g in panel], map={m: h for m, h in hs.items() if h in panel}, types=types)
json.dump(dict(source='Allen Cell Types Database · human cortical neurons from neurosurgical tissue (patch-clamp + biocytin reconstruction)', total=len(cells), reconstructed=len(full), pop=pop, neurons=neurons, tx=tx), open(OUT, 'w'), separators=(',', ':'), allow_nan=False)
print('wrote', OUT, os.path.getsize(OUT) // 1024, 'KB', len(neurons), 'neurons', len(types), 'types', len(panel), 'panel genes')
