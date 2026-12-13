#!/usr/bin/env python3
"""Real reconstructions of other neuron classes from NeuroMorpho.org -> assets/morph.json (shown in the Transcriptome panel)."""
import json, os, sys, urllib.request, urllib.parse, collections
import numpy as np
D = os.path.expanduser('~/data/morph'); OUT = os.path.join(os.path.dirname(__file__), '..', 'assets', 'morph.json')
# key, label, query, filters, how many
WANT = [
    ('pk', 'Purkinje cell (cerebellum)', 'cell_type:Purkinje', ['species:mouse', 'age_classification:adult'], 3),
    ('msn', 'Striatal medium spiny neuron', 'cell_type:"medium spiny"', ['species:mouse', 'brain_region:striatum'], 3),
    ('pv', 'Fast-spiking basket interneuron (neocortex)', 'cell_type:basket', ['species:mouse', 'brain_region:neocortex'], 3),
    ('mn', 'Spinal motor neuron', 'cell_type:Motoneuron', ['species:cat'], 3),
    ('ca1', 'Hippocampal CA1 pyramidal neuron', 'cell_type:pyramidal', ['species:rat', 'brain_region:CA1', 'age_classification:adult'], 3),
    ('gc', 'Dentate gyrus granule cell', 'cell_type:granule', ['species:mouse', 'brain_region:hippocampus', 'age_classification:adult'], 2),
]
def get(url, path=None):
    if path and os.path.exists(path) and os.path.getsize(path) > 200: return open(path, 'rb').read()
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'}); b = urllib.request.urlopen(req, timeout=60).read()
    if path: open(path, 'wb').write(b)
    return b
def swc(p):
    rows = [l.split() for l in open(p) if l.strip() and not l.startswith('#')]
    N = {int(r[0]): (int(r[1]), float(r[2]), float(r[3]), float(r[4]), float(r[5]), int(r[6])) for r in rows}
    kids = collections.Counter(v[5] for v in N.values()); root = next(i for i, v in N.items() if v[5] == -1); sx, sy, sz = N[root][1:4]
    step = max(3, len(N) // 2500); keep = {i for i, v in N.items() if v[5] == -1 or kids[i] != 1}; depth = {}
    for i in sorted(N):
        par = N[i][5]; depth[i] = 0 if par not in depth else depth[par] + 1
        if depth[i] % step == 0: keep.add(i)
    idx = {}; out = []
    for i in sorted(keep):
        t, x, y, z, r, par = N[i]
        while par != -1 and par not in keep: par = N[par][5]
        idx[i] = len(idx); out += [t, round(x - sx), round(y - sy), round(z - sz), round(r * 10), idx.get(par, -1)]
    L = lambda ty: round(float(sum(np.linalg.norm(np.array(v[1:4]) - np.array(N[v[5]][1:4])) for v in N.values() if v[5] in N and v[0] in ty)))
    stems = sum(1 for v in N.values() if v[5] in N and N[v[5]][0] == 1 and v[0] in (3, 4)); bif = sum(1 for i, v in N.items() if kids[i] > 1 and v[0] in (3, 4))
    reach = round(float(max(np.linalg.norm(np.array(v[1:4]) - np.array([sx, sy, sz])) for v in N.values())))
    return out, dict(dendLen=L((3, 4)), axonLen=L((2,)), stems=stems, bif=bif, reach=reach, somaR=round(N[root][4], 1), n=len(N))
classes = []
for key, label, q, fq, k in WANT:
    url = 'https://neuromorpho.org/api/neuron/select?q=' + urllib.parse.quote(q) + ''.join('&fq=' + urllib.parse.quote(f) for f in fq) + '&size=60'
    try: res = json.loads(get(url, f'{D}/{key}.json'))['_embedded']['neuronResources']
    except Exception as e: print(key, 'query failed', e, file=sys.stderr); continue
    res = [r for r in res if 'Control' in (r.get('experiment_condition') or ['Control']) and 'Dendrites' in (r.get('domain') or '') and not any('iPSC' in c or 'culture' in c.lower() for c in r['cell_type']) and r.get('protocol') != 'culture']
    res.sort(key=lambda r: -('Axon' in r['domain']) * 2 - ('Diameter' in (r.get('attributes') or '')))
    got = []
    for r in res:
        if len(got) >= k: break
        nm = r['neuron_name']; p = f'{D}/{nm}.swc'
        try:
            get(f"https://neuromorpho.org/dableFiles/{urllib.parse.quote(r['archive'].lower())}/CNG%20version/{urllib.parse.quote(nm)}.CNG.swc", p)
            nodes, st = swc(p)
        except Exception as e: print('  skip', nm, e, file=sys.stderr); continue
        if st['dendLen'] < (400 if key == 'gc' else 800) or st['n'] < 100: continue
        got.append(dict(name=nm, archive=r['archive'], ref=(r.get('reference_pmid') or [None])[0], region=' · '.join(r['brain_region']), species=r['species'], strain=r.get('strain'), sex=r.get('gender'), age=r.get('age_classification'),
            cellType=', '.join(r['cell_type']), method=f"{r.get('protocol')} labelling, {r.get('stain')}", swc=nodes, **st))
        print(key, nm, r['archive'], st, file=sys.stderr)
    classes.append(dict(key=key, label=label, neurons=got))
json.dump(dict(source='NeuroMorpho.org (Ascoli et al. 2007), standardised CNG reconstructions', classes=classes), open(OUT, 'w'), separators=(',', ':'), allow_nan=False)
print('wrote', OUT, os.path.getsize(OUT) // 1024, 'KB')
