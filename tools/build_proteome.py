#!/usr/bin/env python3
"""Measured protein abundance for the catalogue -> assets/proteome.json.
PaxDb 5.0 mouse brain / cortex / cerebellum / midbrain mass-spec abundance (ppm of all protein molecules),
STRING 12 names/annotations, Human Protein Atlas subcellular locations (antibody imaging)."""
import gzip, json, os, re, csv
D = os.path.expanduser('~/data/prot'); R = os.path.join(os.path.dirname(__file__), '..')
name = {}; ann = {}
for f in ('string_info.gz', 'string_info115.gz'):  # PaxDb 5 uses STRING 11.5 ids; v12 fills the rest
    for l in gzip.open(f'{D}/{f}', 'rt'):
        if l[0] == '#': continue
        a = l.rstrip('\n').split('\t'); name[a[0]] = a[1]; ann[a[1]] = a[3].split(';')[0].rstrip('.')[:90]
def pax(f):
    d = {}
    for l in open(f'{D}/{f}'):
        if l[0] == '#': continue
        a = l.split('\t'); g = name.get(a[0]); v = float(a[-1])
        if g and v > d.get(g, 0): d[g] = v
    return d
sets = dict(brain=pax('paxdb_brain.txt'), cortex=pax('pax_CEREBRAL_CORTEX-integrated.txt'), cerebellum=pax('pax_CEREBELLUM-integrated.txt'), midbrain=pax('pax_Midbrain_geiger_2013.txt'))
rank = {g: i + 1 for i, (g, v) in enumerate(sorted(sets['brain'].items(), key=lambda kv: -kv[1]))}
hpa = {}
for r in csv.DictReader(open(f'{D}/subcellular_location.tsv'), delimiter='\t'):
    loc = ';'.join(x for x in (r['Main location'], r['Additional location']) if x)
    if loc: hpa[r['Gene name'].upper()] = [loc.replace(';', ', ')[:70], r['Reliability']]
src = open(f'{R}/src/atlas.js').read(); i = src.index('export const GENE = {'); GENE = dict(re.findall(r"(\w+): '(\w+)'", src[i:src.index('};', i)]))
def row(g): return [g] + [round(sets[k].get(g, 0), 1) for k in ('brain', 'cortex', 'cerebellum', 'midbrain')] + [rank.get(g, 0)]
ids = {k: row(g) for k, g in GENE.items()}
byGene = {}
for k, g in GENE.items(): byGene.setdefault(g, k)
ALIAS = [(r'^Tub[ab]', 'tubulin'), (r'^Hb[ab]-', 'rbc'), (r'^Atp5', 'atp_synthase'), (r'^Ywha', 'p1433'), (r'^Eno1', 'enolase'), (r'^Actg1$', 'actin_g'), (r'^Hsp90a', 'hsp90'), (r'^Rp[ls]\d', 'ribosome'),
    (r'^Hnrnp', 'hnrnp'), (r'^H3f3|^Hist', 'nucleosome'), (r'^Ldhb$', 'ldh'), (r'^Eef1a2$', 'eef1a'), (r'^Sncb$', 'synuclein'), (r'^Aldoc$', 'aldolase'), (r'^Nef[mh]$|^Ina$', 'neurofilament'), (r'^Vdac', 'vdac'),
    (r'^Atp6v', 'vatpase'), (r'^Stx1', 'snare'), (r'^Sptan1$', 'spectrin'), (r'^Dpysl|^Crmp1', 'crmp2'), (r'^Prdx', 'prdx'), (r'^Mdh', 'mdh'), (r'^Atp1a', 'nka'), (r'^Camk2', 'camkii'), (r'^Calm', 'calmodulin'), (r'^Slc25a[45]$', 'ant'),
    (r'^Cox|^Ndufs|^Uqcr', 'respirasome'), (r'^Hspa5$', 'bip'), (r'^Syn[12]$', 'synapsin'), (r'^Snap25$|^Vamp2$', 'snare'), (r'^Gnb|^Gnao|^Gnai', 'gprotein'), (r'^Ap2', 'ap2'), (r'^Dnm', 'dynamin'), (r'^Cct', 'tric'), (r'^Psm', 'proteasome')]
INFOSRC = open(f'{R}/src/data.js').read()
def model(g):
    if g in byGene: return byGene[g]
    for rx, k in ALIAS:
        if re.search(rx, g) and re.search(r'\b' + k + r': \{', INFOSRC): return k
    return ''
top = [[g, round(v, 1), ann.get(g, ''), model(g)] for g, v in sorted(sets['brain'].items(), key=lambda kv: -kv[1])[:150] if not g.startswith('Gm')]
loc = {g: hpa[g.upper()] for g in set(GENE.values()) | {t[0] for t in top} if g.upper() in hpa}
out = dict(source='PaxDb 5.0 integrated mouse brain proteome (mass spectrometry; ppm = molecules per million protein molecules)',
    sets=['Whole brain', 'Cerebral cortex', 'Cerebellum', 'Midbrain'], n=len(sets['brain']), ids=ids, top=top, loc=loc,
    locSource='Human Protein Atlas subcellular section (antibody imaging in human cell lines, not neurons)')
json.dump(out, open(f'{R}/assets/proteome.json', 'w'), separators=(',', ':'), allow_nan=False)
miss = [k for k, v in ids.items() if not v[1]]
print(len(ids), 'ids,', len(miss), 'without brain abundance:', ' '.join(miss)); print('top', [t[0] + ('*' if t[3] else '') for t in top[:40]]); print(os.path.getsize(f'{R}/assets/proteome.json') // 1024, 'KB')
for k in ['psd95', 'camkii', 'syngap', 'shank', 'homer', 'gkap', 'ampar', 'nmdar', 'neurogranin', 'th', 'calbindin']: print(k, ids.get(k))
