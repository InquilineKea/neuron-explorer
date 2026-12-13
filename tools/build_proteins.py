#!/usr/bin/env python3
"""Turn PDB / OPM structures into compact molecular-surface meshes (hi + lo LOD) for the explorer.
Output: assets/proteins.bin  = uint32 header length | JSON header | binary payload.
Coordinates are nanometres. Membrane entries: +Y = OPM 'out' side, origin at mid-bilayer.
Others: centred on centroid, principal axes along x>y>z."""
import sys, os, gzip, json, struct, urllib.request, concurrent.futures as cf
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree
from skimage import measure
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pdb_map import PDB
CACHE = os.path.expanduser('~/data/pdb'); os.makedirs(CACHE, exist_ok=True)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets', 'proteins.bin')
NUC = {'A', 'C', 'G', 'U', 'DA', 'DC', 'DG', 'DT', 'PSU', '5MC', 'OMG', 'OMC', 'OMU', 'A2M', 'H2U', '2MG', 'M2G', '7MG', '1MA', '5MU', 'YYG'}
WAT = {'HOH', 'WAT', 'DUM', 'DOD'}

def get(url, path):
    if not os.path.exists(path):
        try:
            with urllib.request.urlopen(url, timeout=120) as r, open(path, 'wb') as f: f.write(r.read())
        except Exception: return None
    return path

def parse_pdb(path):
    xyz, chain, nuc = [], [], []
    for l in open(path, errors='ignore'):
        if l.startswith('ENDMDL'): break
        if not (l.startswith('ATOM') or l.startswith('HETATM')): continue
        res = l[17:20].strip()
        if res in WAT or l[76:78].strip() == 'H' or l[12:16].strip().startswith('H'): continue
        if l.startswith('HETATM') and res not in NUC: continue
        try: xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
        except ValueError: continue
        chain.append(l[21]); nuc.append(res in NUC)
    return np.array(xyz, np.float32), chain, np.array(nuc)

def parse_cif(path):
    xyz, chain, nuc = [], [], []
    cols, in_loop, model0 = [], False, None
    with gzip.open(path, 'rt', errors='ignore') as f:
        for l in f:
            if l.startswith('_atom_site.'): cols.append(l.strip().split('.')[1]); in_loop = True; continue
            if not in_loop: continue
            if l.startswith('#') or l.startswith('loop_') or l.startswith('_'):
                if xyz: break
                in_loop = False; cols = []; continue
            t = l.split()
            if len(t) < len(cols): continue
            if 'ix' not in locals():
                ix = {c: i for i, c in enumerate(cols)}; iX, iY, iZ = ix['Cartn_x'], ix['Cartn_y'], ix['Cartn_z']
                iE, iR, iC, iM, iG = ix['type_symbol'], ix['label_comp_id'], ix['label_asym_id'], ix.get('pdbx_PDB_model_num'), ix['group_PDB']
            if iM is not None:
                if model0 is None: model0 = t[iM]
                elif t[iM] != model0: break
            res = t[iR]
            if t[iE] == 'H' or t[iE] == 'D' or res in WAT: continue
            if t[iG] == 'HETATM' and res not in NUC: continue
            xyz.append((float(t[iX]), float(t[iY]), float(t[iZ]))); chain.append(t[iC]); nuc.append(res in NUC)
    return np.array(xyz, np.float32), chain, np.array(nuc)

def load(key, ids, mem):
    for pid in ids.split(','):
        if mem:
            p = get(f'https://opm-assets.storage.googleapis.com/pdb/{pid.lower()}.pdb', f'{CACHE}/{pid}_opm.pdb')
            if p:
                xyz, ch, nuc = parse_pdb(p)
                if len(xyz) > 200: return pid, 'opm', xyz, ch, nuc
        else:
            p = get(f'https://files.rcsb.org/download/{pid}-assembly1.cif.gz', f'{CACHE}/{pid}_a1.cif.gz')
            if p:
                xyz, ch, nuc = parse_cif(p)
                if len(xyz) > 50: return pid, 'rcsb', xyz, ch, nuc
    if mem:  # no OPM entry: fall back to the biological assembly, orient in JS by matching the placeholder
        return load(key, ids, 0)[:1] + ('rcsb-mem',) + load(key, ids, 0)[2:]
    raise RuntimeError('no structure for ' + key)

def surface(xyz, h, sigma):
    """gaussian molecular surface; h = voxel (nm), sigma = blur (nm)"""
    pad = 3 * sigma + 2 * h; lo = xyz.min(0) - pad; n = np.ceil((xyz.max(0) + pad - lo) / h).astype(int) + 1
    idx = np.floor((xyz - lo) / h).astype(int); vol = np.zeros(n, np.float32)
    np.add.at(vol, (idx[:, 0], idx[:, 1], idx[:, 2]), 1.0)
    sv = sigma / h; vol = ndimage.gaussian_filter(vol, sv, mode='constant')
    iso = min(0.3 * 48.0 * h ** 3, 0.42 * float(vol.max()))  # ~1/3 of bulk heavy-atom density
    v, f, nrm, _ = measure.marching_cubes(vol, iso, allow_degenerate=False)
    # keep it one solid: drop tiny floating islands
    return v, f, -nrm, vol, lo

def mesh_for(xyz, target, smin):
    size = (xyz.max(0) - xyz.min(0)).max(); h = max(size / 46, 0.09); best = None
    for it in range(8):
        sigma = max(smin, 1.15 * h)
        v, f, nrm, vol, lo = surface(xyz, h, sigma); best = (v, f, nrm, vol, lo, h, sigma)
        r = len(f) / target
        if 0.8 < r < 1.2: break
        h = max(h * np.sqrt(r), 0.06)
    return best

def weld(v, f, nrm):
    used = np.unique(f); remap = -np.ones(len(v), int); remap[used] = np.arange(len(used))
    return v[used], remap[f], nrm[used]

def build(key):
    ids, mem = PDB[key]; pid, src, xyz, ch, nuc = load(key, ids, mem)
    xyz = xyz / 10.0  # nm
    if src == 'opm': xyz = np.stack([xyz[:, 0], xyz[:, 2], -xyz[:, 1]], 1)  # membrane normal z -> y
    else:
        c = xyz.mean(0); xyz = xyz - c; w, V = np.linalg.eigh(np.cov(xyz.T)); V = V[:, ::-1]
        if np.linalg.det(V) < 0: V[:, 2] *= -1
        xyz = xyz @ V
    n = len(xyz); chains = {c: i for i, c in enumerate(dict.fromkeys(ch))}; cid = np.array([chains[c] for c in ch])
    tree = cKDTree(xyz)
    hi_t = 6000 if n < 4000 else 9500 if n < 40000 else 15000
    lo_t = 140 if n < 4000 else 260 if n < 40000 else 420
    out = {'pdb': pid, 'src': src, 'atoms': int(n), 'chains': len(chains), 'mem': 1 if src == 'opm' else 0}
    TINT = np.array([[1, 1, 1], [.80, .86, .95], [.95, .84, .80], [.84, .95, .82], [.93, .93, .74], [.88, .80, .95], [.76, .93, .93], [.97, .88, .93]], np.float32)
    blobs = []
    for name, target, smin in (('hi', hi_t, 0.17), ('lo', lo_t, 0.3)):
        v, f, nrm, vol, lo, h, sigma = mesh_for(xyz, target, smin)
        v, f, nrm = weld(v, f, nrm)
        # ambient occlusion from a wide blur of the density: buried / concave vertices are darker
        wide = ndimage.gaussian_filter(vol, max(2.2, 0.55 / h), mode='constant')
        occ = ndimage.map_coordinates(wide, (v + nrm * 1.5).T, order=1, mode='nearest')
        a, b = np.percentile(occ, [4, 96]); ao = 1.0 - 0.62 * np.clip((occ - a) / max(b - a, 1e-9), 0, 1)
        p = v * h + lo
        _, near = tree.query(p); t = TINT[cid[near] % len(TINT)].copy()
        if len(chains) > len(TINT): t *= (0.86 + 0.14 * ((cid[near] // len(TINT)) % 2))[:, None]
        t[nuc[near]] = (1.0, 0.72, 0.42)
        if nuc.any() and not nuc.all(): t[~nuc[near]] *= 0.9
        col = np.clip(t * ao[:, None], 0, 1)
        nrm = nrm / np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-9)
        bmin = p.min(0); bmax = p.max(0); q = np.round((p - bmin) / (bmax - bmin) * 65535).astype(np.uint16)
        parts = [q.tobytes(), np.round(nrm * 127).astype(np.int8).tobytes(), np.round(col * 255).astype(np.uint8).tobytes(), f.astype(np.uint16).tobytes()]
        assert len(p) < 65536
        out[name] = {'nv': int(len(p)), 'nt': int(len(f)), 'min': [float(x) for x in bmin], 'max': [float(x) for x in bmax]}
        blobs.append(b''.join(parts))
    print(f"{key:13s} {pid} {src:8s} atoms {n:7d} chains {len(chains):3d} hi {out['hi']['nt']:5d} lo {out['lo']['nt']:4d} size {np.ptp(xyz,0).round(1)}", flush=True)
    return key, out, blobs

if __name__ == '__main__':
    keys = sys.argv[1:] or list(PDB)
    with cf.ProcessPoolExecutor(7) as ex: res = list(ex.map(build, keys))
    header, payload, off = {}, [], 0
    for key, out, blobs in res:
        for name, b in zip(('hi', 'lo'), blobs):
            pad = (-len(b)) % 4; out[name]['off'] = off; payload.append(b + b'\0' * pad); off += len(b) + pad
        header[key] = out
    hj = json.dumps(header, separators=(',', ':')).encode(); hj += b' ' * ((-len(hj)) % 4)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'wb') as f: f.write(struct.pack('<I', len(hj))); f.write(hj); [f.write(b) for b in payload]
    print('wrote', OUT, os.path.getsize(OUT) // 1024, 'KB', len(header), 'structures')
