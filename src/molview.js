// Structure viewer: opens the real PDB entry behind a protein in Mol* (molstar.org, the viewer used by RCSB PDB and
// PDBe), vendored in vendor/molstar. Loaded only when first opened; coordinates are fetched from RCSB.
let viewer = null, loading = null;
const $ = (id) => document.getElementById(id);
function lib() {
  return loading || (loading = new Promise((ok, bad) => {
    const l = document.createElement('link'); l.rel = 'stylesheet'; l.href = './vendor/molstar/molstar.css'; document.head.append(l);
    const s = document.createElement('script'); s.src = './vendor/molstar/molstar.js'; s.onload = ok; s.onerror = () => bad(new Error('Mol* failed to load')); document.head.append(s);
  }));
}
export async function openMol(pdb, title) {
  const box = $('mol'); box.hidden = false; $('molTitle').textContent = `${title} — PDB ${pdb}`; $('molMsg').textContent = 'Loading structure from RCSB…';
  try {
    await lib();
    if (!viewer) viewer = await window.molstar.Viewer.create('molView', { layoutIsExpanded: false, layoutShowControls: false, layoutShowSequence: false, layoutShowRemoteState: false, layoutShowLog: false, layoutShowLeftPanel: false,
      viewportShowExpand: false, viewportShowSelectionMode: false, viewportShowAnimation: false, collapseLeftPanel: true, pdbProvider: 'rcsb', emdbProvider: 'rcsb' });
    await viewer.plugin.clear(); viewer.plugin.handleResize && viewer.plugin.handleResize(); await viewer.loadPdb(pdb); $('molMsg').textContent = '';
    const c = viewer.plugin.canvas3d; if (c) c.setProps({ renderer: { backgroundColor: 0x050916 }, postprocessing: { occlusion: { name: 'on', params: { ...c.props.postprocessing.occlusion.params } }, outline: { name: 'on', params: { ...(c.props.postprocessing.outline.params || {}), scale: 1, threshold: .33 } } } });
  } catch (e) { $('molMsg').textContent = 'Could not load the structure (' + e.message + '). It needs internet access to rcsb.org.'; console.log('molstar', e.message); }
}
export function initMol() {
  $('molClose').onclick = () => { $('mol').hidden = true; };
  document.addEventListener('click', (e) => { const b = e.target.closest('[data-pdb]'); if (b) openMol(b.dataset.pdb, b.dataset.name || ''); });
}
