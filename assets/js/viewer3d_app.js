/* ============================================================================
   Unified 30-PDB 3Dmol.js WebGL Studio
   Automatically consumes window.ATLAS_DATA.pdbs (including future Computer #2 studies)
   ============================================================================ */

(function () {
  window.initViewer3DStudio = function () {
    const D = window.ATLAS_DATA;
    if (!D || !D.pdbs || !D.pdbs.length) return;

    const params = new URLSearchParams(window.location.search);
    const reqPdb = params.get('pdb');
    const reqWave = params.get('wave') || 'all';

    const elFilter = document.getElementById('v3d-wave-filter');
    const elSearch = document.getElementById('v3d-search');
    const elList = document.getElementById('v3d-struct-list');
    const elTitle = document.getElementById('v3d-active-title');
    const elSub = document.getElementById('v3d-active-sub');
    const elLigs = document.getElementById('v3d-ligands');
    const elDl = document.getElementById('btn-v3d-dl');
    const elStudy = document.getElementById('btn-v3d-study');
    const badge = document.getElementById('v3d-count-badge');
    if (badge) badge.textContent = `${D.pdbs.length} Crystal-Aligned Multi-Ligand Complexes`;

    // Build wave filter options dynamically
    const waveMap = new Map();
    for (const p of D.pdbs) {
      waveMap.set(p.study_slug, (waveMap.get(p.study_slug) || 0) + 1);
    }
    const studyTitles = {};
    for (const s of D.studies) studyTitles[s.slug] = s.wave_badge;

    elFilter.innerHTML = `<option value="all">All Studies (${D.pdbs.length} Complexes)</option>` +
      Array.from(waveMap.entries()).map(([slug, cnt]) =>
        `<option value="${slug}" ${slug === reqWave ? 'selected' : ''}>${studyTitles[slug] || slug} (${cnt})</option>`
      ).join('');

    let viewer = null;
    let currentPdb = null;
    let visibleLigs = new Set();
    let showSurface = false;
    let spinning = false;
    let surfaceObj = null;

    function ensureViewer() {
      if (!viewer && window.$3Dmol) {
        viewer = window.$3Dmol.createViewer(document.getElementById('v3d-canvas'), {
          backgroundColor: '#060b16',
        });
      }
      return viewer;
    }

    function applyStyles() {
      const v = ensureViewer();
      if (!v || !currentPdb) return;
      v.setStyle({}, {});
      // Protein cartoon in sleek dark-studio slate/ice-blue
      v.setStyle({ hetflag: false }, { cartoon: { color: '#64748b', opacity: 0.88 } });
      // Highlight binding-site sidechains within 5 Å of crystal/first ligand
      const refLig = currentPdb.ligands[0];
      if (refLig) {
        v.addStyle(
          { hetflag: false, within: { distance: 5.0, sel: { hetflag: true, chain: refLig.chain, resn: refLig.resn } } },
          { stick: { radius: 0.14, colorscheme: 'Jmol' } }
        );
      }

      // Render toggled ligands
      for (const lig of currentPdb.ligands) {
        const key = `${lig.resn}:${lig.chain}:${lig.resi}`;
        if (visibleLigs.has(key)) {
          v.setStyle(
            { hetflag: true, chain: lig.chain, resn: lig.resn },
            { stick: { radius: lig.is_crystal ? 0.24 : 0.20, color: lig.color } }
          );
        }
      }

      v.removeAllSurfaces();
      surfaceObj = null;
      if (showSurface && refLig) {
        surfaceObj = v.addSurface(
          window.$3Dmol.SurfaceType.VDW,
          { opacity: 0.26, color: '#38bdf8' },
          { hetflag: false, within: { distance: 7.0, sel: { hetflag: true, chain: refLig.chain, resn: refLig.resn } } }
        );
      }
      v.render();
    }

    async function loadComplex(pdbObj) {
      currentPdb = pdbObj;
      elTitle.textContent = pdbObj.name;
      elSub.textContent = `${pdbObj.study_badge} · ${pdbObj.filename} (${pdbObj.size_str}) · ${pdbObj.ligands.length} ligand layers`;
      elDl.href = pdbObj.path;
      elStudy.href = `studies/${pdbObj.study_slug}/index.html`;

      // Highlight active button
      elList.querySelectorAll('.struct-item').forEach(b => b.classList.toggle('active', b.dataset.id === pdbObj.id));

      // Default show crystal + first 2 poses for crisp readability
      visibleLigs = new Set();
      pdbObj.ligands.forEach((l, idx) => {
        if (idx < 3) visibleLigs.add(`${l.resn}:${l.chain}:${l.resi}`);
      });

      renderLigandToggles();

      const v = ensureViewer();
      if (!v) return;
      try {
        const resp = await fetch(pdbObj.path);
        if (!resp.ok) throw new Error('HTTP ' + resp.status);
        const pdbText = await resp.text();
        v.clear();
        v.addModel(pdbText, 'pdb');
        v.resize();
        applyStyles();
        const refLig = pdbObj.ligands[0];
        const doZoom = () => {
          v.resize();
          if (refLig) {
            v.zoomTo({ hetflag: true, chain: refLig.chain, resn: refLig.resn }, 250);
            v.zoom(0.82, 200);
          } else {
            v.zoomTo({}, 250);
          }
          v.render();
        };
        doZoom();
        requestAnimationFrame(doZoom);
      } catch (err) {
        elSub.textContent = 'Error loading PDB: ' + err.message;
      }
    }

    function renderLigandToggles() {
      if (!currentPdb) return;
      elLigs.innerHTML = currentPdb.ligands.map(l => {
        const key = `${l.resn}:${l.chain}:${l.resi}`;
        const checked = visibleLigs.has(key) ? 'checked' : '';
        return `
          <label class="ligand-toggle">
            <input type="checkbox" data-key="${key}" ${checked} />
            <span class="swatch" style="background:${l.color};"></span>
            <span style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${l.label}">
              <strong>${l.resn}</strong> (${l.chain}) · ${l.label}
            </span>
          </label>`;
      }).join('');

      elLigs.querySelectorAll('input[type="checkbox"]').forEach(cb => {
        cb.onchange = () => {
          if (cb.checked) visibleLigs.add(cb.dataset.key);
          else visibleLigs.delete(cb.dataset.key);
          applyStyles();
        };
      });
    }

    function renderList() {
      const wf = elFilter.value;
      const q = elSearch.value.trim().toLowerCase();
      const filtered = D.pdbs.filter(p => {
        if (wf !== 'all' && p.study_slug !== wf) return false;
        if (q && !(p.name.toLowerCase().includes(q) || p.filename.toLowerCase().includes(q) || p.study_badge.toLowerCase().includes(q))) return false;
        return true;
      });
      elList.innerHTML = filtered.map(p => `
        <button class="struct-item ${currentPdb && currentPdb.id === p.id ? 'active' : ''}" data-id="${p.id}">
          <span class="st-name">${p.name}</span>
          <span class="st-meta">${p.study_badge.split('·')[0].trim()} · ${p.ligands.length} poses · ${p.size_str}</span>
        </button>
      `).join('') || '<p style="color:#94a3b8;font-size:0.83rem;">No matching structures.</p>';

      elList.querySelectorAll('.struct-item').forEach(btn => {
        btn.onclick = () => {
          const found = D.pdbs.find(p => p.id === btn.dataset.id);
          if (found) loadComplex(found);
        };
      });
      return filtered;
    }

    elFilter.onchange = () => {
      const f = renderList();
      if (f.length && (!currentPdb || !f.some(x => x.id === currentPdb.id))) loadComplex(f[0]);
    };
    elSearch.oninput = renderList;

    document.getElementById('btn-v3d-zoom').onclick = () => {
      if (!viewer || !currentPdb) return;
      const refLig = currentPdb.ligands[0];
      if (refLig) { viewer.zoomTo({ hetflag: true, chain: refLig.chain, resn: refLig.resn }, 500); viewer.zoom(0.75, 300); }
      else viewer.zoomTo({}, 500);
    };
    document.getElementById('btn-v3d-surf').onclick = () => { showSurface = !showSurface; applyStyles(); };
    document.getElementById('btn-v3d-spin').onclick = () => {
      spinning = !spinning;
      if (viewer) viewer.spin(spinning ? 'y' : false);
    };

    const initialList = renderList();
    let initial = D.pdbs.find(p => p.id === reqPdb) || initialList[0] || D.pdbs[0];
    // Wait briefly if 3Dmol deferred script still initializing
    const boot = () => {
      if (window.$3Dmol) loadComplex(initial);
      else setTimeout(boot, 100);
    };
    boot();
  };
})();
