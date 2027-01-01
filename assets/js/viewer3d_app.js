/* ============================================================================
   Unified 3Dmol.js WebGL Studio (All Studies 1–24 + Extensions)
   Automatically consumes window.ATLAS_DATA.pdbs in strict Study order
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
    const elCanvas = document.getElementById('v3d-canvas');
    const badge = document.getElementById('v3d-count-badge');
    if (badge) badge.textContent = `${D.pdbs.length} Crystal, Cryo-EM & Co-Folded Complexes`;

    // Build study filter options strictly in Study 1 -> Study N order
    const waveMap = new Map();
    for (const p of D.pdbs) {
      waveMap.set(p.study_slug, (waveMap.get(p.study_slug) || 0) + 1);
    }
    const orderedEntries = [];
    for (const s of D.studies) {
      if (waveMap.has(s.slug)) {
        orderedEntries.push([s.slug, s.wave_badge, waveMap.get(s.slug)]);
      }
    }

    elFilter.innerHTML = `<option value="all">All Studies (${D.pdbs.length} Complexes)</option>` +
      orderedEntries.map(([slug, label, cnt]) =>
        `<option value="${slug}" ${slug === reqWave ? 'selected' : ''}>${label} (${cnt})</option>`
      ).join('');

    const CHAIN_PALETTE = ['#64748b', '#14b8a6', '#f59e0b', '#fb7185', '#a78bfa', '#38bdf8', '#34d399'];
    let viewer = null;
    let currentPdb = null;
    let visibleLigs = new Set();
    let showPpiInterface = true;
    let showSurface = false;
    let spinning = false;
    let loadSeq = 0;

    // Non-blocking loading indicator overlaid inside canvas container
    const statusPill = document.createElement('div');
    statusPill.style.cssText =
      'position:absolute;top:12px;left:12px;z-index:10;padding:5px 11px;border-radius:8px;' +
      'background:rgba(15,23,42,0.88);border:1px solid #334a73;color:#7dd3fc;' +
      'font-size:12px;font-weight:700;font-family:var(--font-mono);pointer-events:none;display:none;';
    elCanvas.appendChild(statusPill);

    function setLoading(msg) {
      if (msg) {
        statusPill.textContent = msg;
        statusPill.style.display = 'block';
      } else {
        statusPill.style.display = 'none';
      }
    }

    function ensureViewer() {
      if (!viewer && window.$3Dmol) {
        viewer = window.$3Dmol.createViewer(elCanvas, {
          backgroundColor: '#060b16',
        });
        // Keep WebGL viewport crisp on layout/window resizes
        if (window.ResizeObserver) {
          const ro = new ResizeObserver(() => {
            if (viewer) {
              viewer.resize();
              viewer.render();
            }
          });
          ro.observe(elCanvas);
        } else {
          window.addEventListener('resize', () => {
            if (viewer) {
              viewer.resize();
              viewer.render();
            }
          });
        }
      }
      return viewer;
    }

    function getLigandSel(v, lig) {
      if (!v || !lig) return null;
      const exact = { hetflag: true, chain: lig.chain, resn: lig.resn };
      if (v.selectedAtoms(exact).length > 0) return exact;
      const byResn = { hetflag: true, resn: lig.resn };
      if (v.selectedAtoms(byResn).length > 0) return byResn;
      return null;
    }

    function applyStyles(skipRender) {
      const v = ensureViewer();
      if (!v || !currentPdb) return;
      v.setStyle({}, {});
      const chains = currentPdb.chains || [];
      if (chains.length > 1) {
        // Color multi-chain PPI / co-folded complexes distinctly by chain
        const multiCols = ['#38bdf8', '#14b8a6', '#f59e0b', '#fb7185', '#a78bfa', '#34d399', '#64748b'];
        chains.forEach((ch, idx) => {
          v.setStyle({ hetflag: false, chain: ch }, { cartoon: { color: multiCols[idx % multiCols.length], opacity: 0.90 } });
        });
        if (showPpiInterface) {
          const c0 = chains[0];
          const otherChains = chains.slice(1);
          v.addStyle(
            { hetflag: false, chain: c0, within: { distance: 4.5, sel: { hetflag: false, chain: otherChains } } },
            { stick: { radius: 0.16, colorscheme: 'cyanCarbon' } }
          );
          v.addStyle(
            { hetflag: false, chain: otherChains, within: { distance: 4.5, sel: { hetflag: false, chain: c0 } } },
            { stick: { radius: 0.16, colorscheme: 'greenCarbon' } }
          );
        }
      } else {
        // Single-chain receptor cartoon in sleek dark-studio slate
        v.setStyle({ hetflag: false }, { cartoon: { color: '#64748b', opacity: 0.88 } });
      }

      // Highlight binding-site sidechains within 5 Å of crystal/first ligand
      const refSel = getLigandSel(v, currentPdb.ligands[0]);
      if (refSel) {
        v.addStyle(
          { hetflag: false, within: { distance: 5.0, sel: refSel } },
          { stick: { radius: 0.14, colorscheme: 'Jmol' } }
        );
      }

      // Render toggled ligands
      for (const lig of currentPdb.ligands) {
        const key = `${lig.resn}:${lig.chain}:${lig.resi}`;
        if (visibleLigs.has(key)) {
          const lSel = getLigandSel(v, lig);
          if (lSel) {
            v.setStyle(
              lSel,
              { stick: { radius: lig.is_crystal ? 0.24 : 0.20, color: lig.color } }
            );
          }
        }
      }

      v.removeAllSurfaces();
      if (showSurface) {
        if (refSel) {
          v.addSurface(
            window.$3Dmol.SurfaceType.VDW,
            { opacity: 0.26, color: '#38bdf8' },
            { hetflag: false, within: { distance: 7.0, sel: refSel } }
          );
        } else if (chains.length > 1) {
          v.addSurface(
            window.$3Dmol.SurfaceType.VDW,
            { opacity: 0.22, color: '#14b8a6' },
            { hetflag: false, chain: chains[0], within: { distance: 6.0, sel: { hetflag: false, chain: chains.slice(1) } } }
          );
        }
      }
      if (!skipRender) v.render();
    }

    function framePocket(zoomFactor) {
      const v = ensureViewer();
      if (!v || !currentPdb) return;
      v.resize();
      const refSel = getLigandSel(v, currentPdb.ligands[0]);
      const chains = currentPdb.chains || [];
      if (refSel) {
        v.zoomTo(refSel, 0);
        v.zoom(zoomFactor || 0.78, 0);
      } else if (chains.length > 1) {
        const ifaceSel = { hetflag: false, chain: chains[0], within: { distance: 5.5, sel: { hetflag: false, chain: chains.slice(1) } } };
        if (v.selectedAtoms(ifaceSel).length > 0) {
          v.zoomTo(ifaceSel, 0);
          v.zoom(0.82, 0);
        } else {
          v.zoomTo({}, 0);
        }
      } else {
        v.zoomTo({}, 0);
      }
      v.render();
    }

    function frameFullComplex() {
      const v = ensureViewer();
      if (!v || !currentPdb) return;
      v.resize();
      v.zoomTo({}, 0);
      v.zoom(0.95, 0);
      v.render();
    }

    async function loadComplex(pdbObj) {
      const mySeq = ++loadSeq;
      currentPdb = pdbObj;
      const chains = pdbObj.chains || [];
      const ppiNote = chains.length > 1 ? ` · ${chains.length}-chain PPI` : '';
      elTitle.textContent = pdbObj.name;
      elSub.textContent = `${pdbObj.study_badge} · ${pdbObj.filename} (${pdbObj.size_str}) · ${pdbObj.ligands.length} ligand layers${ppiNote}`;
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
      setLoading(`Loading ${pdbObj.name} (${pdbObj.size_str})...`);
      try {
        const resp = await fetch(pdbObj.path);
        if (!resp.ok) throw new Error('HTTP ' + resp.status);
        const pdbText = await resp.text();
        if (mySeq !== loadSeq) return; // Superseded by a newer selection

        v.spin(false);
        v.clear();
        v.addModel(pdbText, 'pdb');
        applyStyles(true);
        framePocket(0.78);
        if (spinning) v.spin('y');
        setLoading(null);
      } catch (err) {
        if (mySeq !== loadSeq) return;
        setLoading(null);
        elSub.textContent = 'Error loading PDB: ' + err.message;
      }
    }

    function renderLigandToggles() {
      if (!currentPdb) return;
      const chains = currentPdb.chains || [];
      const ifaces = currentPdb.interfaces || [];
      let ppiHtml = '';
      if (chains.length > 1) {
        const ifaceDesc = ifaces.length ? ifaces[0].label : `Multi-Chain PPI Contact Sticks (${chains.join(' × ')}, <4.5 Å)`;
        ppiHtml = `
          <label class="ligand-toggle" style="border-color:rgba(20,184,166,0.45);">
            <input type="checkbox" id="cb-ppi-iface" ${showPpiInterface ? 'checked' : ''} />
            <span class="swatch" style="background:#14b8a6;"></span>
            <span style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${ifaceDesc}">
              <strong>PPI 4.5 Å</strong> · ${ifaceDesc}
            </span>
          </label>`;
      }
      const ligHtml = currentPdb.ligands.map(l => {
        const key = `${l.resn}:${l.chain}:${l.resi}`;
        const checked = visibleLigs.has(key) ? 'checked' : '';
        return `
          <label class="ligand-toggle">
            <input type="checkbox" class="cb-lig-layer" data-key="${key}" ${checked} />
            <span class="swatch" style="background:${l.color};"></span>
            <span style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${l.label}">
              <strong>${l.resn}</strong> (${l.chain}) · ${l.label}
            </span>
          </label>`;
      }).join('');
      elLigs.innerHTML = (ppiHtml + ligHtml) || '<span style="color:#94a3b8;font-size:0.82rem;">Single-chain apo reference structure (use Full Receptor / Spin above).</span>';

      const ppiCb = document.getElementById('cb-ppi-iface');
      if (ppiCb) {
        ppiCb.onchange = () => {
          showPpiInterface = ppiCb.checked;
          applyStyles(false);
        };
      }
      elLigs.querySelectorAll('.cb-lig-layer').forEach(cb => {
        cb.onchange = () => {
          if (cb.checked) visibleLigs.add(cb.dataset.key);
          else visibleLigs.delete(cb.dataset.key);
          applyStyles(false);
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
      elList.innerHTML = filtered.map(p => {
        const nCh = (p.chains || []).length;
        const layerBadge = p.ligands.length
          ? `${p.ligands.length} poses${nCh > 1 ? ` + ${nCh}ch PPI` : ''}`
          : (nCh > 1 ? `${nCh}-chain PPI` : 'apo ref');
        return `
        <button class="struct-item ${currentPdb && currentPdb.id === p.id ? 'active' : ''}" data-id="${p.id}">
          <span class="st-name">${p.name}</span>
          <span class="st-meta">${p.study_badge.split('·')[0].trim()} · ${layerBadge} · ${p.size_str}</span>
        </button>`;
      }).join('') || '<p style="color:#94a3b8;font-size:0.83rem;">No matching structures.</p>';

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

    document.getElementById('btn-v3d-zoom').onclick = () => framePocket(0.75);
    const btnFull = document.getElementById('btn-v3d-full');
    if (btnFull) btnFull.onclick = () => frameFullComplex();
    document.getElementById('btn-v3d-surf').onclick = () => { showSurface = !showSurface; applyStyles(false); };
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
