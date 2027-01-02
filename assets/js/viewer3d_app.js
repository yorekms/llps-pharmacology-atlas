/* ============================================================================
   Unified 3Dmol.js WebGL Studio (All Studies 1–25 + Extensions)
   Features: Pure-White Goodsell Print Mode, Spacefill/Cartoon toggle,
             Experimental vs. Boltz-2 Provenance & B-Factor/pLDDT Coloring,
             Click-to-Inspect Residue Tooltip, 2-Click Atomic Å Distance Ruler,
             Clinical Mutant & Phosphosite Highlights, RCSB/CD-CODE Deep Links,
             Shareable 3D Camera URLs, and 300-DPI Publication PNG Export
   ============================================================================ */

(function () {
  // Curated pathogenic mutation & regulatory phosphosite loci for instant 3D highlight
  const CLINICAL_SITES = [
    { match: /8fhd|nav16/i, sites: [
      { resi: 1617, label: 'p.R1617Q (DIV S4)' }, { resi: 1561, label: 'F1561 Plug' },
      { resi: 1768, label: 'p.N1768D (S6)' }, { resi: 1877, label: 'p.N1877S (CTD)' }, { resi: 767, label: 'p.T767I' }
    ]},
    { match: /9ayg|cav32/i, sites: [{ resi: 1549, label: 'p.M1549V (DIII-S6 Lock)' }] },
    { match: /2z5v|myd88/i, sites: [{ resi: 265, label: 'p.L265P (Oncogenic)' }, { resi: 196, label: 'p.R196C (BB-Loop LoF)' }] },
    { match: /2y92|tirap/i, sites: [{ resi: 180, label: 'p.S180L (Sepsis-Protective)' }] },
    { match: /1yhn|rilp/i,  sites: [{ resi: 22, label: 'p.T22N (GDP-Locked LoF)' }, { resi: 67, label: 'Q67 Catalytic' }] },
    { match: /9x2l|c5orf51/i, sites: [{ resi: 36, label: 'Switch-I (30–44)' }, { resi: 22, label: 'T22 P-Loop' }, { resi: 67, label: 'Q67 Switch-II' }] },
    { match: /2vz6|camkii/i, sites: [{ resi: 286, label: 'Thr286 Autophosphorylation' }] },
    { match: /3ll8|pp2b|akap79/i, sites: [{ resi: 337, label: 'Pro337 (PxIxIT)' }, { resi: 340, label: 'Ile340' }, { resi: 343, label: 'Thr343' }] },
    { match: /2pze|cftr/i, sites: [{ resi: 551, label: 'p.G551D (LSGGQ)' }] },
    { match: /4fdd|kapb2|fus/i, sites: [{ resi: 521, label: 'p.R521C (ALS6)' }, { resi: 525, label: 'p.P525L (ALS6)' }] },
    { match: /4fcm|g3bp1/i, sites: [{ resi: 33, label: 'p.F33W (FG Pocket)' }] },
    { match: /4gq6|menin/i, sites: [{ resi: 327, label: 'p.M327I (Resistance)' }, { resi: 331, label: 'p.G331R' }] },
    { match: /1pk8|syn1/i, sites: [{ resi: 356, label: 'p.W356X (ATP Cleft)' }] },
    { match: /2fu3|gephyrin/i, sites: [{ resi: 375, label: 'p.G375D (MoCo)' }] },
  ];

  function extractPdbCode(pdbObj) {
    if (!pdbObj || pdbObj.provenance === 'boltz2') return null;
    const m = (pdbObj.filename || '').match(/(?:^|_)([0-9][A-Za-z0-9]{3})(?:_|\.)/);
    return m ? m[1].toUpperCase() : null;
  }

  function findClinicalSites(pdbObj) {
    if (!pdbObj) return [];
    const hay = `${pdbObj.filename} ${pdbObj.name}`;
    for (const entry of CLINICAL_SITES) {
      if (entry.match.test(hay)) return entry.sites;
    }
    return [];
  }

  window.initViewer3DStudio = function () {
    const D = window.ATLAS_DATA;
    if (!D || !D.pdbs || !D.pdbs.length) return;

    const params = new URLSearchParams(window.location.search);
    const reqPdb = params.get('pdb');
    const reqWave = params.get('wave') || 'all';
    const reqPrint = params.get('print') === '1' || params.get('theme') === 'white';
    const reqStyle = params.get('style') === 'spacefill';
    const reqConf = params.get('conf') === '1';
    const reqMuts = params.get('muts') === '1';
    let pendingView = null;
    if (params.get('view')) {
      const nums = params.get('view').split(',').map(Number);
      if (nums.length === 8 && nums.every(n => !isNaN(n))) pendingView = nums;
    }

    const elFilter = document.getElementById('v3d-wave-filter');
    const elSearch = document.getElementById('v3d-search');
    const elList = document.getElementById('v3d-struct-list');
    const elTitle = document.getElementById('v3d-active-title');
    const elSub = document.getElementById('v3d-active-sub');
    const elProvBar = document.getElementById('v3d-prov-bar');
    const elPickText = document.getElementById('v3d-pick-text');
    const btnClearRuler = document.getElementById('btn-v3d-clear-ruler');
    const elStageCard = document.getElementById('v3d-stage-card');
    const elLigs = document.getElementById('v3d-ligands');
    const elDl = document.getElementById('btn-v3d-dl');
    const elStudy = document.getElementById('btn-v3d-study');
    const elCanvas = document.getElementById('v3d-canvas');
    const badge = document.getElementById('v3d-count-badge');
    if (badge) badge.textContent = `${D.pdbs.length} Crystal, Cryo-EM & Co-Folded Complexes`;

    const btnPrint = document.getElementById('btn-v3d-print');
    const btnStyle = document.getElementById('btn-v3d-style');
    const btnConf = document.getElementById('btn-v3d-conf');
    const btnMuts = document.getElementById('btn-v3d-muts');
    const btnRuler = document.getElementById('btn-v3d-ruler');
    const btnShare = document.getElementById('btn-v3d-share');
    const btnPng = document.getElementById('btn-v3d-png');
    const btnSurf = document.getElementById('btn-v3d-surf');
    const btnSpin = document.getElementById('btn-v3d-spin');

    const waveMap = new Map();
    for (const p of D.pdbs) waveMap.set(p.study_slug, (waveMap.get(p.study_slug) || 0) + 1);
    const orderedEntries = [];
    for (const s of D.studies) {
      if (waveMap.has(s.slug)) orderedEntries.push([s.slug, s.wave_badge, waveMap.get(s.slug)]);
    }

    elFilter.innerHTML = `<option value="all">All Studies (${D.pdbs.length} Complexes)</option>` +
      orderedEntries.map(([slug, label, cnt]) =>
        `<option value="${slug}" ${slug === reqWave ? 'selected' : ''}>${label} (${cnt})</option>`
      ).join('');

    const DARK_CHAIN_PALETTE = ['#38bdf8', '#14b8a6', '#f59e0b', '#fb7185', '#a78bfa', '#34d399', '#64748b'];
    const WHITE_GOODSELL_PALETTE = ['#1d6fa5', '#0d9488', '#d97706', '#be123c', '#6d28d9', '#15803d', '#475569'];
    const METAL_COLORS = { MG: '#10b981', ZN: '#6366f1', CA: '#f59e0b', MN: '#ec4899', FE: '#ea580c', CU: '#0284c7' };

    let viewer = null;
    let currentPdb = null;
    let visibleLigs = new Set();
    let showPpiInterface = true;
    let showSurface = false;
    let spinning = false;
    let whitePrintMode = reqPrint;
    let spacefillMode = reqStyle;
    let provenanceColorMode = reqConf;
    let showMutants = reqMuts;
    let rulerMode = false;
    let rulerFirstAtom = null;
    let measurements = [];
    let loadSeq = 0;

    const statusPill = document.createElement('div');
    statusPill.style.cssText =
      'position:absolute;top:12px;left:12px;z-index:10;padding:5px 11px;border-radius:8px;' +
      'background:rgba(15,23,42,0.88);border:1px solid #334a73;color:#7dd3fc;' +
      'font-size:12px;font-weight:700;font-family:var(--font-mono);pointer-events:none;display:none;';
    elCanvas.appendChild(statusPill);

    function setLoading(msg) {
      statusPill.textContent = msg || '';
      statusPill.style.display = msg ? 'block' : 'none';
    }

    function syncControlLabels() {
      if (btnPrint) {
        btnPrint.textContent = whitePrintMode ? 'Dark Studio Mode' : 'White Print Mode';
        btnPrint.classList.toggle('btn-emerald', !whitePrintMode);
        btnPrint.classList.toggle('btn-primary', whitePrintMode);
      }
      if (btnStyle) btnStyle.textContent = spacefillMode ? 'Style: Goodsell Spacefill' : 'Style: Cartoon';
      if (btnConf) btnConf.textContent = provenanceColorMode ? 'Color: Provenance / B-Fac' : 'Color: Chains';
      if (btnMuts) {
        const hasSites = findClinicalSites(currentPdb).length > 0;
        btnMuts.textContent = showMutants ? 'Mutants/Sites: ON' : (hasSites ? 'Mutants/Sites: OFF' : 'Mutants/Sites: N/A');
        btnMuts.classList.toggle('btn-primary', showMutants);
      }
      if (btnRuler) {
        btnRuler.textContent = rulerMode ? 'Å Ruler: ON (Click 2 Atoms)' : 'Å Ruler: OFF';
        btnRuler.classList.toggle('btn-emerald', rulerMode);
      }
      if (btnClearRuler) btnClearRuler.style.display = measurements.length ? 'inline-flex' : 'none';
      if (btnSurf) btnSurf.textContent = showSurface ? 'Surface: ON' : 'Surface';
      if (btnSpin) btnSpin.textContent = spinning ? 'Spin: ON' : 'Spin';
      if (elStageCard) elStageCard.classList.toggle('print-mode', whitePrintMode);
      elCanvas.style.background = whitePrintMode ? '#ffffff' : '#060b16';
      elCanvas.style.borderColor = whitePrintMode ? '#cbd5e1' : '';
    }

    function renderProvenanceBar() {
      if (!elProvBar || !currentPdb) return;
      const isBoltz = currentPdb.provenance === 'boltz2';
      const bm = currentPdb.boltz_metrics;
      const br = currentPdb.bfactor_range || [0, 0];
      const metals = currentPdb.metals || [];
      const pdbCode = extractPdbCode(currentPdb);

      const badgeHtml = isBoltz
        ? `<span class="badge badge-violet">Boltz-2 (MIT) Co-Folded + Amber14-GBN2</span>`
        : `<span class="badge badge-emerald">Experimental X-Ray / Cryo-EM</span>`;

      let detailHtml = '';
      if (isBoltz && bm) {
        detailHtml = `<span>pTM <strong>${bm.ptm}</strong> · ipTM <strong>${bm.iptm}</strong> · Mean pLDDT <strong>${bm.mean_plddt}</strong> · <strong>${bm.res_pairs_4p5A}</strong> interface pairs (&lt;4.5 Å) · <strong>${bm.salt_bridges}</strong> salt bridges</span>`;
      } else if (isBoltz) {
        detailHtml = `<span>De novo Boltz-2 (MIT) co-folded complex relaxed with OpenMM Amber14-GBN2</span>`;
      } else if (br[1] > 1.0) {
        detailHtml = `<span>B-factor range <strong>${br[0]}–${br[1]} Å²</strong> (Blue = rigid → Rose = flexible)</span>`;
      } else {
        detailHtml = `<span>${currentPdb.engine_note || 'Experimental coordinates + AutoDock Vina / OpenMM MD'}</span>`;
      }

      const metalHtml = metals.length ? `<span class="badge badge-amber">Ions: ${metals.join(', ')}</span>` : '';
      const extLinks = [];
      if (pdbCode) {
        extLinks.push(`<a href="https://www.rcsb.org/structure/${pdbCode}" target="_blank" rel="noopener" style="font-weight:700;font-size:0.75rem;">RCSB ${pdbCode} ↗</a>`);
      }
      extLinks.push(`<a href="https://cd-code.org" target="_blank" rel="noopener" style="font-weight:700;font-size:0.75rem;">CD-CODE ↗</a>`);
      extLinks.push(`<a href="https://alphafold.ebi.ac.uk/" target="_blank" rel="noopener" style="font-weight:700;font-size:0.75rem;">AlphaFold DB ↗</a>`);
      const extHtml = `<span style="margin-left:auto;display:inline-flex;gap:0.65rem;align-items:center;">${extLinks.join('')}</span>`;

      let confLegend = '';
      if (provenanceColorMode) {
        if (isBoltz && br[1] <= 1.0) {
          confLegend = `<span class="prov-legend">Provenance Coloring: <strong style="color:#0d9488;">Teal/Gold = 4.5 Å Co-Folded Interface</strong> · <strong style="color:#6366f1;">Indigo/Slate = Predicted Scaffold</strong></span>`;
        } else if (isBoltz) {
          confLegend = `<span class="prov-legend">pLDDT Scale: <strong style="color:#1d4ed8;">&gt;90 Very High</strong> · <strong style="color:#0284c7;">70–90 Confident</strong> · <strong style="color:#d97706;">50–70 Low</strong> · <strong style="color:#dc2626;">&lt;50 Disordered</strong></span>`;
        } else if (br[1] > 1.0) {
          confLegend = `<span class="prov-legend">B-Factor Flexibility: <strong style="color:#2563eb;">Rigid Core</strong> → <strong style="color:#06b6d4;">Moderate</strong> → <strong style="color:#f59e0b;">Flexible</strong> → <strong style="color:#e11d48;">Mobile Loop</strong></span>`;
        }
      }

      elProvBar.innerHTML = `<div class="prov-row">${badgeHtml}${metalHtml}<span class="prov-detail">${detailHtml}</span>${extHtml}</div>${confLegend ? `<div class="prov-row" style="margin-top:0.35rem;">${confLegend}</div>` : ''}`;
    }

    function ensureViewer() {
      if (!viewer && window.$3Dmol) {
        viewer = window.$3Dmol.createViewer(elCanvas, {
          backgroundColor: whitePrintMode ? '#ffffff' : '#060b16',
          antialias: true,
        });
        if (window.ResizeObserver) {
          new ResizeObserver(() => { if (viewer) { viewer.resize(); viewer.render(); } }).observe(elCanvas);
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

    function drawMeasurements(v) {
      v.removeAllShapes();
      for (const m of measurements) {
        const col = whitePrintMode ? '#dc2626' : '#facc15';
        v.addCylinder({
          start: { x: m.a.x, y: m.a.y, z: m.a.z },
          end:   { x: m.b.x, y: m.b.y, z: m.b.z },
          radius: 0.11,
          color: col,
          dashed: true,
          fromCap: 1,
          toCap: 1,
        });
        v.addLabel(`${m.dist.toFixed(2)} Å`, {
          position: { x: (m.a.x + m.b.x) / 2, y: (m.a.y + m.b.y) / 2, z: (m.a.z + m.b.z) / 2 },
          backgroundColor: whitePrintMode ? '#ffffff' : '#0f172a',
          borderColor: col,
          borderThickness: 1.5,
          fontColor: whitePrintMode ? '#991b1b' : '#fef08a',
          fontSize: 12,
          inFront: true,
        });
      }
    }

    function handleAtomClick(atom) {
      if (!atom || !viewer) return;
      const label = `Chain ${atom.chain || 'A'} · ${atom.resn} ${atom.resi} · Atom ${atom.atom} (${atom.elem}) · B=${(atom.b || 0).toFixed(1)} Å²`;
      if (rulerMode) {
        if (!rulerFirstAtom) {
          rulerFirstAtom = { x: atom.x, y: atom.y, z: atom.z, tag: `${atom.chain}:${atom.resn}${atom.resi}.${atom.atom}` };
          if (elPickText) elPickText.textContent = `Ruler Point A locked: ${rulerFirstAtom.tag} — now click a second atom to measure Å distance.`;
        } else {
          const b = { x: atom.x, y: atom.y, z: atom.z, tag: `${atom.chain}:${atom.resn}${atom.resi}.${atom.atom}` };
          const dx = b.x - rulerFirstAtom.x, dy = b.y - rulerFirstAtom.y, dz = b.z - rulerFirstAtom.z;
          const dist = Math.sqrt(dx * dx + dy * dy + dz * dz);
          measurements.push({ a: rulerFirstAtom, b, dist });
          if (elPickText) elPickText.textContent = `Measured ${rulerFirstAtom.tag} ↔ ${b.tag} = ${dist.toFixed(2)} Å (${measurements.length} active ruler${measurements.length > 1 ? 's' : ''}).`;
          rulerFirstAtom = null;
          drawMeasurements(viewer);
          syncControlLabels();
          viewer.render();
        }
      } else if (elPickText) {
        // Compute distance to first ligand if present
        let extra = '';
        const refSel = getLigandSel(viewer, currentPdb && currentPdb.ligands[0]);
        if (refSel) {
          const latoms = viewer.selectedAtoms(refSel);
          if (latoms.length) {
            let minD = 1e9;
            for (const la of latoms) {
              const d = Math.hypot(atom.x - la.x, atom.y - la.y, atom.z - la.z);
              if (d < minD) minD = d;
            }
            extra = ` · ${minD.toFixed(2)} Å to ${currentPdb.ligands[0].resn}`;
          }
        }
        elPickText.textContent = `Selected: ${label}${extra}`;
      }
    }

    function applyStyles(skipRender) {
      const v = ensureViewer();
      if (!v || !currentPdb) return;

      v.setBackgroundColor(whitePrintMode ? '#ffffff' : '#060b16', 1.0);
      v.removeAllLabels();
      v.setStyle({}, {});

      const chains = currentPdb.chains || [];
      const isBoltz = currentPdb.provenance === 'boltz2';
      const br = currentPdb.bfactor_range || [0, 0];
      const palette = whitePrintMode ? WHITE_GOODSELL_PALETTE : DARK_CHAIN_PALETTE;
      const singleColor = whitePrintMode ? '#2b6cb0' : '#64748b';
      const baseStyleForColor = (col) => (
        spacefillMode
          ? { sphere: { scale: 0.92, color: col } }
          : { cartoon: { color: col, opacity: whitePrintMode ? 0.95 : 0.88 } }
      );

      if (provenanceColorMode) {
        if (isBoltz && br[1] > 1.0) {
          const plddtColor = (atom) => {
            const b = atom.b || 0;
            if (b >= 90) return '#0053d6';
            if (b >= 70) return '#0284c7';
            if (b >= 50) return '#eab308';
            return '#ef4444';
          };
          v.setStyle({ hetflag: false }, spacefillMode ? { sphere: { scale: 0.92, colorfunc: plddtColor } } : { cartoon: { colorfunc: plddtColor } });
        } else if (isBoltz) {
          chains.forEach((ch, idx) => {
            const c = idx === 0 ? (whitePrintMode ? '#4f46e5' : '#818cf8') : (whitePrintMode ? '#64748b' : '#94a3b8');
            v.setStyle({ hetflag: false, chain: ch }, baseStyleForColor(c));
          });
          if (chains.length > 1) {
            v.addStyle(
              { hetflag: false, chain: chains[0], within: { distance: 4.5, sel: { hetflag: false, chain: chains.slice(1) } } },
              spacefillMode ? { sphere: { scale: 0.96, color: '#0d9488' } } : { cartoon: { color: '#0d9488' }, stick: { radius: 0.17, color: '#0d9488' } }
            );
            v.addStyle(
              { hetflag: false, chain: chains.slice(1), within: { distance: 4.5, sel: { hetflag: false, chain: chains[0] } } },
              spacefillMode ? { sphere: { scale: 0.96, color: '#d97706' } } : { cartoon: { color: '#d97706' }, stick: { radius: 0.17, color: '#d97706' } }
            );
          }
        } else if (br[1] > 1.0) {
          const lo = br[0];
          const hi = Math.max(br[0] + 15, Math.min(br[1], 110));
          const bSpec = { prop: 'b', gradient: 'rwb', min: hi, max: lo };
          v.setStyle({ hetflag: false }, spacefillMode ? { sphere: { scale: 0.92, colorscheme: bSpec } } : { cartoon: { colorscheme: bSpec } });
        } else {
          v.setStyle({ hetflag: false }, baseStyleForColor(whitePrintMode ? '#0f766e' : '#10b981'));
        }
      } else if (chains.length > 1) {
        chains.forEach((ch, idx) => {
          v.setStyle({ hetflag: false, chain: ch }, baseStyleForColor(palette[idx % palette.length]));
        });
        if (showPpiInterface && !spacefillMode) {
          const c0 = chains[0];
          const otherChains = chains.slice(1);
          v.addStyle(
            { hetflag: false, chain: c0, within: { distance: 4.5, sel: { hetflag: false, chain: otherChains } } },
            { stick: { radius: 0.16, colorscheme: whitePrintMode ? 'blueCarbon' : 'cyanCarbon' } }
          );
          v.addStyle(
            { hetflag: false, chain: otherChains, within: { distance: 4.5, sel: { hetflag: false, chain: c0 } } },
            { stick: { radius: 0.16, colorscheme: 'greenCarbon' } }
          );
        }
      } else {
        v.setStyle({ hetflag: false }, baseStyleForColor(singleColor));
      }

      const refSel = getLigandSel(v, currentPdb.ligands[0]);
      if (refSel && !spacefillMode) {
        v.addStyle({ hetflag: false, within: { distance: 5.0, sel: refSel } }, { stick: { radius: 0.14, colorscheme: 'Jmol' } });
      }

      // Highlight Clinical Mutants & Regulatory Phosphosites
      if (showMutants) {
        const sites = findClinicalSites(currentPdb);
        for (const s of sites) {
          const sel = { hetflag: false, resi: s.resi };
          const atoms = v.selectedAtoms(sel);
          if (atoms.length > 0) {
            v.addStyle(sel, { sphere: { scale: 0.95, color: '#e11d48' }, stick: { radius: 0.24, color: '#e11d48' } });
            const ca = atoms.find(a => a.atom === 'CA') || atoms[0];
            v.addLabel(s.label, {
              position: { x: ca.x, y: ca.y, z: ca.z },
              backgroundColor: whitePrintMode ? '#fff1f2' : '#4c0519',
              borderColor: '#e11d48',
              borderThickness: 1.5,
              fontColor: whitePrintMode ? '#9f1239' : '#fecdd3',
              fontSize: 11,
              inFront: true,
            });
          }
        }
      }

      // Render bound catalytic/structural metal ions
      for (const met of (currentPdb.metals || [])) {
        const mSel = { hetflag: true, resn: met };
        const mAtoms = v.selectedAtoms(mSel);
        if (mAtoms.length > 0) {
          const mCol = METAL_COLORS[met] || '#10b981';
          v.setStyle(mSel, { sphere: { radius: 1.05, color: mCol } });
          const a0 = mAtoms[0];
          v.addLabel(met === 'MG' ? 'Mg²⁺' : (met === 'ZN' ? 'Zn²⁺' : (met === 'CA' ? 'Ca²⁺' : met)), {
            position: { x: a0.x, y: a0.y, z: a0.z },
            backgroundColor: whitePrintMode ? '#ffffff' : '#0f172a',
            borderColor: mCol,
            borderThickness: 1.4,
            fontColor: whitePrintMode ? '#0f172a' : '#f8fafc',
            fontSize: 11,
            inFront: true,
          });
        }
      }

      for (const lig of currentPdb.ligands) {
        const key = `${lig.resn}:${lig.chain}:${lig.resi}`;
        if (visibleLigs.has(key)) {
          const lSel = getLigandSel(v, lig);
          if (lSel) {
            v.setStyle(lSel, spacefillMode
              ? { sphere: { scale: 0.96, color: lig.color } }
              : { stick: { radius: lig.is_crystal ? 0.25 : 0.21, color: lig.color } });
          }
        }
      }

      v.removeAllSurfaces();
      if (showSurface) {
        const sColor = whitePrintMode ? '#0284c7' : '#38bdf8';
        if (refSel) {
          v.addSurface(window.$3Dmol.SurfaceType.VDW, { opacity: whitePrintMode ? 0.20 : 0.26, color: sColor }, { hetflag: false, within: { distance: 7.0, sel: refSel } });
        } else if (chains.length > 1) {
          v.addSurface(window.$3Dmol.SurfaceType.VDW, { opacity: whitePrintMode ? 0.18 : 0.22, color: '#14b8a6' }, { hetflag: false, chain: chains[0], within: { distance: 6.0, sel: { hetflag: false, chain: chains.slice(1) } } });
        } else {
          v.addSurface(window.$3Dmol.SurfaceType.VDW, { opacity: whitePrintMode ? 0.16 : 0.22, color: sColor }, { hetflag: false });
        }
      }

      drawMeasurements(v);
      v.setClickable({}, true, handleAtomClick);
      renderProvenanceBar();
      syncControlLabels();
      if (!skipRender) v.render();
    }

    function copyShareableLink() {
      if (!currentPdb || !viewer) return;
      const u = new URL(window.location.href);
      u.search = '';
      u.searchParams.set('pdb', currentPdb.id);
      if (whitePrintMode) u.searchParams.set('print', '1');
      if (spacefillMode) u.searchParams.set('style', 'spacefill');
      if (provenanceColorMode) u.searchParams.set('conf', '1');
      if (showMutants) u.searchParams.set('muts', '1');
      const vw = viewer.getView();
      if (Array.isArray(vw) && vw.length === 8) {
        u.searchParams.set('view', vw.map(x => Number(x).toFixed(2)).join(','));
      }
      const urlStr = u.toString();
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(urlStr).then(() => {
          btnShare.textContent = 'View Link Copied!';
          setTimeout(() => { btnShare.textContent = 'Copy View Link'; }, 1800);
        }).catch(() => {
          window.history.replaceState(null, '', urlStr);
          btnShare.textContent = 'URL Updated!';
          setTimeout(() => { btnShare.textContent = 'Copy View Link'; }, 1800);
        });
      } else {
        window.history.replaceState(null, '', urlStr);
      }
    }

    function exportHighResPNG() {
      const v = ensureViewer();
      if (!v || !currentPdb) return;
      v.render();
      const img = new Image();
      img.onload = () => {
        const W = 2400, H = 1650, topH = 145, botH = 125;
        const c = document.createElement('canvas');
        c.width = W; c.height = H;
        const ctx = c.getContext('2d');
        ctx.fillStyle = whitePrintMode ? '#ffffff' : '#060b16';
        ctx.fillRect(0, 0, W, H);
        const availW = W - 120, availH = H - topH - botH - 40;
        const scale = Math.min(availW / img.width, availH / img.height);
        const dw = img.width * scale, dh = img.height * scale;
        ctx.drawImage(img, (W - dw) / 2, topH + (availH - dh) / 2 + 20, dw, dh);

        ctx.fillStyle = whitePrintMode ? '#f8fafc' : '#0f172a';
        ctx.fillRect(0, 0, W, topH);
        ctx.fillStyle = whitePrintMode ? '#0f172a' : '#f8fafc';
        ctx.font = 'bold 42px Inter, Segoe UI, sans-serif';
        ctx.fillText(currentPdb.name, 56, 68);
        const isBoltz = currentPdb.provenance === 'boltz2';
        const provStr = isBoltz && currentPdb.boltz_metrics
          ? `Boltz-2 (MIT) + Amber14-GBN2 | pTM ${currentPdb.boltz_metrics.ptm} | ipTM ${currentPdb.boltz_metrics.iptm} | pLDDT ${currentPdb.boltz_metrics.mean_plddt}`
          : (isBoltz ? 'Boltz-2 (MIT) Co-Folded' : 'Experimental X-Ray / Cryo-EM + AutoDock Vina / OpenMM');
        ctx.fillStyle = whitePrintMode ? '#334155' : '#94a3b8';
        ctx.font = '600 26px Inter, Segoe UI, sans-serif';
        ctx.fillText(`${currentPdb.study_badge}  ·  ${currentPdb.filename}  ·  ${provStr}`, 56, 114);

        ctx.fillStyle = whitePrintMode ? '#f8fafc' : '#0f172a';
        ctx.fillRect(0, H - botH, W, botH);
        ctx.fillStyle = whitePrintMode ? '#0f172a' : '#e2e8f0';
        ctx.font = 'bold 26px Inter, Segoe UI, sans-serif';
        ctx.fillText('Pragmatic LLPS & IDR Pharmacology Atlas — Unified 3D Molecular Studio (Matthew S. Yorek, M.S.)', 56, H - 72);
        ctx.fillStyle = whitePrintMode ? '#475569' : '#94a3b8';
        ctx.font = '500 22px JetBrains Mono, monospace';
        ctx.fillText(`${whitePrintMode ? 'Pure-White Print' : 'Dark Studio'} · ${spacefillMode ? 'Goodsell Spacefill' : 'Cartoon'} · https://yorekms.github.io/llps-pharmacology-atlas/`, 56, H - 34);

        const a = document.createElement('a');
        a.download = `${currentPdb.filename.replace(/\.pdb$/i, '')}_${whitePrintMode ? 'whitebg' : 'dark'}_300dpi.png`;
        a.href = c.toDataURL('image/png');
        a.click();
      };
      img.src = v.pngURI();
    }

    function framePocket(zoomFactor) {
      const v = ensureViewer();
      if (!v || !currentPdb) return;
      v.resize();
      const refSel = getLigandSel(v, currentPdb.ligands[0]);
      const chains = currentPdb.chains || [];
      if (refSel) { v.zoomTo(refSel, 0); v.zoom(zoomFactor || 0.78, 0); }
      else if (chains.length > 1) {
        const ifaceSel = { hetflag: false, chain: chains[0], within: { distance: 5.5, sel: { hetflag: false, chain: chains.slice(1) } } };
        if (v.selectedAtoms(ifaceSel).length > 0) { v.zoomTo(ifaceSel, 0); v.zoom(0.82, 0); }
        else v.zoomTo({}, 0);
      } else v.zoomTo({}, 0);
      v.render();
    }

    function frameFullComplex() {
      const v = ensureViewer();
      if (!v || !currentPdb) return;
      v.resize(); v.zoomTo({}, 0); v.zoom(0.95, 0); v.render();
    }

    async function loadComplex(pdbObj) {
      const mySeq = ++loadSeq;
      currentPdb = pdbObj;
      measurements = [];
      rulerFirstAtom = null;
      const chains = pdbObj.chains || [];
      const ppiNote = chains.length > 1 ? ` · ${chains.length}-chain PPI` : '';
      elTitle.textContent = pdbObj.name;
      elSub.textContent = `${pdbObj.study_badge} · ${pdbObj.filename} (${pdbObj.size_str}) · ${pdbObj.ligands.length} ligand layers${ppiNote}`;
      elDl.href = pdbObj.path;
      elStudy.href = `studies/${pdbObj.study_slug}/index.html`;
      elList.querySelectorAll('.struct-item').forEach(b => b.classList.toggle('active', b.dataset.id === pdbObj.id));

      visibleLigs = new Set();
      pdbObj.ligands.forEach((l, idx) => { if (idx < 3) visibleLigs.add(`${l.resn}:${l.chain}:${l.resi}`); });
      renderLigandToggles();
      renderProvenanceBar();

      const v = ensureViewer();
      if (!v) return;
      setLoading(`Loading ${pdbObj.name} (${pdbObj.size_str})...`);
      try {
        const resp = await fetch(pdbObj.path);
        if (!resp.ok) throw new Error('HTTP ' + resp.status);
        const pdbText = await resp.text();
        if (mySeq !== loadSeq) return;
        v.spin(false);
        v.clear();
        v.addModel(pdbText, 'pdb');
        applyStyles(true);
        if (pendingView) {
          v.setView(pendingView);
          pendingView = null;
          v.render();
        } else {
          framePocket(0.78);
        }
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
        return `
          <label class="ligand-toggle">
            <input type="checkbox" class="cb-lig-layer" data-key="${key}" ${visibleLigs.has(key) ? 'checked' : ''} />
            <span class="swatch" style="background:${l.color};"></span>
            <span style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${l.label}">
              <strong>${l.resn}</strong> (${l.chain}) · ${l.label}
            </span>
          </label>`;
      }).join('');
      elLigs.innerHTML = (ppiHtml + ligHtml) || '<span style="color:#94a3b8;font-size:0.82rem;">Single-chain apo reference structure (click any atom to inspect or toggle Å Ruler / Mutants above).</span>';

      const ppiCb = document.getElementById('cb-ppi-iface');
      if (ppiCb) ppiCb.onchange = () => { showPpiInterface = ppiCb.checked; applyStyles(false); };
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
        if (q && !(p.name.toLowerCase().includes(q) || p.filename.toLowerCase().includes(q) || p.study_badge.toLowerCase().includes(q) || (p.provenance || '').includes(q))) return false;
        return true;
      });
      elList.innerHTML = filtered.map(p => {
        const nCh = (p.chains || []).length;
        const provTag = p.provenance === 'boltz2' ? 'Boltz-2' : 'Exp';
        const layerBadge = p.ligands.length ? `${p.ligands.length} poses${nCh > 1 ? ` + ${nCh}ch PPI` : ''}` : (nCh > 1 ? `${nCh}-chain PPI` : 'apo ref');
        return `
        <button class="struct-item ${currentPdb && currentPdb.id === p.id ? 'active' : ''}" data-id="${p.id}">
          <span class="st-name">${p.name}</span>
          <span class="st-meta">${p.study_badge.split('·')[0].trim()} · ${provTag} · ${layerBadge} · ${p.size_str}</span>
        </button>`;
      }).join('') || '<p style="color:#94a3b8;font-size:0.83rem;">No matching structures.</p>';

      elList.querySelectorAll('.struct-item').forEach(btn => {
        btn.onclick = () => { const found = D.pdbs.find(p => p.id === btn.dataset.id); if (found) loadComplex(found); };
      });
      return filtered;
    }

    elFilter.onchange = () => {
      const f = renderList();
      if (f.length && (!currentPdb || !f.some(x => x.id === currentPdb.id))) loadComplex(f[0]);
    };
    elSearch.oninput = renderList;

    if (btnPrint) btnPrint.onclick = () => { whitePrintMode = !whitePrintMode; applyStyles(false); };
    if (btnStyle) btnStyle.onclick = () => { spacefillMode = !spacefillMode; applyStyles(false); };
    if (btnConf) btnConf.onclick = () => { provenanceColorMode = !provenanceColorMode; applyStyles(false); };
    if (btnMuts) btnMuts.onclick = () => { showMutants = !showMutants; applyStyles(false); };
    if (btnRuler) btnRuler.onclick = () => {
      rulerMode = !rulerMode;
      rulerFirstAtom = null;
      if (elPickText) {
        elPickText.textContent = rulerMode
          ? 'Å Ruler Active: click Atom 1, then click Atom 2 on the 3D canvas to draw a live Å measurement.'
          : 'Å Ruler OFF: click any atom to inspect residue & B-factor.';
      }
      syncControlLabels();
    };
    if (btnClearRuler) btnClearRuler.onclick = () => {
      measurements = [];
      rulerFirstAtom = null;
      if (viewer) { applyStyles(false); }
      if (elPickText) elPickText.textContent = 'Cleared all Å distance rulers.';
    };
    if (btnShare) btnShare.onclick = copyShareableLink;
    if (btnPng) btnPng.onclick = exportHighResPNG;

    document.getElementById('btn-v3d-zoom').onclick = () => framePocket(0.75);
    const btnFull = document.getElementById('btn-v3d-full');
    if (btnFull) btnFull.onclick = () => frameFullComplex();
    if (btnSurf) btnSurf.onclick = () => { showSurface = !showSurface; applyStyles(false); };
    if (btnSpin) btnSpin.onclick = () => { spinning = !spinning; syncControlLabels(); if (viewer) viewer.spin(spinning ? 'y' : false); };

    syncControlLabels();
    const initialList = renderList();
    let initial = D.pdbs.find(p => p.id === reqPdb) || initialList[0] || D.pdbs[0];
    const boot = () => { if (window.$3Dmol) loadComplex(initial); else setTimeout(boot, 100); };
    boot();
  };
})();
