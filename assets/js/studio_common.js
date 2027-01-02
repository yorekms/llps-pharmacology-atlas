/* ============================================================================
   LLPS Pharmacology Atlas — Shared UI, Navigation, Global Ctrl+K Search,
   Lightbox & Report Reader
   ============================================================================ */

(function () {
  function escHtml(s) {
    return String(s == null ? '' : s)
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;');
  }

  function ensureHubData(prefix) {
    return new Promise((resolve) => {
      if (window.ATLAS_DATA) return resolve(window.ATLAS_DATA);
      const existing = document.querySelector('script[data-atlas-hub-loader="1"]');
      if (existing) {
        const poll = () => (window.ATLAS_DATA ? resolve(window.ATLAS_DATA) : setTimeout(poll, 50));
        return poll();
      }
      const s = document.createElement('script');
      s.src = (prefix || '') + 'assets/js/hub_data.js';
      s.dataset.atlasHubLoader = '1';
      s.onload = () => resolve(window.ATLAS_DATA || null);
      s.onerror = () => resolve(null);
      document.head.appendChild(s);
    });
  }

  const FEDERATED_PILLARS = [
    {
      kind: 'Companion Hub',
      badgeCls: 'badge-teal',
      title: 'Foundational Flagship · Postsynaptic PDE4D5 / AKAP5 / PKA 80 nm Spine Signalosome',
      sub: 'yorekms/condensate-pharmacology · 1:1 cAMP channeling, Acrodysostosis-2 & original white-BG Goodsell all-atom studio',
      hay: 'pde4 pde4d5 akap5 pka camp spine signalosome acrodysostosis goodsell condensate-pharmacology foundational',
      href: 'https://yorekms.github.io/condensate-pharmacology/pde4-spine-signalosome.html',
      ext: true,
    },
    {
      kind: 'Companion Hub',
      badgeCls: 'badge-emerald',
      title: 'Foundational Flagship · TLR4–TIRAP–TRAM–MyD88 Polymer Physics & Neonatal Sepsis Myddosome',
      sub: 'yorekms/condensate-pharmacology · 1.0 μs CALVADOS-2 MD, Packet 1 vs Packet 2 bifurcation & 3D spacefill studio',
      hay: 'tlr4 tirap tram myd88 myddosome neonatal sepsis packet 1 packet 2 polymer physics condensate-pharmacology',
      href: 'https://yorekms.github.io/condensate-pharmacology/tlr4-myddosome/',
      ext: true,
    },
    {
      kind: 'Companion Hub',
      badgeCls: 'badge-amber',
      title: 'Foundational Flagship · TRPM8 Osmosensation & Cold-Metabolic 5-ODE Relaxation Oscillator',
      sub: 'yorekms/trpm8-osmo-cold · 480 ns n=3 explicit-water cryo-EM MD coupled to live 5-ODE PIP2/Ca2+/thermal bursting',
      hay: 'trpm8 osmosensation cold metabolic relaxation oscillator 5-ode pip2 ca2+ menthol cryo-em md',
      href: 'https://yorekms.github.io/trpm8-osmo-cold/',
      ext: true,
    },
    {
      kind: 'Companion Hub',
      badgeCls: 'badge-violet',
      title: 'Companion Hub · Seizure Transcriptomics Workbench (Rab-Associated Pathway & Neuronal Forecasting)',
      sub: 'yorekms/seizure-transcriptomics-workbench · Rab7 / SCN8A seizure gene networks & pathway perturbation workbench',
      hay: 'seizure transcriptomics workbench rab7 rab scn8a epilepsy pathway analysis neuronal forecasting',
      href: 'https://yorekms.github.io/seizure-transcriptomics-workbench/',
      ext: true,
    },
    {
      kind: 'Companion Hub',
      badgeCls: 'badge-sky',
      title: 'Foundational Preprints · Paper 1 (93,793-Protein IDR/LLPS Cell Atlas v3.1) & Paper 2 (61-Drug Phase-Steering)',
      sub: 'yorekms/condensate-pharmacology · Proteome-wide IDR modulatability & phase-partitioned allosteric pharmacology',
      hay: 'paper 1 paper 2 preprints 93793 proteome idr cell atlas v3.1 phase-partitioned allosteric pharmacology',
      href: 'https://yorekms.github.io/condensate-pharmacology/preprints.html',
      ext: true,
    },
    {
      kind: 'Tool',
      badgeCls: 'badge-emerald',
      title: 'Live IDR Sequence & Drug Partitioning Biophysics Calculator',
      sub: 'Paste any IDR sequence (NCPR, FCR, predicted Donnan voltage + phospho-switch) or score any drug vs 1,097 FDA drugs',
      hay: 'calculator sequence ncpr fcr donnan voltage drug scorecard smiles pka clogp phosphorylation colab',
      href: '__PREFIX__calculator.html',
      ext: false,
    },
    {
      kind: 'Briefs',
      badgeCls: 'badge-rose',
      title: 'NIH R01 & Manuscript Executive Briefs (Printable 1-Page PDF Handouts + BibTeX)',
      sub: '6 flagship tracks: 80 nm CA1 Spine, RAB7A R01, SCN8A R1617Q, CACHD1/CaV3, TLR4 Myddosome & TRPM8 Oscillator',
      hay: 'grant briefs r01 manuscript pdf citation bibtex cff johannes colton kagan trpm8 rab7 scn8a',
      href: '__PREFIX__briefs.html',
      ext: false,
    },
  ];

  function buildSearchIndex(D, prefix) {
    const p = prefix || '';
    const items = [];
    for (const fp of FEDERATED_PILLARS) {
      items.push({ ...fp, href: fp.href.replace('__PREFIX__', p) });
    }
    if (!D) return items;

    for (const st of (D.studies || [])) {
      items.push({
        kind: 'Study',
        badgeCls: 'badge-emerald',
        title: `${st.wave_badge} — ${st.title}`,
        sub: `${st.subtitle || ''} · ${st.patient_scale || ''}`,
        hay: `${st.wave_badge} ${st.title} ${st.subtitle} ${st.summary_one_liner} ${st.patient_scale} ${st.slug}`.toLowerCase(),
        href: `${p}studies/${st.slug}/index.html`,
      });
      for (const ap of (st.apps || [])) {
        items.push({
          kind: 'Web App',
          badgeCls: 'badge-sky',
          title: ap.title || ap.filename,
          sub: `${st.wave_badge} · ${ap.caption || ''}`.slice(0, 140),
          hay: `${ap.title} ${ap.filename} ${ap.caption} ${st.wave_badge} ${st.title}`.toLowerCase(),
          href: `${p}${ap.path}`,
          ext: true,
        });
      }
      for (const vd of (st.videos || [])) {
        items.push({
          kind: '1080p Video',
          badgeCls: 'badge-violet',
          title: vd.title || vd.filename,
          sub: `${st.wave_badge} · ${vd.caption || ''}`.slice(0, 140),
          hay: `${vd.title} ${vd.filename} ${vd.caption} ${st.wave_badge} ${st.title}`.toLowerCase(),
          href: `${p}studies/${st.slug}/index.html#videos-section`,
        });
      }
    }

    for (const pdb of (D.pdbs || [])) {
      const ligTxt = (pdb.ligands || []).map(l => `${l.resn} ${l.label}`).join(' ');
      const provTag = pdb.provenance === 'boltz2' ? 'Boltz-2 Co-Folded PPI' : 'Experimental Crystal/Cryo-EM';
      items.push({
        kind: '3D PDB',
        badgeCls: pdb.provenance === 'boltz2' ? 'badge-violet' : 'badge-amber',
        title: pdb.name,
        sub: `${pdb.study_badge} · ${provTag} · ${pdb.filename}`,
        hay: `${pdb.name} ${pdb.filename} ${pdb.study_badge} ${ligTxt} ${provTag}`.toLowerCase(),
        href: `${p}viewer3d.html?pdb=${encodeURIComponent(pdb.id)}`,
      });
    }

    for (const fig of (D.figures || [])) {
      items.push({
        kind: 'Figure',
        badgeCls: 'badge-teal',
        title: fig.title,
        sub: `${fig.study_badge} · ${fig.caption || ''}`.slice(0, 140),
        hay: `${fig.title} ${fig.filename} ${fig.caption} ${fig.study_badge}`.toLowerCase(),
        href: fig.study_slug === 'capstone' ? `${p}gallery.html` : `${p}studies/${fig.study_slug}/index.html#figures-section`,
      });
    }
    return items;
  }

  window.AtlasUI = {
    initNav: function (activePage, rootPrefix) {
      const p = rootPrefix || '';
      const navEl = document.getElementById('site-topbar');
      if (!navEl) return;
      const items = [
        { id: 'home',     label: 'Atlas Hub',          href: p + 'index.html' },
        { id: 'overview', label: 'Synthesis',          href: p + 'overview.html' },
        { id: 'briefs',   label: 'Grant Briefs',       href: p + 'briefs.html' },
        { id: 'calc',     label: 'Calculator',         href: p + 'calculator.html' },
        { id: 'sims',     label: 'Cinema',             href: p + 'simulations.html' },
        { id: 'scn8a',    label: 'SCN8A',              href: p + 'scn8a-atlas.html' },
        { id: 'cockpit',  label: 'Cockpit',            href: p + 'cockpit.html' },
        { id: 'viewer3d', label: '3D Studio',          href: p + 'viewer3d.html' },
        { id: 'gallery',  label: 'Figures',            href: p + 'gallery.html' },
        { id: 'data',     label: 'Data',               href: p + 'data-explorer.html' },
      ];
      navEl.innerHTML = `
        <div class="topbar-inner">
          <a class="brand" href="${p}index.html">
            <div class="brand-mark">Φ</div>
            <div>
              <div class="brand-title">Pragmatic LLPS &amp; IDR Pharmacology Atlas</div>
              <div class="brand-sub">Matthew S. Yorek, M.S. · Open Condensate Simulation Hub</div>
            </div>
          </a>
          <nav class="nav-links" aria-label="Primary Navigation">
            ${items.map(it => `<a class="nav-link ${it.id === activePage ? 'active' : ''}" href="${it.href}">${it.label}</a>`).join('')}
            <button type="button" class="nav-search-btn" id="btn-global-search" title="Search all 25 studies, 86 PDBs, 34 apps, 32 movies &amp; 175 figures">
              <span>Search</span><span class="nav-kbd">Ctrl+K</span>
            </button>
          </nav>
        </div>
      `;
      this.initGlobalSearch(p);
    },

    initGlobalSearch: function (rootPrefix) {
      const p = rootPrefix || '';
      let modal = document.getElementById('atlas-search-modal');
      if (!modal) {
        modal = document.createElement('div');
        modal.id = 'atlas-search-modal';
        modal.className = 'search-backdrop';
        modal.innerHTML = `
          <div class="search-dialog" role="dialog" aria-modal="true" aria-label="Global Atlas Search">
            <div class="search-input-wrap">
              <span style="color:#38bdf8;font-weight:800;font-size:1rem;">⌕</span>
              <input id="atlas-search-input" type="search" placeholder="Search genes, drugs, PDBs, studies, figures (e.g., SCN8A, 3LL8, Mg-GTP, Atorvastatin, Boltz-2)..." autocomplete="off" />
              <button type="button" class="btn btn-sm" id="atlas-search-close">Esc</button>
            </div>
            <div class="search-results" id="atlas-search-results">
              <div style="padding:1rem;color:#94a3b8;font-size:0.85rem;">Type any gene, drug, PDB ID, or mechanism to search across all 25 studies, 86 3D complexes, 34 web apps, 32 1080p videos, and 175 figures.</div>
            </div>
            <div class="search-footer">
              <span id="atlas-search-count">Ready · Ctrl+K or / anywhere</span>
              <span>↑↓ Navigate · Enter Open · Esc Close</span>
            </div>
          </div>
        `;
        document.body.appendChild(modal);
      }

      const input = document.getElementById('atlas-search-input');
      const resultsEl = document.getElementById('atlas-search-results');
      const countEl = document.getElementById('atlas-search-count');
      const closeBtn = document.getElementById('atlas-search-close');
      let cachedIndex = null;
      let activeIdx = 0;
      let currentHits = [];

      function renderHits(q) {
        if (!cachedIndex) return;
        const terms = q.trim().toLowerCase().split(/\s+/).filter(Boolean);
        let hits;
        if (!terms.length) {
          // Featured quick jumps when empty
          hits = cachedIndex.filter(it => it.kind === 'Study').slice(-8).reverse();
          countEl.textContent = `Showing latest studies · ${cachedIndex.length} total searchable items`;
        } else {
          hits = cachedIndex.filter(it => terms.every(t => it.hay.includes(t)));
          countEl.textContent = `${hits.length} match${hits.length === 1 ? '' : 'es'} across ${cachedIndex.length} indexed items`;
          hits = hits.slice(0, 36);
        }
        currentHits = hits;
        activeIdx = 0;
        if (!hits.length) {
          resultsEl.innerHTML = `<div style="padding:1.1rem;color:#94a3b8;font-size:0.86rem;">No exact matches for <strong>${escHtml(q)}</strong>. Try a gene (<code>SCN8A</code>, <code>RAB7A</code>, <code>CaMKII</code>, <code>TLR4</code>), drug (<code>Atorvastatin</code>, <code>Rapamycin</code>, <code>Relutrigine</code>), or PDB (<code>3LL8</code>, <code>8FHD</code>, <code>Boltz-2</code>).</div>`;
          return;
        }
        resultsEl.innerHTML = hits.map((h, i) => `
          <a class="search-item ${i === 0 ? 'active' : ''}" data-idx="${i}" href="${escHtml(h.href)}" ${h.ext ? 'target="_blank" rel="noopener"' : ''}>
            <div style="min-width:0;flex:1;">
              <span class="search-item-title">${escHtml(h.title)}</span>
              <span class="search-item-sub" style="white-space:nowrap;overflow:hidden;text-overflow:ellipsis;">${escHtml(h.sub)}</span>
            </div>
            <span class="badge ${h.badgeCls}" style="flex-shrink:0;">${escHtml(h.kind)}</span>
          </a>
        `).join('');
      }

      async function openSearch() {
        modal.classList.add('open');
        input.focus();
        input.select();
        if (!cachedIndex) {
          countEl.textContent = 'Indexing 25 studies, 86 PDBs, 175 figures...';
          const D = await ensureHubData(p);
          cachedIndex = buildSearchIndex(D, p);
        }
        renderHits(input.value);
      }

      function closeSearch() {
        modal.classList.remove('open');
      }

      const triggerBtn = document.getElementById('btn-global-search');
      if (triggerBtn) triggerBtn.onclick = openSearch;
      if (closeBtn) closeBtn.onclick = closeSearch;
      modal.onclick = (e) => { if (e.target === modal) closeSearch(); };

      input.oninput = () => renderHits(input.value);
      input.onkeydown = (e) => {
        if (!currentHits.length) return;
        const rows = resultsEl.querySelectorAll('.search-item');
        if (e.key === 'ArrowDown') {
          e.preventDefault();
          activeIdx = (activeIdx + 1) % rows.length;
          rows.forEach((r, i) => r.classList.toggle('active', i === activeIdx));
          rows[activeIdx].scrollIntoView({ block: 'nearest' });
        } else if (e.key === 'ArrowUp') {
          e.preventDefault();
          activeIdx = (activeIdx - 1 + rows.length) % rows.length;
          rows.forEach((r, i) => r.classList.toggle('active', i === activeIdx));
          rows[activeIdx].scrollIntoView({ block: 'nearest' });
        } else if (e.key === 'Enter' && rows[activeIdx]) {
          e.preventDefault();
          rows[activeIdx].click();
          closeSearch();
        }
      };

      if (!window.__atlasSearchKeysBound) {
        window.__atlasSearchKeysBound = true;
        document.addEventListener('keydown', (e) => {
          if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'k') {
            e.preventDefault();
            if (modal.classList.contains('open')) closeSearch();
            else openSearch();
          } else if (e.key === '/' && !modal.classList.contains('open')) {
            const tag = (document.activeElement && document.activeElement.tagName || '').toLowerCase();
            if (tag !== 'input' && tag !== 'textarea' && tag !== 'select') {
              e.preventDefault();
              openSearch();
            }
          } else if (e.key === 'Escape' && modal.classList.contains('open')) {
            closeSearch();
          }
        });
      }
      window.AtlasUI.openSearch = openSearch;
    },

    initLightbox: function () {
      if (document.getElementById('atlas-lightbox')) return;
      const div = document.createElement('div');
      div.id = 'atlas-lightbox';
      div.className = 'lightbox-backdrop';
      div.innerHTML = `
        <div class="lightbox-bar">
          <div>
            <strong id="lb-title">Figure</strong>
            <span id="lb-sub" style="margin-left:0.7rem;color:#94a3b8;font-size:0.82rem;">Scroll or click +/- to zoom</span>
          </div>
          <div style="display:flex;gap:0.45rem;">
            <button class="btn btn-sm" id="lb-zoom-out">−</button>
            <button class="btn btn-sm" id="lb-zoom-reset">100%</button>
            <button class="btn btn-sm" id="lb-zoom-in">+</button>
            <a class="btn btn-sm btn-primary" id="lb-open-raw" target="_blank" rel="noopener">Open Full PNG</a>
            <button class="btn btn-sm" id="lb-close">Close ✕</button>
          </div>
        </div>
        <div class="lightbox-stage" id="lb-stage">
          <img id="lb-img" src="" alt="High-resolution figure" />
        </div>
      `;
      document.body.appendChild(div);

      let zoom = 1.0;
      const img = document.getElementById('lb-img');
      const applyZoom = () => { img.style.transform = `scale(${zoom.toFixed(2)})`; };

      document.getElementById('lb-zoom-in').onclick = () => { zoom = Math.min(3.5, zoom + 0.35); applyZoom(); };
      document.getElementById('lb-zoom-out').onclick = () => { zoom = Math.max(0.5, zoom - 0.35); applyZoom(); };
      document.getElementById('lb-zoom-reset').onclick = () => { zoom = 1.0; applyZoom(); };
      document.getElementById('lb-close').onclick = () => div.classList.remove('open');
      div.addEventListener('click', (e) => { if (e.target === div) div.classList.remove('open'); });
      document.getElementById('lb-stage').addEventListener('wheel', (e) => {
        e.preventDefault();
        zoom = Math.min(3.5, Math.max(0.5, zoom + (e.deltaY < 0 ? 0.18 : -0.18)));
        applyZoom();
      }, { passive: false });
      document.addEventListener('keydown', (e) => { if (e.key === 'Escape') div.classList.remove('open'); });

      window.AtlasUI.openLightbox = function (src, title, sub) {
        zoom = 1.0;
        applyZoom();
        img.src = src;
        document.getElementById('lb-title').textContent = title || 'High-Resolution Figure';
        document.getElementById('lb-sub').textContent = sub || 'Wheel-zoom or open full 300–350 DPI PNG';
        document.getElementById('lb-open-raw').href = src;
        div.classList.add('open');
      };
    },

    initReportModal: function () {
      if (document.getElementById('atlas-md-modal')) return;
      const div = document.createElement('div');
      div.id = 'atlas-md-modal';
      div.className = 'lightbox-backdrop';
      div.innerHTML = `
        <div class="lightbox-bar" style="max-width:1080px;width:100%;margin:0 auto;">
          <strong id="md-modal-title">Report</strong>
          <div style="display:flex;gap:0.45rem;">
            <a class="btn btn-sm btn-primary" id="md-modal-raw" target="_blank" rel="noopener">Download .md</a>
            <button class="btn btn-sm" id="md-modal-close">Close ✕</button>
          </div>
        </div>
        <div class="md-modal-body" id="md-modal-body">Loading report...</div>
      `;
      document.body.appendChild(div);
      document.getElementById('md-modal-close').onclick = () => div.classList.remove('open');
      div.addEventListener('click', (e) => { if (e.target === div) div.classList.remove('open'); });

      window.AtlasUI.openReport = async function (url, title) {
        document.getElementById('md-modal-title').textContent = title || url;
        document.getElementById('md-modal-raw').href = url;
        const body = document.getElementById('md-modal-body');
        body.innerHTML = '<p style="color:#94a3b8;">Loading Markdown report...</p>';
        div.classList.add('open');
        try {
          const resp = await fetch(url);
          if (!resp.ok) throw new Error('HTTP ' + resp.status);
          const text = await resp.text();
          if (window.marked) {
            const mathStore = [];
            const protectedText = text.replace(/\$\$[\s\S]+?\$\$|\$(?!\s)([^$\n]+?)(?<!\s)\$/g, (m) => {
              const id = `@@MATHTOKEN${mathStore.length}@@`;
              mathStore.push(m);
              return id;
            });
            let htmlOut = window.marked.parse(protectedText);
            htmlOut = htmlOut.replace(/@@MATHTOKEN(\d+)@@/g, (_, idx) => mathStore[Number(idx)]);
            htmlOut = htmlOut.replace(/src="\.\.\/(figures|videos|apps)\//g, 'src="$1/');
            htmlOut = htmlOut.replace(/href="\.\.\/(figures|videos|apps|data)\//g, 'href="$1/');
            body.innerHTML = htmlOut;
          } else {
            body.innerHTML = '<pre style="white-space:pre-wrap">' + text.replace(/</g, '&lt;') + '</pre>';
          }
          if (window.renderMathInElement) {
            window.renderMathInElement(body, {
              delimiters: [
                { left: '$$', right: '$$', display: true },
                { left: '$', right: '$', display: false },
                { left: '\\(', right: '\\)', display: false },
                { left: '\\[', right: '\\]', display: true },
              ],
              throwOnError: false,
            });
          }
        } catch (err) {
          body.innerHTML = `<div class="callout c-rose"><div class="callout-title">Could not load report inline</div><p>${err.message}. Use the Download .md button above (note: inline fetch requires HTTP / GitHub Pages rather than file://).</p></div>`;
        }
      };
    },

    downloadCSV: function (filename, rows, columns) {
      const esc = (v) => {
        const s = v === null || v === undefined ? '' : String(v);
        return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
      };
      const lines = [columns.map(esc).join(',')];
      for (const r of rows) lines.push(columns.map(c => esc(r[c])).join(','));
      const blob = new Blob([lines.join('\n')], { type: 'text/csv;charset=utf-8;' });
      const a = document.createElement('a');
      a.href = URL.createObjectURL(blob);
      a.download = filename;
      a.click();
      URL.revokeObjectURL(a.href);
    },

    initFooter: function (rootPrefix) {
      const p = rootPrefix || '';
      const f = document.getElementById('site-footer');
      if (!f) return;
      f.innerHTML = `
        <div style="max-width:1100px;margin:0 auto;">
          <p style="margin:0 0 0.4rem;">
            <strong>Pragmatic LLPS &amp; IDR Pharmacology Atlas</strong> · Matthew S. Yorek, M.S. · Open Science Release (MIT Code / CC-BY-4.0 Data &amp; Figures)
          </p>
          <p style="margin:0;">
            <a href="${p}index.html">Atlas Hub</a> ·
            <a href="${p}overview.html">25-Study Master Synthesis</a> ·
            <a href="${p}briefs.html">NIH R01 &amp; Grant Briefs</a> ·
            <a href="${p}calculator.html">IDR &amp; Drug Calculator</a> ·
            <a href="${p}simulations.html">Simulators &amp; Cinema</a> ·
            <a href="${p}cockpit.html">Phase-Steering Cockpit</a> ·
            <a href="${p}viewer3d.html">3D Molecular Studio</a> ·
            <a href="${p}gallery.html">300–350 DPI Gallery</a> ·
            <a href="${p}data-explorer.html">Data Explorer</a> ·
            <a href="${p}MANIFEST_SHA256.json" target="_blank">SHA-256 Manifest</a>
          </p>
        </div>
      `;
    }
  };
})();
