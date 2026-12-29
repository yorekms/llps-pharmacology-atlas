/* ============================================================================
   LLPS Pharmacology Atlas — Shared UI, Navigation, Lightbox & Report Reader
   ============================================================================ */

(function () {
  window.AtlasUI = {
    initNav: function (activePage, rootPrefix) {
      const p = rootPrefix || '';
      const navEl = document.getElementById('site-topbar');
      if (!navEl) return;
      const items = [
        { id: 'home',     label: 'Atlas Hub',         href: p + 'index.html' },
        { id: 'sims',     label: 'Simulators & Cinema', href: p + 'simulations.html' },
        { id: 'scn8a',    label: 'SCN8A Atlas',       href: p + 'scn8a-atlas.html' },
        { id: 'cockpit',  label: 'Interactive Cockpit', href: p + 'cockpit.html' },
        { id: 'viewer3d', label: '3D Molecular Studio', href: p + 'viewer3d.html' },
        { id: 'gallery',  label: 'Figures Gallery',   href: p + 'gallery.html' },
        { id: 'data',     label: 'Data & Charts',     href: p + 'data-explorer.html' },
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
            <a class="nav-link" href="https://yorekms.github.io/condensate-pharmacology/" target="_blank" rel="noopener">PDE4 / TLR4 Hub ↗</a>
          </nav>
        </div>
      `;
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
            // Protect LaTeX math spans from Marked underscore/asterisk emphasis mangling
            const mathStore = [];
            const protectedText = text.replace(/\$\$[\s\S]+?\$\$|\$(?!\s)([^$\n]+?)(?<!\s)\$/g, (m) => {
              const id = `@@MATHTOKEN${mathStore.length}@@`;
              mathStore.push(m);
              return id;
            });
            let htmlOut = window.marked.parse(protectedText);
            htmlOut = htmlOut.replace(/@@MATHTOKEN(\d+)@@/g, (_, idx) => mathStore[Number(idx)]);
            // Resolve ../figures/ links inside study reports cleanly when opened inline from studies/<slug>/index.html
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
            <a href="${p}simulations.html">Simulators &amp; Cinema</a> ·
            <a href="${p}cockpit.html">Phase-Steering Cockpit</a> ·
            <a href="${p}viewer3d.html">3D Molecular Studio</a> ·
            <a href="${p}gallery.html">300–350 DPI Gallery</a> ·
            <a href="${p}data-explorer.html">Data Explorer</a> ·
            <a href="${p}MANIFEST_SHA256.json" target="_blank">SHA-256 Manifest</a> ·
            <a href="${p}ADD_NEW_STUDY_GUIDE.md" target="_blank">Add Study From Another Computer</a>
          </p>
        </div>
      `;
    }
  };
})();
