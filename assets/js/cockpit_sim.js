/* ============================================================================
   Phase-Steering & Condensate Voltage Cockpit — Live Physics & Canvas Engine
   Exact Henderson–Hasselbalch + Diprotic de Duve + Donnan Boltzmann (T = 310 K)
   ============================================================================ */

(function () {
  const PRESETS = {
    hcq_mtx: {
      label: 'Wave 6: HCQ 700 L/kg vs 3F-Morph3One',
      wave: 'Wave 6 · Autoimmune / Retinal RPE',
      parentName: 'Hydroxychloroquine (Q = +1.88, Vd 700 L/kg!)',
      redesignName: '(S)-HCQ_M7_3F_Morph3One (Q = +0.05, 11,376× Cut!)',
      noteParent: 'Two basic nitrogens (pKa 9.7 & 8.3) trigger QUADRATIC 353,465× lysosomal trapping in 4× retinal RPE lysosomes (t50 > 120 d → bull\'s-eye retinopathy).',
      noteRedesign: 'Replacing the aliphatic amine with neutral morpholin-3-one + 3-F-quinoline (pKa 6.1) disarms BOTH arms: K_lyso drops 11,376× (t50 → 0.5 d) while beating HCQ on TLR7/8/cGAS!',
      parent:   { mode: 'dibase', pka1: 9.7, pka2: 8.3, clogp: 3.8, ph: 7.4, lyso: 4.0, psi: 5.1 },
      redesign: { mode: 'base',   pka1: 6.1, pka2: 4.5, clogp: 3.9, ph: 7.4, lyso: 4.0, psi: 5.1 },
    },
    mtx_speckle: {
      label: 'Wave 6: MTX-Glu1 → MTX-Glu5 Speckle Lock',
      wave: 'Wave 6 · RA Synoviocyte SRRM2 Nuclear Speckle',
      parentName: 'Methotrexate Glu1 (Q = −2, 11% Speckle)',
      redesignName: 'Intracellular MTX-Glu5 (Q = −6, 62% Speckle Lock!)',
      noteParent: 'Circulating Methotrexate (Q = −2) enters via RFC1 with 0% lysosomal trapping and modest nuclear retention.',
      noteRedesign: 'FPGS γ-polyglutamation builds Q = −6, locking 62% inside +115e SRRM2 nuclear speckles (0% lysosomal loss) — sustaining 4–8 week RA remission until CLK phosphorylation releases it.',
      parent:   { mode: 'acid',       pka1: 4.0, pka2: 4.5, clogp: 0.3,  ph: 7.4, lyso: 1.5, psi: 14.0 },
      redesign: { mode: 'polyacid_6', pka1: 3.4, pka2: 4.5, clogp: -2.3, ph: 7.4, lyso: 1.5, psi: 14.0 },
    },
    ssri_synapse: {
      label: 'Wave 1: SSRI Onset Lag & Haloperidol Escape',
      wave: 'Wave 1 · Presynaptic SYN1 (+7.2 mV) & Acidic SVs',
      parentName: 'Fluoxetine / Haloperidol (pKa 9.5, 3-Wk Lag)',
      redesignName: 'Citalopram_M7_Morph / (4S)-3,3-diF-Pip (pKa 6.5)',
      noteParent: 'Strong bases (pKa ~9.5) pile up inside acidic synaptic vesicles & aged neuronal lysosomes while being repelled by +7.2 mV presynaptic SYN1 — driving 21-day SSRI lag.',
      noteRedesign: 'Goldilocks pKa 6.5 preserves buried SERT Asp98 / D2R Asp114 salt bridges while slashing vesicle trapping 3–8× and cutting onset/washout lag ~3×!',
      parent:   { mode: 'base', pka1: 9.5, pka2: 7.0, clogp: 4.1, ph: 7.4, lyso: 2.5, psi: 7.2 },
      redesign: { mode: 'base', pka1: 6.5, pka2: 5.0, clogp: 3.4, ph: 7.4, lyso: 2.5, psi: 7.2 },
    },
    cardiac_gdmt: {
      label: 'Wave 2: Failing Heart RyR2 (−8 mV) Carvedilol',
      wave: 'Wave 2 · Heart Failure RyR2 6pS Condensate Shock',
      parentName: 'Carvedilol (pKa 7.9, +54% HF RyR2 Surge)',
      redesignName: '(S)-Carvedilol_M7_Morph (pKa 6.6, Buffered!)',
      noteParent: 'Heart-failure CaMKII/PKA 6pS phosphorylation plunges RyR2 potential −9.2 mV (to −8.0 mV), pulling excess cationic Carvedilol into acidic sinks.',
      noteRedesign: 'Goldilocks (S)-Carvedilol_M7_Morph (pKa 6.6) preserves β1-AR Asp138 binding (2.5× Ki) while cutting HF RyR2 shock from +31% down to +5.8%.',
      parent:   { mode: 'base', pka1: 7.9, pka2: 6.0, clogp: 4.2, ph: 7.2, lyso: 2.0, psi: -8.0 },
      redesign: { mode: 'base', pka1: 6.6, pka2: 5.0, clogp: 3.6, ph: 7.2, lyso: 2.0, psi: -8.0 },
    },
    med1_oncology: {
      label: 'Wave 3: ER+ Breast MED1 (+11.5 mV) & Abemaciclib',
      wave: 'Wave 3 · Warburg Acidic Tumor + 93% Vacuole Trap',
      parentName: 'Abemaciclib (pKa 8.8, 93% Vacuole Trapped!)',
      redesignName: 'Abemaciclib_33diF_Pip / M7_Morph (Q = 0, 69× Gain)',
      noteParent: 'Warburg pH 6.4 surges MED1+ERα to +11.5 mV while expanded tumor vacuoles trap 93% of cationic Abemaciclib (engagement collapses to 22%).',
      noteRedesign: 'Neutral CDK4/6 exit-vector redesigns (Q = 0) pay ZERO affinity penalty on CDK4/CDK6, escape vacuoles 14×, and restore 85% MED1 target engagement!',
      parent:   { mode: 'base',    pka1: 8.8, pka2: 6.0, clogp: 4.8, ph: 6.4, lyso: 4.0, psi: 11.5 },
      redesign: { mode: 'neutral', pka1: 5.5, pka2: 4.5, clogp: 4.3, ph: 6.4, lyso: 4.0, psi: 11.5 },
    },
    dyrk1a_tki: {
      label: 'Wave 4: Gotink 6× TKI Sponge & DYRK1A pH 6.4',
      wave: 'Wave 4 · Warburg DYRK1A (+7.5 mV) & 6× Lysosomes',
      parentName: 'Imatinib / Cirtuvivint (pKa 8.1, 98% Trapped)',
      redesignName: 'Imatinib_M7_CyclicUrea / Cirtuvivint_33diF (Q = 0)',
      noteParent: 'Gotink 6× lysosomal biogenesis traps 98% of basic TKIs (15× IC50 shift), while Warburg pH 6.4 flips DYRK1A +8.8 mV to repel basic Cirtuvivint.',
      noteRedesign: 'Zero buried salt-bridge cliff across all 6 kinase families: true Q = 0 (at pH 4.6) cyclic-urea & 2-arylpyridine leads BEAT parents on ABL1/CLK1 while escaping lysosomes!',
      parent:   { mode: 'base',    pka1: 8.1, pka2: 6.0, clogp: 4.3, ph: 6.4, lyso: 6.0, psi: 7.5 },
      redesign: { mode: 'neutral', pka1: 4.0, pka2: 4.0, clogp: 3.8, ph: 6.4, lyso: 6.0, psi: 7.5 },
    },
    amiodarone_channel: {
      label: 'Wave 5: Amiodarone Lung Trap & HCN4 Pacemaker',
      wave: 'Wave 5 · Pulmonary Macrophage 4× Phospholipidosis',
      parentName: 'Amiodarone (pKa 8.7, 13,146× Trap, t50 15.4 d)',
      redesignName: 'Amiodarone_M5_CF3 (pKa 4.9, 201× Cut, t50 0.5 d)',
      noteParent: 'Lipophilic basic Amiodarone (cLogP 7.6, pKa 8.7) accumulates 13,146× inside pulmonary macrophages, causing fatal phospholipidosis & multi-month washout.',
      noteRedesign: 'M5 N-CH2CF3 drops pKa to 4.9—cutting lysosomal trapping 201× (t50: 15.4 → 0.52 d) while boosting access to cationic SA-node HCN4 (+8.5 mV) by 1.52×!',
      parent:   { mode: 'base', pka1: 8.7, pka2: 6.0, clogp: 7.6, ph: 7.4, lyso: 4.0, psi: 8.5 },
      redesign: { mode: 'base', pka1: 4.9, pka2: 4.0, clogp: 7.4, ph: 7.4, lyso: 4.0, psi: 8.5 },
    },
    scn8a_nav16_pore: {
      label: 'Study 7: SCN8A Nav1.6 Cationic vs Neutral ASMs',
      wave: 'Study 7 · Epileptic AIS & Nav1.6 Pore Blockade',
      parentName: 'Flecainide / Ranolazine (Q = +1/+2, AIS Drift)',
      redesignName: 'CBZ-Epoxide / Relutrigine (Q = 0, MPO 4.8–5.3)',
      noteParent: 'Cationic pore blockers (Flecainide pKa 9.3) experience lysosomal trapping and +43% AIS phosphorylation drift alongside steric sensitivity in mutant Nav1.6 cavities.',
      noteRedesign: 'Neutral CNS-optimized SCN8A leads (Carbamazepine, CBZ-10,11-Epoxide, Relutrigine, Eleclazine) ignore AIS electrostatic flips and sustain >80% Nav1.6 pore engagement (-49.6% cavity H2O in live 10 ns Holo-MD!).',
      parent:   { mode: 'base',    pka1: 9.3, pka2: 6.0, clogp: 3.4, ph: 7.4, lyso: 3.0, psi: -6.1 },
      redesign: { mode: 'neutral', pka1: 4.0, pka2: 4.0, clogp: 3.2, ph: 7.4, lyso: 3.0, psi: -6.1 },
    },
    nlrp3_cmod: {
      label: 'Studies 8–9: NLRP3 (+7 mV) vs cGAS (−11 mV) Mirror',
      wave: 'Studies 8 & 9 · Innate Immune 18 mV Donnan Inversion',
      parentName: 'Hydroxychloroquine (Q = +1.9, Excluded 0.87× in NLRP3)',
      redesignName: 'Cromolyn / MCC950 Anionic c-Mod (Q = −1..−2, 1.93× & 484× Fluidizer!)',
      noteParent: 'Polybasic NLRP3–FISNA–NEK7 (+7.0 mV Donnan) electrostatically repels cationic Hydroxychloroquine while lysosomal trapping sequesters it away from cytosol (whereas −11.0 mV cGAS–dsDNA enriches HCQ 2.19×!).',
      noteRedesign: 'Anionic c-Mods (MCC950 Q = −1, Atorvastatin Q = −1, Cromolyn Q = −2) evade lysosomal trapping (0%) and selectively enter +7.0 mV NLRP3 condensates to fluidize them 162–484×!',
      parent:   { mode: 'dibase', pka1: 9.7, pka2: 8.3, clogp: 3.8, ph: 7.4, lyso: 3.0, psi: 7.0 },
      redesign: { mode: 'acid',   pka1: 3.8, pka2: 4.5, clogp: 2.6, ph: 7.4, lyso: 3.0, psi: 7.0 },
    },
    npm1c_sponge: {
      label: 'Study 11: NPM1c+ AML C-Body Sponge & IMAT_MOD1',
      wave: 'Studies 11 & 18 · Acidic Nuclear C-Body (−9.5 mV) Escape',
      parentName: 'Imatinib / Revumenib (Basic Piperazine, C-Body & Vacuole Trapped)',
      redesignName: 'IMAT_MOD1 Neutral Morpholine (Q = 0, 2.4–3.8× Sponge Escape!)',
      noteParent: 'Unfolded NPM1c+ W288fs pentamers (−97.5e) form dense nuclear C-bodies that team up with leukemic lysosomes to trap basic piperazine/amine oncology drugs (Imatinib Kp_scaf = 2.03, Venetoclax 1.42, Revumenib 1.22).',
      noteRedesign: 'Swapping the solvent-exposed piperazine exit vector to neutral morpholine (IMAT_MOD1, Q = 0) eliminates both lysosomal trapping and C-body sequestration (Kp_scaf → 0.84, r flips +0.85 → −0.45)!',
      parent:   { mode: 'dibase',  pka1: 8.1, pka2: 7.2, clogp: 3.5, ph: 7.2, lyso: 3.5, psi: -9.5 },
      redesign: { mode: 'neutral', pka1: 4.5, pka2: 4.0, clogp: 3.2, ph: 7.2, lyso: 3.5, psi: -9.5 },
    },
    channelome_pka: {
      label: 'Studies 15 & 17: Channelome PKA & Suzetrigine (Q=0)',
      wave: 'Studies 15 & 17 · CFTR 9pS (−4.8 mV) & Nav1.8 Anti-Trapping',
      parentName: 'Basic Channel Blocker (pKa 8.6, Lysosome-Sunk & Donnan-Shifted)',
      redesignName: 'Suzetrigine / VX-548 & Ivacaftor (Neutral Q = 0, Zero Sink Loss!)',
      noteParent: 'Basic amine channel blockers suffer heavy lysosomal trapping and dramatic local concentration swings whenever PKA phosphorylation flips channel IDRs (e.g. CFTR R-domain +1.4 → −4.8 mV) or ictal acidosis hits pH 6.4.',
      noteRedesign: 'Neutral clinical modulators like Suzetrigine (VX-548, FDA 2025) and Ivacaftor maintain Kp ≈ 0.95–0.99 across cytosolic IDRs with 0% acidic organelle loss, delivering clean transmembrane VSD/gating engagement.',
      parent:   { mode: 'base',    pka1: 8.6, pka2: 6.0, clogp: 4.2, ph: 7.4, lyso: 2.5, psi: -4.8 },
      redesign: { mode: 'neutral', pka1: 4.2, pka2: 4.0, clogp: 4.1, ph: 7.4, lyso: 2.5, psi: -4.8 },
    },
    anesthetic_synapse: {
      label: 'Study 16: Synaptic Anesthetics (SYN1 +5 mV vs PSD)',
      wave: 'Study 16 · Presynaptic SYN1 (+5.0 mV) vs Excitatory PSD',
      parentName: 'Lidocaine (+1e Cation, Donnan-Excluded from +5 mV SYN1 Core)',
      redesignName: 'Propofol (Q = 0, λ = 0.86) — Melts Excitatory PSD / Boosts Inhibitory!',
      noteParent: 'Cationic local anesthetics like Lidocaine (pKa 7.9, +1e) get trapped in acidic synaptic vesicles and electrostatically repelled from the +5.03 mV presynaptic Synapsin-1 core into an interfacial ring.',
      noteRedesign: 'Neutral hyper-sticky Propofol (Q = 0, pKa 11.1 phenolic OH) bypasses vesicle trapping and +5 mV Donnan barriers, selectively demixing excitatory PSD-95/SynGAP1 (3.85× drop) while enhancing inhibitory Gephyrin/GABRA1!',
      parent:   { mode: 'base',    pka1: 7.9, pka2: 5.0, clogp: 2.4, ph: 7.4, lyso: 2.2, psi: 5.03 },
      redesign: { mode: 'neutral', pka1: 4.0, pka2: 4.0, clogp: 3.8, ph: 7.4, lyso: 2.2, psi: 5.03 },
    },
    fus_g3bp1_als: {
      label: 'Study 19: FUS (+9.6 mV) vs G3BP1 SG (−7.6 mV) & Lipoamide',
      wave: 'Study 19 · ALS6 FUS (+9.56 mV) & G3BP1+RNA Stress Granules (−7.30 mV)',
      parentName: 'Mitoxantrone (+2e Cation, +1.85 kJ/mol FUS Donnan Barrier & Lysosome Sink)',
      redesignName: 'Lipoamide (Q = 0, λ = 0.74 — Donnan-Immune, −24.2%* SG Dissolver!)',
      noteParent: 'Dicationic Mitoxantrone (pKa 8.3/8.1, +2e) suffers quadratic acidic-organelle sequestration plus +1.85 kJ/mol electrostatic repulsion from +9.56 mV FUS condensates, parking in a 1.22× interfacial corona (Kp_core = 0.787).',
      noteRedesign: 'Neutral amphiphilic Lipoamide (Q = 0, λ = 0.74) experiences 0% lysosomal trapping and zero Donnan penalty across both +9.5 mV FUS and −7.3 mV G3BP1+RNA (Kp = 1.03–1.08), progressively dissolving stress granules (−24.2%*, p = 0.0145*)!',
      parent:   { mode: 'dibase',  pka1: 8.3, pka2: 8.1, clogp: 1.8, ph: 7.4, lyso: 3.0, psi: 9.56 },
      redesign: { mode: 'neutral', pka1: 4.0, pka2: 4.0, clogp: 2.1, ph: 7.4, lyso: 3.0, psi: 9.56 },
    },
  };

  function calcPhysics(st) {
    const k_mv = 61.50;
    const ph_l = 4.8;
    const ph_c = st.ph;
    let q_c = 0.0;
    let k_hh = 1.0;

    if (st.mode === 'base') {
      q_c = 1.0 / (1.0 + Math.pow(10, ph_c - st.pka1));
      k_hh = (1.0 + Math.pow(10, st.pka1 - ph_l)) / (1.0 + Math.pow(10, st.pka1 - ph_c));
    } else if (st.mode === 'dibase') {
      q_c = 1.0 / (1.0 + Math.pow(10, ph_c - st.pka1)) + 1.0 / (1.0 + Math.pow(10, ph_c - st.pka2));
      const num = 1.0 + Math.pow(10, st.pka1 - ph_l) + Math.pow(10, st.pka1 + st.pka2 - 2 * ph_l);
      const den = 1.0 + Math.pow(10, st.pka1 - ph_c) + Math.pow(10, st.pka1 + st.pka2 - 2 * ph_c);
      k_hh = num / den;
    } else if (st.mode === 'neutral') {
      q_c = 0.0;
      k_hh = 1.0;
    } else if (st.mode === 'zwitterion') {
      q_c = 1.0 / (1.0 + Math.pow(10, ph_c - 8.3)) - 1.0 / (1.0 + Math.pow(10, 3.0 - ph_c));
      k_hh = (1.0 + Math.pow(10, 3.0 - ph_l)) / (1.0 + Math.pow(10, 3.0 - ph_c));
    } else if (st.mode === 'acid') {
      q_c = -1.0 / (1.0 + Math.pow(10, st.pka1 - ph_c));
      k_hh = (1.0 + Math.pow(10, ph_l - st.pka1)) / (1.0 + Math.pow(10, ph_c - st.pka1));
    } else if (st.mode === 'polyacid_6') {
      q_c = -(1.0 / (1.0 + Math.pow(10, st.pka1 - ph_c)) + 5.0 / (1.0 + Math.pow(10, st.pka2 - ph_c)));
      k_hh = 0.0001;
    }

    const eff_lp = Math.max(-2.5, Math.min(st.clogp, 7.2));
    const k_mem = Math.pow(10, Math.max(-0.25, -0.25 + 0.16 * eff_lp + 0.30));
    const kp_lyso = k_hh * k_mem;

    // Screened Boltzmann coupling for polyanions in condensates
    const coup = Math.abs(q_c) > 2.2 ? 0.65 : 1.0;
    const log_kp_cond = -0.20 + 0.09 * eff_lp + 0.45 - coup * q_c * (st.psi / k_mv);
    const kp_cond = Math.pow(10, Math.min(5.5, Math.max(-2.5, log_kp_cond)));

    const phi_l = 0.015 * st.lyso;
    const phi_d = 0.018;
    const phi_c = Math.max(0.5, 1.0 - phi_l - phi_d);

    const denom = phi_c + phi_l * kp_lyso + phi_d * kp_cond;
    const frac_lyso = 100.0 * (phi_l * kp_lyso) / denom;
    const frac_cond = 100.0 * (phi_d * kp_cond) / denom;
    const frac_cyto = 100.0 * phi_c / denom;

    const lyso_t50 = 0.45 * (1.0 + 0.025 * (phi_l * kp_lyso));
    const t50_days = Math.min(120.0, lyso_t50);

    // Target engagement proxy (combines free fraction & condensate co-localization)
    const e_ratio = 4.5 * (phi_c / denom) * Math.pow(kp_cond, 0.45);
    const eng_pct = 100.0 * e_ratio / (1.0 + e_ratio);

    return { q_c, k_hh, kp_lyso, kp_cond, frac_lyso, frac_cond, frac_cyto, t50_days, eng_pct };
  }

  window.initCockpitSimulator = function () {
    const urlPreset = new URLSearchParams(window.location.search).get('preset');
    let activeKey = PRESETS[urlPreset] ? urlPreset : 'hcq_mtx';
    let showingRedesign = false;
    let state = { ...PRESETS[activeKey].parent };

    const els = {
      presetBar: document.getElementById('preset-bar'),
      banner: document.getElementById('preset-banner'),
      btnToggle: document.getElementById('btn-toggle-redesign'),
      mode: document.getElementById('ctrl-mode'),
      pka1: document.getElementById('sl-pka1'),
      pka2: document.getElementById('sl-pka2'),
      grpPka2: document.getElementById('grp-pka2'),
      clogp: document.getElementById('sl-clogp'),
      ph: document.getElementById('sl-ph'),
      lyso: document.getElementById('sl-lyso'),
      psi: document.getElementById('sl-psi'),
      readouts: document.getElementById('live-readouts'),
      cvCell: document.getElementById('cv-cell'),
      cvKin: document.getElementById('cv-kinetics'),
    };

    // Build preset buttons
    const presetBadge = document.getElementById('cockpit-preset-badge');
    if (presetBadge) presetBadge.textContent = `${Object.keys(PRESETS).length} Clinical Study Presets (Parent vs. Redesign)`;
    els.presetBar.innerHTML = Object.entries(PRESETS).map(([k, pr]) =>
      `<button class="preset-btn ${k === activeKey ? 'active' : ''}" data-preset="${k}">${pr.label}</button>`
    ).join('');

    els.presetBar.querySelectorAll('.preset-btn').forEach(btn => {
      btn.onclick = () => {
        activeKey = btn.dataset.preset;
        showingRedesign = false;
        state = { ...PRESETS[activeKey].parent };
        els.presetBar.querySelectorAll('.preset-btn').forEach(b => b.classList.toggle('active', b === btn));
        syncSlidersFromState();
        updateAll();
      };
    });

    els.btnToggle.onclick = () => {
      showingRedesign = !showingRedesign;
      state = { ...(showingRedesign ? PRESETS[activeKey].redesign : PRESETS[activeKey].parent) };
      syncSlidersFromState();
      updateAll();
    };

    function syncSlidersFromState() {
      els.mode.value = state.mode;
      els.pka1.value = state.pka1;
      els.pka2.value = state.pka2;
      els.clogp.value = state.clogp;
      els.ph.value = state.ph;
      els.lyso.value = state.lyso;
      els.psi.value = state.psi;
    }

    function readSliders() {
      state.mode = els.mode.value;
      state.pka1 = parseFloat(els.pka1.value);
      state.pka2 = parseFloat(els.pka2.value);
      state.clogp = parseFloat(els.clogp.value);
      state.ph = parseFloat(els.ph.value);
      state.lyso = parseFloat(els.lyso.value);
      state.psi = parseFloat(els.psi.value);
    }

    [els.mode, els.pka1, els.pka2, els.clogp, els.ph, els.lyso, els.psi].forEach(el => {
      el.addEventListener('input', () => { readSliders(); updateAll(); });
    });

    // Particle simulation pool for Canvas 1
    const N_PARTICLES = 90;
    const particles = Array.from({ length: N_PARTICLES }, (_, i) => ({
      id: i,
      x: 100 + Math.random() * 640,
      y: 40 + Math.random() * 270,
      vx: (Math.random() - 0.5) * 1.4,
      vy: (Math.random() - 0.5) * 1.4,
      zone: 'cyto',
    }));

    let lastMetrics = calcPhysics(state);
    let baseMetrics = calcPhysics(PRESETS[activeKey].parent);

    function reassignParticles(m) {
      const nLyso = Math.round((m.frac_lyso / 100) * N_PARTICLES);
      const nCond = Math.round((m.frac_cond / 100) * N_PARTICLES);
      for (let i = 0; i < N_PARTICLES; i++) {
        if (i < nLyso) particles[i].zone = 'lyso';
        else if (i < nLyso + nCond) particles[i].zone = 'cond';
        else particles[i].zone = 'cyto';
      }
    }

    function fmtFold(x) {
      if (x >= 1e6) return (x / 1e6).toFixed(2) + 'M×';
      if (x >= 1000) return Math.round(x).toLocaleString() + '×';
      if (x >= 10) return x.toFixed(1) + '×';
      return x.toFixed(2) + '×';
    }

    function updateAll() {
      const pr = PRESETS[activeKey];
      document.getElementById('val-mode').textContent = state.mode;
      document.getElementById('val-pka1').textContent = state.pka1.toFixed(1);
      document.getElementById('val-pka2').textContent = state.pka2.toFixed(1);
      document.getElementById('val-clogp').textContent = state.clogp.toFixed(1);
      document.getElementById('val-ph').textContent = state.ph.toFixed(1);
      document.getElementById('val-lyso').textContent = state.lyso.toFixed(2) + '×';
      document.getElementById('val-psi').textContent = (state.psi >= 0 ? '+' : '') + state.psi.toFixed(1) + ' mV';
      els.grpPka2.style.display = (state.mode === 'dibase' || state.mode === 'polyacid_6') ? 'block' : 'none';

      els.btnToggle.textContent = showingRedesign ? '← Switch to Parent Drug' : 'Compare Redesign ⇄';
      els.banner.className = 'callout ' + (showingRedesign ? 'c-emerald' : 'c-rose');
      els.banner.innerHTML = `<div class="callout-title">${showingRedesign ? '✓ ' + pr.redesignName : '⚠ ' + pr.parentName}</div><div>${showingRedesign ? pr.noteRedesign : pr.noteParent}</div>`;

      lastMetrics = calcPhysics(state);
      baseMetrics = calcPhysics(pr.parent);
      reassignParticles(lastMetrics);

      const m = lastMetrics;
      const cards = [
        { v: (m.q_c >= 0 ? '+' : '') + m.q_c.toFixed(2) + ' e', l: 'Net Charge Q', s: `at pH ${state.ph.toFixed(1)}`, c: '' },
        { v: fmtFold(m.k_hh), l: 'de Duve K_lyso', s: 'Trans-lysosomal pH ratio', c: m.k_hh > 500 ? 'k-rose' : 'k-emerald' },
        { v: m.frac_lyso.toFixed(1) + '%', l: 'Lysosome Trapped', s: `Kp_Lyso = ${fmtFold(m.kp_lyso)}`, c: m.frac_lyso > 65 ? 'k-rose' : 'k-emerald' },
        { v: m.frac_cond.toFixed(1) + '%', l: 'In Condensate', s: `Kp_Cond = ${fmtFold(m.kp_cond)}`, c: 'k-violet' },
        { v: m.t50_days >= 119 ? '>120 d' : m.t50_days.toFixed(1) + ' d', l: 'Washout t50', s: 'Depot hysteresis scale', c: m.t50_days > 10 ? 'k-amber' : 'k-emerald' },
        { v: m.eng_pct.toFixed(0) + '%', l: 'Target Engagement', s: 'Effective free + local', c: 'k-sky' },
      ];
      els.readouts.innerHTML = cards.map(c => `
        <div class="kpi-card ${c.c}" style="padding:0.72rem 0.85rem;">
          <div class="kpi-value" style="font-size:1.25rem;">${c.v}</div>
          <div class="kpi-label" style="font-size:0.69rem;">${c.l}</div>
          <div class="kpi-sub" style="font-size:0.70rem;">${c.s}</div>
        </div>
      `).join('');

      drawKineticsCanvas();
    }

    // Draw Canvas 2: 0-60 Day Loading & Washout Hysteresis Curve
    function drawKineticsCanvas() {
      const cv = els.cvKin;
      const ctx = cv.getContext('2d');
      const W = cv.width, H = cv.height;
      ctx.clearRect(0, 0, W, H);
      ctx.fillStyle = '#050a14';
      ctx.fillRect(0, 0, W, H);

      const pad = { l: 58, r: 24, t: 28, b: 40 };
      const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;

      // Grid lines
      ctx.strokeStyle = 'rgba(148,163,184,0.16)';
      ctx.lineWidth = 1;
      for (let g = 0; g <= 4; g++) {
        const y = pad.t + (ph * g) / 4;
        ctx.beginPath(); ctx.moveTo(pad.l, y); ctx.lineTo(W - pad.r, y); ctx.stroke();
        ctx.fillStyle = '#94a3b8'; ctx.font = '11px JetBrains Mono, monospace'; ctx.textAlign = 'right';
        ctx.fillText((100 - g * 25) + '%', pad.l - 8, y + 4);
      }
      // 30-day drug-stop divider
      const xStop = pad.l + pw * 0.5;
      ctx.strokeStyle = 'rgba(245,158,11,0.45)';
      ctx.setLineDash([5, 4]);
      ctx.beginPath(); ctx.moveTo(xStop, pad.t); ctx.lineTo(xStop, H - pad.b); ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = '#fcd34d'; ctx.font = 'bold 11px Inter, sans-serif'; ctx.textAlign = 'center';
      ctx.fillText('← Daily Dosing (Days 0–30)  |  Drug Stopped / Washout (Days 30–60) →', xStop, 16);

      for (let d = 0; d <= 60; d += 10) {
        const x = pad.l + (pw * d) / 60;
        ctx.fillStyle = '#94a3b8'; ctx.font = '11px JetBrains Mono, monospace'; ctx.textAlign = 'center';
        ctx.fillText(d + 'd', x, H - 14);
      }

      function plotCurve(t50, maxOcc, color, dashed) {
        const tau = Math.max(0.35, t50 / Math.LN2);
        ctx.strokeStyle = color;
        ctx.lineWidth = 2.6;
        if (dashed) ctx.setLineDash([7, 5]); else ctx.setLineDash([]);
        ctx.beginPath();
        for (let px = 0; px <= pw; px += 2) {
          const day = (px / pw) * 60;
          let occ = 0;
          if (day <= 30) {
            occ = maxOcc * (1.0 - Math.exp(-day / tau));
          } else {
            const at30 = maxOcc * (1.0 - Math.exp(-30 / tau));
            occ = at30 * Math.exp(-(day - 30) / tau);
          }
          const y = pad.t + ph * (1.0 - occ / 100.0);
          if (px === 0) ctx.moveTo(pad.l + px, y); else ctx.lineTo(pad.l + px, y);
        }
        ctx.stroke();
        ctx.setLineDash([]);
      }

      plotCurve(baseMetrics.t50_days, baseMetrics.eng_pct, '#fb7185', true);
      plotCurve(lastMetrics.t50_days, lastMetrics.eng_pct, '#38bdf8', false);

      // Legend badge
      ctx.fillStyle = '#e2e8f0'; ctx.font = 'bold 11.5px Inter, sans-serif'; ctx.textAlign = 'left';
      ctx.fillText(`Active: t50 = ${lastMetrics.t50_days >= 119 ? '>120' : lastMetrics.t50_days.toFixed(1)} d | Peak Occ = ${lastMetrics.eng_pct.toFixed(0)}%`, pad.l + 10, pad.t + 18);
      ctx.fillStyle = '#fda4af';
      ctx.fillText(`Parent: t50 = ${baseMetrics.t50_days >= 119 ? '>120' : baseMetrics.t50_days.toFixed(1)} d | Peak Occ = ${baseMetrics.eng_pct.toFixed(0)}%`, pad.l + 10, pad.t + 36);
    }

    // Animate Canvas 1: Live Cellular Microenvironment
    function animateCell() {
      const cv = els.cvCell;
      const ctx = cv.getContext('2d');
      const W = cv.width, H = cv.height;
      ctx.clearRect(0, 0, W, H);
      ctx.fillStyle = '#050a14';
      ctx.fillRect(0, 0, W, H);

      // Cytosol boundary
      ctx.strokeStyle = '#1e293b';
      ctx.lineWidth = 2;
      ctx.strokeRect(14, 14, W - 28, H - 28);
      ctx.fillStyle = '#64748b';
      ctx.font = 'bold 11.5px Inter, sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText(`BULK CYTOSOL  (pH ${state.ph.toFixed(1)} · Free Fraction: ${lastMetrics.frac_cyto.toFixed(1)}%)`, W / 2, 34);

      // Left Zone: Acidic Lysosome / Vesicle (scales radius smoothly with lyso expansion 1x -> 6x)
      const lx = 195, ly = 190, lr = 52 + state.lyso * 12.5;
      const lg = ctx.createRadialGradient(lx, ly, 10, lx, ly, lr);
      lg.addColorStop(0, 'rgba(244,63,94,0.32)');
      lg.addColorStop(1, 'rgba(244,63,94,0.06)');
      ctx.fillStyle = lg;
      ctx.beginPath(); ctx.arc(lx, ly, lr, 0, Math.PI * 2); ctx.fill();
      ctx.strokeStyle = '#fb7185'; ctx.lineWidth = 2.2; ctx.stroke();
      ctx.fillStyle = '#fda4af'; ctx.font = 'bold 12px Inter, sans-serif';
      ctx.fillText(`ACIDIC LYSOSOMES (${state.lyso.toFixed(1)}×)`, lx, ly - lr - 14);
      ctx.fillStyle = '#fecdd3'; ctx.font = '11px JetBrains Mono, monospace';
      ctx.fillText(`pH 4.8 · ${lastMetrics.frac_lyso.toFixed(1)}% trapped`, lx, ly + lr + 18);

      // Right Zone: Target Biomolecular Condensate (color reflects Donnan sign: emerald +mV, sky -mV, slate 0 mV)
      const cx = 645, cy = 190, cr = 92;
      const isPos = state.psi >= 0.5, isNeg = state.psi <= -0.5;
      const cCol = isPos ? '#10b981' : (isNeg ? '#38bdf8' : '#94a3b8');
      const cg = ctx.createRadialGradient(cx, cy, 10, cx, cy, cr);
      cg.addColorStop(0, isPos ? 'rgba(16,185,129,0.34)' : (isNeg ? 'rgba(56,189,248,0.34)' : 'rgba(148,163,184,0.22)'));
      cg.addColorStop(1, 'rgba(15,23,42,0.05)');
      ctx.fillStyle = cg;
      ctx.beginPath(); ctx.arc(cx, cy, cr, 0, Math.PI * 2); ctx.fill();
      ctx.strokeStyle = cCol; ctx.lineWidth = 2.2; ctx.setLineDash([6, 4]); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = cCol; ctx.font = 'bold 12px Inter, sans-serif';
      ctx.fillText(`TARGET CONDENSATE (${state.psi >= 0 ? '+' : ''}${state.psi.toFixed(1)} mV)`, cx, cy - cr - 14);
      ctx.fillStyle = '#e2e8f0'; ctx.font = '11px JetBrains Mono, monospace';
      ctx.fillText(`${lastMetrics.frac_cond.toFixed(1)}% in droplet · Kp = ${fmtFold(lastMetrics.kp_cond)}`, cx, cy + cr + 18);

      // Particle color based on net charge at cytosolic pH
      const pCol = lastMetrics.q_c > 0.25 ? '#fb7185' : (lastMetrics.q_c < -0.25 ? '#10b981' : '#38bdf8');

      for (const p of particles) {
        let tx = W / 2, ty = H / 2, maxR = 140;
        if (p.zone === 'lyso') { tx = lx; ty = ly; maxR = lr - 10; }
        else if (p.zone === 'cond') { tx = cx; ty = cy; maxR = cr - 10; }

        if (p.zone !== 'cyto') {
          const dx = tx - p.x, dy = ty - p.y;
          const dist = Math.hypot(dx, dy) || 1;
          if (dist > maxR) {
            p.vx += (dx / dist) * 0.45;
            p.vy += (dy / dist) * 0.45;
          }
        } else {
          // Gently repel from inside lyso/cond if assigned to cyto
          for (const [ox, oy, orad] of [[lx, ly, lr + 12], [cx, cy, cr + 12]]) {
            const dx = p.x - ox, dy = p.y - oy;
            const d = Math.hypot(dx, dy) || 1;
            if (d < orad) { p.vx += (dx / d) * 0.4; p.vy += (dy / d) * 0.4; }
          }
        }

        p.vx = (p.vx + (Math.random() - 0.5) * 0.35) * 0.94;
        p.vy = (p.vy + (Math.random() - 0.5) * 0.35) * 0.94;
        p.x = Math.max(24, Math.min(W - 24, p.x + p.vx));
        p.y = Math.max(46, Math.min(H - 30, p.y + p.vy));

        ctx.fillStyle = p.zone === 'lyso' && (state.mode === 'base' || state.mode === 'dibase') ? '#fb7185' : pCol;
        ctx.beginPath();
        ctx.arc(p.x, p.y, 4.3, 0, Math.PI * 2);
        ctx.fill();
      }

      requestAnimationFrame(animateCell);
    }

    syncSlidersFromState();
    updateAll();
    requestAnimationFrame(animateCell);
  };
})();
