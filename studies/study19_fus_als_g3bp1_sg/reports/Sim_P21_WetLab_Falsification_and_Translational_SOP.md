# Sim_P21 Wet-Lab Falsification & Translational Experimental SOP (Protocols E-01 to E-06)

**Study 19 (`Sim_P21`):** FUS ALS Type 6 & G3BP1 Stress-Granule Hardening, Karyopherin-$\beta 2$ Chaperone Rescue & Lipoamide Pharmacology  
**Calibration Target:** $T = 310.15\text{ K}$ ($37^\circ\text{C}$), $\text{pH } 7.4$, $150\text{ mM KCl}$ ($\lambda_D = 0.7785\text{ nm}$) vs. $60\text{ mM KCl}$ ($\lambda_D = 1.2310\text{ nm}$)

---

## 1. Six Quantitative Sign-Test Predictions for Bench Falsification

| Protocol ID | Bench Assay | Perturbation Pair | Quantitative `Sim_P21` Prediction | Falsification Criterion |
|---|---|---|---|---|
| **E-01** | FUS Saturation Concentration ($c_{\text{sat}}$) & Turbidity ($A_{395}$) | Human `FUS WT` vs. Charge-Preserved `25x R->K` ($10\text{ }\mu\text{M}$, $150\text{ mM KCl}$, pH 7.4) | `25x R->K` increases $c_{\text{sat}}$ by $>50\times$ ($K_p: 14,425 \to 3.59$, $c_{\text{dense}}: 288.5 \to 103.3\text{ mg/mL}$) at identical $+13.2e$ net charge | Falsified if `25x R->K` retains $c_{\text{sat}} < 2\times$ WT |
| **E-02** | ALS6 `FUS P525L` Rescue vs. Compaction (Confocal FRAP + Spin-Down $c_{\text{dil}}$) | `FUS P525L` ($10\text{ }\mu\text{M}$) $+ 7.5\text{ }\mu\text{M}$ `KapB2 Acidic H8 Loop` vs. $+ 5\text{ }\mu\text{M}$ `Poly-U RNA30` | `KapB2 H8` clears supernatant $c_{\text{dil}}$ leakage ($1.58 \to 0.00\text{ mg/mL}$), collapses zeta/Donnan potential ($+9.2 \to -0.3\text{ mV}$), and preserves mobile FRAP ($t_{1/2} < 8\text{ s}$), whereas bare `RNA30` hyper-compacts droplets ($+12.9\%$ density) and slows FRAP | Falsified if `KapB2 H8` hyper-compacts FUS density above WT or fails to suppress `P525L` soluble shedding |
| **E-03** | G3BP1 Stress-Granule Orthogonal Dissolution Triad | `G3BP1 (142–466)` $+ \text{poly-U RNA}$ under (a) CK2 `pS149`, (b) $60\text{ mM}$ KCl hypotonic shift, or (c) $100\text{ }\mu\text{M}$ `(R/S)-Lipoamide` | All three triggers significantly reduce condensed core mass fraction ($f_{|z|\le 18.4}: 0.619 \to 0.470$ [`pS149`], $0.492$ [$60\text{ mM}$], $0.469$ [`Lipoamide`]) and elevate soluble $c_{\text{dil}}$ ($+29\%$ to $+74\%$) | Falsified if neutral `Lipoamide` increases G3BP1+RNA condensed mass fraction relative to vehicle |
| **E-04** | Opposite-Sign Donnan Drug Partitioning Microscopy | Confocal $K_p$ of `Mitoxantrone (+2e)` & `EGCG (0e)` in RNA-free `FUS` vs. `Cromolyn (-2e)` & `HCQ (+1e)` in `G3BP1+RNA` | In $+9.6\text{ mV}$ RNA-free FUS, `Mitoxantrone (+2e)` forms an interfacial rim ($\text{iface/core} = 1.22$, core $K_p = 0.79$) until poly-U RNA flips $V_m < 0$, whereas `EGCG (0e)` penetrates the core ($K_p = 1.04$). In $-7.6\text{ mV}$ G3BP1+RNA, `Cromolyn (-2e)` is core-depleted ($K_p = 0.87$) while `HCQ (+1e)` enriches at the interface/core ($1.08$) | Falsified if `+2e Mitoxantrone` enriches more strongly in RNA-free `+9.6 mV` FUS cores than in RNA-loaded `-1.7 mV` FUS–RNA droplets |
| **E-05** | ITC / BLI & H/D-Exchange on `KapB2` + `FUS PY-NLS (507–526)` | `WT` vs. `R521C` (adult ALS6) vs. `P525L` (juvenile ALS6) peptides binding `TNPO1` | `R521C` induces distributed Epitope-1/2 groove sliding ($+56.4\%$ pose RMSD), whereas `P525L` selectively deprotects C-terminal `R524–L525–Y526` (`Tyr526` distance $+10.3\%$, Epitope-3 contacts $-30.6\%$) while sparing `Arg521` protection | Falsified if HDX-MS shows greater Epitope-2 (`515–521`) deprotection in `P525L` than in `R521C` |
| **E-06** | `G3BP1 NTF2L (1–139)` CD Thermal Melt + Caprin1 FG-Peptide FP | `NTF2L WT` vs. `F33W` ($150\text{ mM KCl}$, $37^\circ\text{C}$) | `F33W` preserves global $T_m$ within $\pm 1.5^\circ\text{C}$ (MD RMSD $1.81$ vs. $1.94\text{ Å}$, $R_g = 14.52$ vs. $14.51\text{ Å}$) while expanding the `Phe15–Trp33` cleft $+0.68\text{ Å}$ ($+7.2\%$) to shift Caprin1/USP10 FG-motif $K_d$ | Falsified if `F33W` globally unfolds monomeric/dimeric NTF2L at $37^\circ\text{C}$ |

---

## 2. Buffer & Reconstitution Conditions

1. **Physiological Exact-Debye Assay Buffer ($\lambda_D = 0.7785\text{ nm}$):** $20\text{ mM}$ HEPES-KOH ($\text{pH } 7.40$ at $37^\circ\text{C}$), $150\text{ mM}$ KCl, $1\text{ mM}$ TCEP (omitted in redox-coupled Lipoamide controls), $0.5\text{ mg/mL}$ RNase-free BSA passivated glass chambers.
2. **Hypotonic Debye-Expansion Buffer ($\lambda_D = 1.2310\text{ nm}$):** Identical $20\text{ mM}$ HEPES-KOH ($\text{pH } 7.40$) adjusted to $60\text{ mM}$ KCl.
3. **Spin-Down $c_{\text{dil}}$ Quantification:** Incubate $50\text{ }\mu\text{L}$ reactions at $37.0^\circ\text{C}$ for $20\text{ min}$, centrifuge at $16,000 \times g$ ($10\text{ min}$, $37^\circ\text{C}$), and quantify supernatant $A_{280}$ / mCherry fluorescence against a monomeric SDS calibration curve.
