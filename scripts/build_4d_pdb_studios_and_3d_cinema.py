#!/usr/bin/env python3
r"""Unified Zero-GPU Generator for 4D WebGL 3Dmol.js All-Atom Trajectory Studios
and Split-Screen True 3D Molecular Structure + Live Telemetry 1080p H.264 MP4s.

Strictly CPU-Only (CUDA_VISIBLE_DEVICES="") so active multi-GPU OpenMM runs remain untouched.
Implements:
  1. Exact 27-image triclinic Voronoi minimum-image PBC unwrapping (sequential intra-chain
     + inter-chain COM-to-COM Voronoi image locking) with contiguous C-alpha bond auditing.
  2. Core-specific Kabsch superposition (0.0 to 15.0 ns, 26 frames for WebGL, 151 frames for 1080p MP4).
  3. Self-contained 4D 3Dmol.js WebGL Trajectory Studios across Studies 11, 12, 14, 15, 22, 23, 24.
  4. Depth-shaded 3D Molecular Structure + Live Telemetry 1080p H.264 MP4 Cinema for Studies 22, 23, 24.
"""
from __future__ import annotations

import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import math
import subprocess
from pathlib import Path
from typing import Any

import imageio_ffmpeg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np

REPO = Path(__file__).resolve().parent.parent
STUDIES = REPO / "studies"
ZMATT = Path(r"Z:\Matt")
FFMPEG = imageio_ffmpeg.get_ffmpeg_exe()

# All 27 integer lattice shifts in {-1, 0, +1}^3 for exact triclinic Voronoi minimum image
SHIFTS_27 = np.array(
    [[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)],
    dtype=np.float64,
)


def unwrap_voronoi_trajectory(npz_path: Path) -> dict[str, Any]:
    """Load ca_trajectory.npz and perform exact 27-image triclinic Voronoi PBC unwrapping."""
    d = np.load(npz_path, allow_pickle=True)
    ca_nm = np.asarray(d["ca_nm"], dtype=np.float64)  # (T, N, 3)
    box_nm = np.asarray(d["box_nm"], dtype=np.float64)  # (T, 3, 3)
    res = [int(x) for x in d["ca_res"]]
    ch = [str(x) for x in d["ca_ch"]]

    T, N, _ = ca_nm.shape
    out_A = np.zeros_like(ca_nm)

    # Group indices by chain in order of appearance
    chains_order: list[str] = []
    chain_idx: dict[str, list[int]] = {}
    for idx, c in enumerate(ch):
        if c not in chain_idx:
            chains_order.append(c)
            chain_idx[c] = []
        chain_idx[c].append(idx)

    max_contig_bond_A = 0.0

    for t in range(T):
        box = box_nm[t]  # (3, 3) row vectors
        lat_vecs = SHIFTS_27 @ box  # (27, 3)
        pos = ca_nm[t].copy()
        unwrapped = np.zeros_like(pos)

        ref_chain_com = None
        for ci, cname in enumerate(chains_order):
            idxs = chain_idx[cname]
            # First atom of chain: if secondary chain, place closest to Chain 0 COM; if Chain 0 & t>0, temporal continuity
            p0 = pos[idxs[0]]
            if ci == 0:
                if t > 0:
                    prev0 = out_A[t - 1, idxs[0]] / 10.0
                    cands = p0[None, :] + lat_vecs
                    best = np.argmin(np.sum((cands - prev0[None, :]) ** 2, axis=1))
                    p0 = cands[best]
            else:
                cands = p0[None, :] + lat_vecs
                best = np.argmin(np.sum((cands - ref_chain_com[None, :]) ** 2, axis=1))
                p0 = cands[best]

            unwrapped[idxs[0]] = p0
            for k in range(1, len(idxs)):
                ia, ib = idxs[k - 1], idxs[k]
                prev_pt = unwrapped[ia]
                cands = pos[ib][None, :] + lat_vecs
                d2 = np.sum((cands - prev_pt[None, :]) ** 2, axis=1)
                best = int(np.argmin(d2))
                unwrapped[ib] = cands[best]
                if res[ib] == res[ia] + 1:
                    dist_A = float(math.sqrt(d2[best]) * 10.0)
                    if dist_A > max_contig_bond_A:
                        max_contig_bond_A = dist_A

            # Re-check whole secondary chain COM vs primary chain COM
            if ci == 0:
                ref_chain_com = unwrapped[idxs].mean(axis=0)
            else:
                sec_com = unwrapped[idxs].mean(axis=0)
                cands_com = sec_com[None, :] + lat_vecs
                best_c = int(np.argmin(np.sum((cands_com - ref_chain_com[None, :]) ** 2, axis=1)))
                unwrapped[idxs] += lat_vecs[best_c]

        out_A[t] = unwrapped * 10.0  # convert nm -> Angstrom

    return {
        "xyz_A": out_A,
        "res": res,
        "ch": ch,
        "max_bond_A": round(max_contig_bond_A, 3),
    }


def kabsch_fit(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return R, t mapping P -> Q (P @ R + t ~ Q)."""
    pc = P.mean(axis=0)
    qc = Q.mean(axis=0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    R = U @ Vt
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1.0
        R = U @ Vt
    t = qc - pc @ R
    return R, t


def align_pair_trajectories(
    tr_ref: dict[str, Any],
    tr_alt: dict[str, Any],
    exclude_res_A: set[int] | None = None,
    alt_res_offset: int = 0,
    n_web_frames: int = 26,
) -> tuple[dict[str, Any], dict[str, Any], np.ndarray, np.ndarray]:
    """Kabsch-align all 151 frames of tr_ref and tr_alt onto Chain A core of tr_ref[0]."""
    ex = exclude_res_A or set()
    ref_map = {(c, r): i for i, (c, r) in enumerate(zip(tr_ref["ch"], tr_ref["res"]))}
    alt_map = {(c, r): i for i, (c, r) in enumerate(zip(tr_alt["ch"], tr_alt["res"]))}

    core_ref_idx: list[int] = []
    core_alt_idx: list[int] = []
    for (c, r), i_ref in ref_map.items():
        if c != "A" or r in ex:
            continue
        key_alt = ("A", r + alt_res_offset)
        if key_alt in alt_map:
            core_ref_idx.append(i_ref)
            core_alt_idx.append(alt_map[key_alt])

    target_core = tr_ref["xyz_A"][0, core_ref_idx].copy()
    center0 = target_core.mean(axis=0)
    target_core -= center0

    T_ref = tr_ref["xyz_A"].shape[0]
    T_alt = tr_alt["xyz_A"].shape[0]
    aligned_ref = np.zeros_like(tr_ref["xyz_A"])
    aligned_alt = np.zeros_like(tr_alt["xyz_A"])

    for t in range(T_ref):
        R, tr = kabsch_fit(tr_ref["xyz_A"][t, core_ref_idx], target_core)
        aligned_ref[t] = tr_ref["xyz_A"][t] @ R + tr
    for t in range(T_alt):
        R, tr = kabsch_fit(tr_alt["xyz_A"][t, core_alt_idx], target_core)
        aligned_alt[t] = tr_alt["xyz_A"][t] @ R + tr

    idx_ref = np.linspace(0, T_ref - 1, n_web_frames).round().astype(int)
    idx_alt = np.linspace(0, T_alt - 1, n_web_frames).round().astype(int)

    def pack_web(arr: np.ndarray, meta: dict[str, Any], idxs: np.ndarray) -> dict[str, Any]:
        frames = [
            [[round(float(x), 2) for x in pt] for pt in arr[fi]]
            for fi in idxs
        ]
        return {"res": meta["res"], "ch": meta["ch"], "frames": frames, "max_bond_A": meta["max_bond_A"]}

    return pack_web(aligned_ref, tr_ref, idx_ref), pack_web(aligned_alt, tr_alt, idx_alt), aligned_ref, aligned_alt


def pair_dist_series(xyz: np.ndarray, ch: list[str], res: list[int], a: tuple[str, int], b: tuple[str, int]) -> list[float]:
    m = {(c, r): i for i, (c, r) in enumerate(zip(ch, res))}
    if a not in m or b not in m:
        return [0.0] * xyz.shape[0]
    ia, ib = m[a], m[b]
    d = np.linalg.norm(xyz[:, ia, :] - xyz[:, ib, :], axis=1)
    return [round(float(v), 2) for v in d]


def write_4d_studio_html(
    out_path: Path,
    study_badge: str,
    study_slug: str,
    cockpit_file: str,
    title: str,
    subtitle: str,
    footnote_title: str,
    footnote_body: str,
    scenes: list[dict[str, Any]],
    traj_dict: dict[str, Any],
) -> None:
    """Write a standalone, zero-server 4D 3Dmol.js WebGL Trajectory Studio HTML app."""
    scene_btns = []
    for i, sc in enumerate(scenes):
        act = " active" if i == 0 else ""
        scene_btns.append(
            f'<button class="scene-btn{act}" id="sc_{sc["id"]}" onclick="loadScene(\'{sc["id"]}\')">'
            f'{sc["btn_title"]}<small>{sc["btn_sub"]}</small></button>'
        )

    scenes_js = json.dumps(scenes, separators=(",", ":"))
    traj_js = json.dumps(traj_dict, separators=(",", ":"))

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{study_badge} — {title}</title>
<script src="https://cdn.jsdelivr.net/npm/3dmol@2.4.2/build/3Dmol-min.js"></script>
<style>
  :root{{--bg:#060b16;--panel:#0f172a;--card:#16223a;--border:#243554;--text:#e2e8f0;--muted:#94a3b8;--sky:#38bdf8;--emerald:#10b981;--amber:#f59e0b;--rose:#fb7185;--violet:#a78bfa;}}
  *{{box-sizing:border-box;margin:0;padding:0;}}
  html,body{{height:100vh;overflow:hidden;font-family:'Inter',-apple-system,sans-serif;background:var(--bg);color:var(--text);display:flex;flex-direction:column;}}
  header{{padding:10px 18px;background:#0a1120;border-bottom:1px solid var(--border);display:flex;justify-content:space-between;align-items:center;gap:12px;flex-wrap:wrap;}}
  header h1{{font-size:15px;font-weight:800;color:#f8fafc;}}
  header .sub{{font-size:11.2px;color:var(--muted);margin-top:2px;}}
  .nav-pills{{display:flex;gap:8px;flex-wrap:wrap;}}
  .nav-pills a{{text-decoration:none;font-size:11.3px;font-weight:700;padding:6px 11px;border-radius:999px;border:1px solid var(--border);background:#132038;color:#cbd5e1;}}
  .nav-pills a:hover{{border-color:var(--sky);color:#fff;}}
  main{{flex:1;display:grid;grid-template-columns:380px 1fr;min-height:0;}}
  @media(max-width:900px){{main{{grid-template-columns:1fr;grid-template-rows:auto 1fr;}}aside{{max-height:42vh;}}}}
  aside{{background:var(--panel);border-right:1px solid var(--border);padding:13px;display:flex;flex-direction:column;gap:9px;overflow-y:auto;}}
  .sec-lbl{{font-size:10.4px;font-weight:800;text-transform:uppercase;letter-spacing:.8px;color:var(--sky);}}
  .scene-btn{{padding:9px 11px;border:1px solid var(--border);border-radius:9px;background:var(--card);color:#e2e8f0;text-align:left;cursor:pointer;font-size:11.6px;font-weight:700;transition:.14s;}}
  .scene-btn:hover{{border-color:var(--sky);}}
  .scene-btn.active{{border-color:var(--emerald);background:rgba(16,185,129,.15);color:#d1fae5;box-shadow:inset 3px 0 0 var(--emerald);}}
  .scene-btn small{{display:block;font-weight:400;font-size:10.3px;color:var(--muted);margin-top:3px;line-height:1.36;}}
  .ctrl-grid{{display:grid;grid-template-columns:1fr 1fr;gap:6px;}}
  .ctrl-btn{{padding:7px 8px;font-size:11px;font-weight:700;border:1px solid var(--border);border-radius:7px;background:#132038;color:#dbeafe;cursor:pointer;}}
  .ctrl-btn.active{{background:#0284c7;border-color:#38bdf8;color:#fff;}}
  .view-wrap{{position:relative;background:radial-gradient(circle at center,#0f1b31 0%,#050911 100%);min-height:0;}}
  #viewer{{width:100%;height:100%;position:relative;}}
  .hud{{position:absolute;bottom:14px;left:14px;right:14px;max-width:1040px;background:rgba(11,18,34,.92);backdrop-filter:blur(6px);border:1px solid var(--border);border-radius:10px;padding:11px 14px;font-size:11.9px;line-height:1.48;color:#e2e8f0;pointer-events:none;}}
</style>
</head>
<body>
<header>
  <div>
    <h1>{title}</h1>
    <div class="sub">{subtitle}</div>
  </div>
  <div class="nav-pills">
    <a href="../index.html">&larr; {study_badge}</a>
    <a href="{cockpit_file}">Multiphysics Cockpit &rarr;</a>
    <a href="../../../viewer3d.html?wave={study_slug}">All-Atom 3D PDB Studio</a>
  </div>
</header>
<main>
  <aside>
    <div class="sec-lbl">1. Select 15 ns Explicit-Water All-Atom Scene</div>
    {"".join(scene_btns)}

    <div class="sec-lbl" style="margin-top:4px;">2. 0–15 ns PME Trajectory Scrubber</div>
    <div class="ctrl-grid">
      <button class="ctrl-btn active" id="btn_play" onclick="togglePlay()">&#9208; Pause</button>
      <button class="ctrl-btn" onclick="resetCam()">Reset Camera</button>
    </div>
    <div style="font-size:11.2px;display:flex;justify-content:space-between;margin-top:2px;">
      <span>Explicit-Water MD Time</span><strong id="lbl_time" style="color:var(--amber);font-family:monospace;">0.0 / 15.0 ns</strong>
    </div>
    <input type="range" id="sl_frame" min="0" max="25" step="1" value="0" oninput="setFrame(parseInt(this.value,10))">

    <div class="sec-lbl" style="margin-top:4px;">3. Structural Layer Controls</div>
    <div class="ctrl-grid">
      <button class="ctrl-btn active" id="btn_ref" onclick="toggleLayer('ref')">State A (Ref): ON</button>
      <button class="ctrl-btn active" id="btn_alt" onclick="toggleLayer('alt')">State B (Perturb): ON</button>
      <button class="ctrl-btn active" id="btn_hot" onclick="toggleLayer('hot')">Hotspots &amp; Latches: ON</button>
      <button class="ctrl-btn active" id="btn_lbl" onclick="toggleLayer('lbl')">3D Labels: ON</button>
    </div>

    <div style="margin-top:auto;background:#091122;border:1px solid var(--border);border-radius:9px;padding:10px;font-size:11px;line-height:1.45;color:var(--muted);">
      <strong style="color:#f8fafc;display:block;margin-bottom:3px;">{footnote_title}</strong>
      {footnote_body}
    </div>
  </aside>
  <div class="view-wrap">
    <div id="viewer"></div>
    <div class="hud" id="hud"></div>
  </div>
</main>
<script>
const SCENES = {scenes_js};
const TRAJ = {traj_js};
let viewer = null, curIdx = 0, curFrame = 0, playing = true;
const layers = {{ref:true, alt:true, hot:true, lbl:true}};

function drawChainTrace(v, tr, frameIdx, colA, colB, radBase, hotSet, hotCol) {{
  const pts = tr.frames[frameIdx], res = tr.res, ch = tr.ch;
  for (let i = 0; i < pts.length; i++) {{
    const p = pts[i], c = ch[i], r = res[i];
    const isHot = hotSet.has(c + ':' + r);
    const col = isHot ? hotCol : (c === 'A' ? colA : colB);
    if (i > 0 && ch[i] === ch[i-1] && res[i] === res[i-1] + 1) {{
      const pm = pts[i-1];
      const segHot = isHot || hotSet.has(ch[i-1] + ':' + res[i-1]);
      v.addCylinder({{
        start:{{x:pm[0],y:pm[1],z:pm[2]}},
        end:{{x:p[0],y:p[1],z:p[2]}},
        radius: segHot ? radBase * 1.65 : (c === 'B' ? radBase * 1.18 : radBase),
        color: segHot ? hotCol : (c === 'A' ? colA : colB),
        fromCap:1, toCap:1
      }});
    }}
    if (isHot && layers.hot) {{
      v.addSphere({{center:{{x:p[0],y:p[1],z:p[2]}}, radius: radBase * 2.7, color: hotCol}});
    }}
  }}
}}

function findPt(tr, frameIdx, key) {{
  const [c, rStr] = key.split(':');
  const r = parseInt(rStr, 10);
  for (let i = 0; i < tr.res.length; i++) {{
    if (tr.ch[i] === c && tr.res[i] === r) return tr.frames[frameIdx][i];
  }}
  return null;
}}

function drawFrame(keepCam) {{
  if (!viewer) return;
  viewer.removeAllShapes();
  viewer.removeAllLabels();
  const sc = SCENES[curIdx];
  const trA = TRAJ[sc.keyA], trB = TRAJ[sc.keyB];
  const hotA = new Set(layers.hot ? (sc.hotA || []) : []);
  const hotB = new Set(layers.hot ? (sc.hotB || sc.hotA || []) : []);

  if (layers.ref) drawChainTrace(viewer, trA, curFrame, sc.colA, sc.colA_chB || '#14b8a6', 0.28, hotA, sc.hotColA || '#fde047');
  if (layers.alt) drawChainTrace(viewer, trB, curFrame, sc.colB, sc.colB_chB || '#f59e0b', 0.30, hotB, sc.hotColB || '#fb7185');

  let latchTxt = '';
  if (sc.latch) {{
    const [k1, k2A, k2B, lbl] = sc.latch;
    const p1A = findPt(trA, curFrame, k1), p2A = findPt(trA, curFrame, k2A);
    const p1B = findPt(trB, curFrame, sc.latchAlt1 || k1), p2B = findPt(trB, curFrame, k2B || k2A);
    let dA = null, dB = null;
    if (p1A && p2A) {{
      dA = Math.hypot(p1A[0]-p2A[0], p1A[1]-p2A[1], p1A[2]-p2A[2]).toFixed(2);
      if (layers.hot && layers.ref) viewer.addCylinder({{start:{{x:p1A[0],y:p1A[1],z:p1A[2]}}, end:{{x:p2A[0],y:p2A[1],z:p2A[2]}}, radius:0.16, color:'#38bdf8', dashed:true}});
    }}
    if (p1B && p2B) {{
      dB = Math.hypot(p1B[0]-p2B[0], p1B[1]-p2B[1], p1B[2]-p2B[2]).toFixed(2);
      if (layers.hot && layers.alt) viewer.addCylinder({{start:{{x:p1B[0],y:p1B[1],z:p1B[2]}}, end:{{x:p2B[0],y:p2B[1],z:p2B[2]}}, radius:0.18, color:'#fbbf24', dashed:true}});
    }}
    if (dA !== null && dB !== null) {{
      latchTxt = ` &middot; <strong>${{lbl}}:</strong> <span style="color:${{sc.colA}}">${{dA}} &Aring;</span> vs <span style="color:${{sc.colB}}">${{dB}} &Aring;</span>`;
    }}
  }}

  if (layers.lbl && sc.labels) {{
    sc.labels.forEach(([txt, key, useAlt]) => {{
      const tr = useAlt ? trB : trA;
      const p = findPt(tr, curFrame, key);
      if (p) viewer.addLabel(txt, {{position:{{x:p[0]+1.6,y:p[1]+1.0,z:p[2]}}, backgroundColor:'rgba(15,23,42,0.85)', fontColor:'#f8fafc', fontSize:10.5}});
    }});
  }}

  if (!keepCam) {{
    viewer.zoomTo({{}}, 0);
    viewer.zoom(1.08, 0);
  }}
  viewer.render();

  const tNs = (curFrame * 0.6).toFixed(1);
  document.getElementById('lbl_time').textContent = `${{tNs}} / 15.0 ns`;
  document.getElementById('sl_frame').value = curFrame;
  document.getElementById('hud').innerHTML =
    `<strong>Frame ${{curFrame+1}}/26 (t = ${{tNs}} ns)</strong> &middot; ` +
    `<span style="color:${{sc.colA}};font-weight:700;">${{sc.lblA}}</span> vs. ` +
    `<span style="color:${{sc.colB}};font-weight:700;">${{sc.lblB}}</span>${{latchTxt}}<br>` +
    `<span style="color:#cbd5e1;font-size:11.3px;">${{sc.hud_note}}</span>`;
}}

function loadScene(id) {{
  curIdx = SCENES.findIndex(s => s.id === id);
  if (curIdx < 0) curIdx = 0;
  curFrame = 0;
  document.querySelectorAll('.scene-btn').forEach(b => b.classList.remove('active'));
  document.getElementById('sc_' + SCENES[curIdx].id).classList.add('active');
  drawFrame(false);
}}
function setFrame(f) {{ curFrame = f; drawFrame(true); }}
function togglePlay() {{
  playing = !playing;
  const b = document.getElementById('btn_play');
  b.innerHTML = playing ? '&#9208; Pause' : '&#9654; Play 0–15 ns';
  b.classList.toggle('active', playing);
}}
function resetCam() {{ drawFrame(false); }}
function toggleLayer(k) {{
  layers[k] = !layers[k];
  const b = document.getElementById('btn_' + k);
  b.classList.toggle('active', layers[k]);
  const nm = {{ref:'State A (Ref)', alt:'State B (Perturb)', hot:'Hotspots & Latches', lbl:'3D Labels'}};
  b.textContent = `${{nm[k]}}: ${{layers[k] ? 'ON' : 'OFF'}}`;
  drawFrame(true);
}}

window.addEventListener('DOMContentLoaded', () => {{
  viewer = $3Dmol.createViewer(document.getElementById('viewer'), {{backgroundColor:'#050911'}});
  drawFrame(false);
  setInterval(() => {{ if (playing) {{ curFrame = (curFrame + 1) % 26; drawFrame(true); }} }}, 230);
}});
</script>
</body>
</html>
"""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    print(f"  [4D Studio] {out_path.relative_to(REPO)} ({out_path.stat().st_size / 1024:.0f} KB)")


def draw_3d_backbone_panel(
    ax,
    xyz_A: np.ndarray,
    res_A: list[int],
    ch_A: list[str],
    xyz_B: np.ndarray,
    res_B: list[int],
    ch_B: list[str],
    angle_deg: float,
    colA: str,
    colA_chB: str,
    colB: str,
    hot_A: set[tuple[str, int]],
    hot_B: set[tuple[str, int]],
    annotations: list[tuple[str, tuple[str, int], bool, str]],
    latch_pair: tuple[tuple[str, int], tuple[str, int]] | None,
    lim: float,
    title: str,
    badge_txt: str,
) -> None:
    """Project 3D Kabsch-aligned backbones with depth cueing & smooth stereo camera rotation."""
    ax.set_facecolor("#070e1c")
    for sp in ax.spines.values():
        sp.set_color("#243554")
    ax.set_xticks([])
    ax.set_yticks([])

    th = math.radians(angle_deg)
    ct, st = math.cos(th), math.sin(th)
    # Gentle 14-deg tilt around X for true 3D perspective
    cx, sx = math.cos(math.radians(14.0)), math.sin(math.radians(14.0))

    def proj(pts: np.ndarray) -> np.ndarray:
        x = pts[:, 0] * ct + pts[:, 2] * st
        z1 = -pts[:, 0] * st + pts[:, 2] * ct
        y = pts[:, 1] * cx - z1 * sx
        z = pts[:, 1] * sx + z1 * cx
        return np.stack([x, y, z], axis=1)

    pA = proj(xyz_A)
    pB = proj(xyz_B)

    def plot_trace(p: np.ndarray, res: list[int], ch: list[str], c_main: str, c_sec: str, hot: set[tuple[str, int]], hot_col: str, lw_base: float, alpha_base: float):
        segs = []
        cols = []
        lws = []
        for i in range(1, len(res)):
            if ch[i] == ch[i - 1] and res[i] == res[i - 1] + 1:
                segs.append([p[i - 1, :2], p[i, :2]])
                is_h = (ch[i], res[i]) in hot or (ch[i - 1], res[i - 1]) in hot
                cols.append(hot_col if is_h else (c_main if ch[i] == "A" else c_sec))
                lws.append(lw_base * 1.9 if is_h else (lw_base * 0.85 if ch[i] == "B" else lw_base))
        if segs:
            lc = LineCollection(segs, colors=cols, linewidths=lws, alpha=alpha_base, capstyle="round")
            ax.add_collection(lc)
        # Hotspot spheres
        hx, hy = [], []
        for i, (c, r) in enumerate(zip(ch, res)):
            if (c, r) in hot:
                hx.append(p[i, 0])
                hy.append(p[i, 1])
        if hx:
            ax.scatter(hx, hy, s=34, color=hot_col, edgecolors="#020617", linewidths=0.6, zorder=6)

    plot_trace(pA, res_A, ch_A, colA, colA_chB, hot_A, "#38bdf8", 2.0, 0.86)
    plot_trace(pB, res_B, ch_B, colB, "#f59e0b", hot_B, "#fde047", 2.2, 0.92)

    if latch_pair is not None:
        k1, k2 = latch_pair
        mA = {(c, r): i for i, (c, r) in enumerate(zip(ch_A, res_A))}
        mB = {(c, r): i for i, (c, r) in enumerate(zip(ch_B, res_B))}
        if k1 in mA and k2 in mA:
            ax.plot([pA[mA[k1], 0], pA[mA[k2], 0]], [pA[mA[k1], 1], pA[mA[k2], 1]], ls="--", lw=1.6, color="#38bdf8", zorder=7)
        if k1 in mB and k2 in mB:
            ax.plot([pB[mB[k1], 0], pB[mB[k2], 0]], [pB[mB[k1], 1], pB[mB[k2], 1]], ls="--", lw=1.8, color="#fde047", zorder=8)

    mA = {(c, r): i for i, (c, r) in enumerate(zip(ch_A, res_A))}
    mB = {(c, r): i for i, (c, r) in enumerate(zip(ch_B, res_B))}
    for lbl, key, use_B, col in annotations:
        pt = pB[mB[key]] if (use_B and key in mB) else (pA[mA[key]] if key in mA else None)
        if pt is not None:
            ax.scatter([pt[0]], [pt[1]], s=72, color=col, edgecolors="#ffffff", linewidths=1.1, zorder=9)
            ax.text(
                pt[0] + 1.4, pt[1] + 1.0, lbl, color="#f8fafc", fontsize=9.5, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="#0f172a", edgecolor=col, alpha=0.88),
                zorder=10,
            )

    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim * 0.82, lim * 0.82)
    ax.set_title(title, color="#f8fafc", fontsize=12.5, fontweight="bold", pad=7)
    ax.text(
        0.02, 0.95, badge_txt, transform=ax.transAxes, va="top", ha="left",
        color="#e2e8f0", fontsize=9.8, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#111c33", edgecolor="#38bdf8", alpha=0.9),
    )


def render_split_3d_movie(
    out_mp4: Path,
    header_prefix: str,
    left_cfg: dict[str, Any],
    right_cfg: dict[str, Any],
) -> None:
    """Render 151-frame (0-15 ns @ 24 fps) 1080p H.264 MP4 with dual 3D structures + dual live MD plots."""
    n_frames = 151
    fps = 24
    t_ns = np.linspace(0.0, 15.0, n_frames)
    cmd = [
        FFMPEG, "-y", "-f", "rawvideo", "-vcodec", "rawvideo",
        "-s", "1920x1080", "-pix_fmt", "rgb24", "-r", str(fps), "-i", "-",
        "-an", "-vcodec", "libx264", "-pix_fmt", "yuv420p", "-crf", "22",
        "-preset", "fast", "-movflags", "+faststart", str(out_mp4),
    ]
    out_mp4.parent.mkdir(parents=True, exist_ok=True)
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    fig = plt.figure(figsize=(19.2, 10.8), dpi=100, facecolor="#050912")
    try:
        for fi in range(n_frames):
            fig.clf()
            fig.suptitle(
                f"{header_prefix}   |   Explicit-Water All-Atom PME MD: t = {t_ns[fi]:4.1f} / 15.0 ns",
                color="#f8fafc", fontsize=17.5, fontweight="bold", y=0.975,
            )
            ang = 18.0 * math.sin(2.0 * math.pi * fi / n_frames)

            ax_tl = fig.add_axes([0.04, 0.39, 0.44, 0.52])
            ax_tr = fig.add_axes([0.52, 0.39, 0.44, 0.52])
            ax_bl = fig.add_axes([0.06, 0.07, 0.41, 0.25], facecolor="#0a1324")
            ax_br = fig.add_axes([0.54, 0.07, 0.41, 0.25], facecolor="#0a1324")

            for cfg, ax3d, ax1d in ((left_cfg, ax_tl, ax_bl), (right_cfg, ax_tr, ax_br)):
                draw_3d_backbone_panel(
                    ax3d,
                    cfg["xyz_A"][fi], cfg["res_A"], cfg["ch_A"],
                    cfg["xyz_B"][fi], cfg["res_B"], cfg["ch_B"],
                    ang + cfg.get("base_angle", 0.0),
                    cfg["colA"], cfg.get("colA_chB", "#14b8a6"), cfg["colB"],
                    cfg["hot_A"], cfg["hot_B"],
                    cfg["annotations"], cfg.get("latch_pair"),
                    cfg["lim"], cfg["title_3d"], cfg["badge"],
                )
                for sp in ax1d.spines.values():
                    sp.set_color("#243554")
                ax1d.tick_params(colors="#cbd5e1", labelsize=10)
                ax1d.grid(True, alpha=0.18, color="#64748b", ls="--")
                k = max(2, fi + 1)
                ax1d.plot(t_ns[:k], cfg["trace_A"][:k], color=cfg["colA"], lw=2.4, label=cfg["lbl_trace_A"])
                ax1d.plot(t_ns[:k], cfg["trace_B"][:k], color=cfg["colB"], lw=2.4, label=cfg["lbl_trace_B"])
                ax1d.scatter([t_ns[fi], t_ns[fi]], [cfg["trace_A"][fi], cfg["trace_B"][fi]], color=[cfg["colA"], cfg["colB"]], s=48, zorder=5)
                ax1d.set_xlim(0.0, 15.2)
                ax1d.set_ylim(*cfg["ylim"])
                ax1d.set_xlabel("Explicit-Water MD Time (ns)", color="#cbd5e1", fontsize=10.5, fontweight="bold")
                ax1d.set_ylabel(cfg["ylabel"], color="#cbd5e1", fontsize=10.5, fontweight="bold")
                ax1d.set_title(cfg["title_1d"], color="#38bdf8", fontsize=11.2, fontweight="bold")
                ax1d.legend(loc="upper right", facecolor="#0f172a", edgecolor="#334155", labelcolor="#f8fafc", fontsize=9.5)

            fig.canvas.draw()
            buf = np.asarray(fig.canvas.buffer_rgba(), dtype=np.uint8)[:, :, :3]
            proc.stdin.write(buf.tobytes())
    finally:
        plt.close(fig)
        if proc.stdin:
            proc.stdin.close()
        proc.wait()
    print(f"  [3D Movie]  {out_mp4.relative_to(REPO)} ({out_mp4.stat().st_size / 1e6:.2f} MB)")


def register_in_study_json(slug: str, app_entry: tuple[str, str] | None, vid_entry: tuple[str, str] | None) -> None:
    p = STUDIES / slug / "study.json"
    meta = json.loads(p.read_text(encoding="utf-8"))
    if app_entry:
        ac = meta.setdefault("app_captions", {})
        ac[app_entry[0]] = app_entry[1]
    if vid_entry:
        vc = meta.setdefault("video_captions", {})
        vc[vid_entry[0]] = vid_entry[1]
    p.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def build_study22_p24() -> None:
    print("=== Study 22 (Sim_P24: RAB7A / C5orf51 9X2L & 1YHN) ===")
    rdir = ZMATT / "Sim_P24_RAB7A_C5orf51_Endosomal_R01_Atlas/results"
    tr_9x_int = unwrap_voronoi_trajectory(rdir / "P24B_01_9X2L_RAB7A_plus_C5orf51_Intact_rep1/ca_trajectory.npz")
    tr_9x_del = unwrap_voronoi_trajectory(rdir / "P24B_04_9X2L_RAB7A_DeltaC5orf51_Only_rep1/ca_trajectory.npz")
    tr_1y_wt = unwrap_voronoi_trajectory(rdir / "P24B_07_1YHN_RAB7A_WT_RILP_rep1/ca_trajectory.npz")
    tr_1y_t22n = unwrap_voronoi_trajectory(rdir / "P24B_10_1YHN_RAB7A_T22N_LoF_RILP_rep1/ca_trajectory.npz")

    w_9x_int, w_9x_del, f_9x_int, f_9x_del = align_pair_trajectories(tr_9x_int, tr_9x_del, exclude_res_A=set(range(30, 45)))
    w_1y_wt, w_1y_t22n, f_1y_wt, f_1y_t22n = align_pair_trajectories(tr_1y_wt, tr_1y_t22n, exclude_res_A=set(range(30, 45)))
    print(f"  Max contiguous C-alpha bond: 9X2L={w_9x_int['max_bond_A']}/{w_9x_del['max_bond_A']} A, 1YHN={w_1y_wt['max_bond_A']}/{w_1y_t22n['max_bond_A']} A")

    sw1 = [f"A:{r}" for r in range(30, 45)]
    scenes = [
        {
            "id": "s_9x2l",
            "keyA": "x2l_int", "keyB": "x2l_del",
            "colA": "#38bdf8", "colA_chB": "#14b8a6", "colB": "#fb7185",
            "lblA": "9X2L Intact RAB7A (Sky) + C5orf51 (Teal)",
            "lblB": "ΔC5orf51 RAB7A Alone (Rose — 2.21× Switch-I Explosion!)",
            "btn_title": "9X2L Human C5orf51–RAB7A: Switch-I Clamping vs. ΔC5orf51",
            "btn_sub": "n=3 All-Atom MD • Deleting C5orf51 triggers 2.21× Switch-I (30–44) RMSF explosion (p=0.0015**, g=+5.09) & −2.65 Å* T22–Q67 pocket collapse",
            "hotA": sw1 + ["A:22", "A:67"], "hotB": sw1 + ["A:22", "A:67"],
            "latch": ["A:22", "A:67", "A:67", "Catalytic Pocket T22–Q67"],
            "labels": [["Switch-I (30–44)", "A:37", True], ["Thr22 (P-loop)", "A:22", False], ["Gln67 (Sw-II)", "A:67", False], ["C5orf51 Clamp", "B:120", False]],
            "hud_note": "Yellow/Rose spheres = Switch-I (30–44) & T22–Q67 catalytic latch • Teal ribbon = C5orf51 30-residue clamp holding RAB7A GEF-open (16.88 vs 14.23 Å).",
        },
        {
            "id": "s_1yhn",
            "keyA": "yhn_wt", "keyB": "yhn_t22n",
            "colA": "#10b981", "colA_chB": "#38bdf8", "colB": "#f59e0b",
            "lblA": "1YHN RAB7A WT (Emerald) + RILP Coiled-Coil (Sky)",
            "lblB": "GDP-Locked RAB7A T22N LoF + RILP (Amber, +1.42 Å** Distortion)",
            "btn_title": "1YHN Human RAB7A–RILP Effector Complex: WT vs. T22N LoF",
            "btn_sub": "n=3 All-Atom MD • T22N distorts N22–Q67 catalytic cleft +1.42 Å (p=0.0023**, g=+4.50) & shifts F70–RILP K265 interface −1.61 Å",
            "hotA": ["A:22", "A:67", "A:70", "B:265"], "hotB": ["A:22", "A:67", "A:70", "B:265"],
            "latch": ["A:22", "A:67", "A:67", "Nucleotide Pocket 22–67"],
            "labels": [["T22 / N22", "A:22", True], ["Gln67", "A:67", False], ["Phe70 (Interswitch)", "A:70", False], ["RILP Lys265", "B:265", False]],
            "hud_note": "Orthogonal failure mode to ΔC5orf51: GDP-locked T22N widens 22–67 (+1.42 Å**) while tilting the RILP coiled-coil effector arm.",
        },
    ]
    slug = "study22_rab7a_c5orf51_endosomal_r01"
    app_name = "rab7a_9x2l_1yhn_allatom_4d_studio.html"
    write_4d_studio_html(
        STUDIES / slug / "apps" / app_name,
        "Study 22 · Sim_P24", slug, "rab7a_c5orf51_endosomal_r01_cockpit.html",
        "4D Explicit-Water All-Atom MD Studio — 9X2L C5orf51–RAB7A & 1YHN RAB7A–RILP",
        "Voronoi-Unwrapped & Kabsch-Aligned 0–15 ns Cα Trajectories (Amber14/TIP3P-FB, 150 mM KCl PME, Zero PBC Tears)",
        "R01 Aim 2 Atomic Proof: C5orf51 Switch-I Clamp",
        "Superposed strictly on the RAB7A β-sheet core so C5orf51 (Teal, Chain B) physically clamps Switch-I (30–44) while ΔC5orf51 (Rose) explodes 2.21× (p=0.0015**).",
        scenes,
        {"x2l_int": w_9x_int, "x2l_del": w_9x_del, "yhn_wt": w_1y_wt, "yhn_t22n": w_1y_t22n},
    )

    vid_name = "02_AllAtom_9X2L_SwitchI_and_1YHN_T22N_3D_Trajectory_1080p.mp4"
    d_9x_i = pair_dist_series(f_9x_int, tr_9x_int["ch"], tr_9x_int["res"], ("A", 22), ("A", 67))
    d_9x_d = pair_dist_series(f_9x_del, tr_9x_del["ch"], tr_9x_del["res"], ("A", 22), ("A", 67))
    d_1y_w = pair_dist_series(f_1y_wt, tr_1y_wt["ch"], tr_1y_wt["res"], ("A", 22), ("A", 67))
    d_1y_m = pair_dist_series(f_1y_t22n, tr_1y_t22n["ch"], tr_1y_t22n["res"], ("A", 22), ("A", 67))

    render_split_3d_movie(
        STUDIES / slug / "videos" / vid_name,
        "Study 22 (Sim_P24) · 3D All-Atom RAB7A–C5orf51 (9X2L) & RAB7A–RILP (1YHN) MD",
        {
            "xyz_A": f_9x_int, "res_A": tr_9x_int["res"], "ch_A": tr_9x_int["ch"],
            "xyz_B": f_9x_del, "res_B": tr_9x_del["res"], "ch_B": tr_9x_del["ch"],
            "colA": "#38bdf8", "colA_chB": "#14b8a6", "colB": "#fb7185",
            "hot_A": {("A", r) for r in range(30, 45)}, "hot_B": {("A", r) for r in range(30, 45)},
            "annotations": [("Switch-I (2.21×**)", ("A", 36), True, "#fb7185"), ("C5orf51", ("B", 120), False, "#14b8a6")],
            "latch_pair": (("A", 22), ("A", 67)), "lim": 34.0,
            "title_3d": "9X2L 3D Structure: Intact RAB7A+C5orf51 (Sky/Teal) vs. ΔC5orf51 (Rose)",
            "badge": "Switch-I RMSF: 0.75 → 1.66 Å (p=0.0015**, g=+5.09)",
            "trace_A": d_9x_i, "trace_B": d_9x_d,
            "lbl_trace_A": "Intact RAB7A+C5orf51 (n=3: 16.88 Å)", "lbl_trace_B": "ΔC5orf51 Pocket Collapse (n=3: 14.23 Å*)",
            "ylim": (11.5, 19.5), "ylabel": "T22–Q67 Cleft (Å)",
            "title_1d": "Live 9X2L Catalytic Pocket Distance T22–Q67 (0–15 ns)",
        },
        {
            "xyz_A": f_1y_wt, "res_A": tr_1y_wt["res"], "ch_A": tr_1y_wt["ch"],
            "xyz_B": f_1y_t22n, "res_B": tr_1y_t22n["res"], "ch_B": tr_1y_t22n["ch"],
            "colA": "#10b981", "colA_chB": "#38bdf8", "colB": "#f59e0b",
            "hot_A": {("A", 22), ("A", 67), ("A", 70), ("B", 265)}, "hot_B": {("A", 22), ("A", 67), ("A", 70), ("B", 265)},
            "annotations": [("T22N (+1.42 Å**)", ("A", 22), True, "#f59e0b"), ("RILP Coiled-Coil", ("B", 265), False, "#38bdf8")],
            "latch_pair": (("A", 22), ("A", 67)), "lim": 34.0,
            "title_3d": "1YHN 3D Structure: RAB7A WT+RILP (Emerald/Sky) vs. T22N LoF (Amber)",
            "badge": "T22N Cleft Distortion: +1.42 Å (p=0.0023**, g=+4.50)",
            "trace_A": d_1y_w, "trace_B": d_1y_m,
            "lbl_trace_A": "1YHN WT T22–Q67 (n=3: 13.56 Å)", "lbl_trace_B": "1YHN T22N N22–Q67 (n=3: 14.98 Å**)",
            "ylim": (11.5, 17.5), "ylabel": "22–67 Cleft (Å)",
            "title_1d": "Live 1YHN Nucleotide Pocket Distortion T22/N22–Q67 (0–15 ns)",
        },
    )
    register_in_study_json(
        slug,
        (app_name, "Interactive 4D WebGL 3Dmol.js all-atom trajectory studio (0–15 ns) superposing 9X2L Intact C5orf51+RAB7A vs. ΔC5orf51 (2.21× Switch-I explosion, p=0.0015**) and 1YHN RAB7A–RILP WT vs. T22N (+1.42 Å** pocket distortion)."),
        (vid_name, "Split-screen 1080p 3D molecular trajectory cinema rendering Voronoi-unwrapped 9X2L C5orf51–RAB7A Switch-I clamping and 1YHN RAB7A–RILP T22N effector mechanics synchronized with live 15 ns pocket telemetry."),
    )


def build_study23_p25() -> None:
    print("=== Study 23 (Sim_P25: CACHD1 x CaV3.2 9AYG & 9EQ6) ===")
    rdir = ZMATT / "Sim_P25_CACHD1_CaV3_IHKA_Epilepsy_Atlas/results"
    tr_ay_wt = unwrap_voronoi_trajectory(rdir / "P25B_07_9AYG_CaV32_DIII_WT_rep1/ca_trajectory.npz")
    tr_ay_mv = unwrap_voronoi_trajectory(rdir / "P25B_10_9AYG_CaV32_DIII_M1549V_GoF_rep1/ca_trajectory.npz")
    tr_eq_bd = unwrap_voronoi_trajectory(rdir / "P25B_01_9EQ6_CACHD1_FZD5_Bound_rep1/ca_trajectory.npz")
    tr_eq_ap = unwrap_voronoi_trajectory(rdir / "P25B_04_9EQ6_CACHD1_Apo_rep1/ca_trajectory.npz")

    w_ay_wt, w_ay_mv, f_ay_wt, f_ay_mv = align_pair_trajectories(tr_ay_wt, tr_ay_mv, exclude_res_A=set(range(1530, 1565)))
    w_eq_bd, w_eq_ap, f_eq_bd, f_eq_ap = align_pair_trajectories(tr_eq_bd, tr_eq_ap)
    print(f"  Max contiguous C-alpha bond: 9AYG={w_ay_wt['max_bond_A']}/{w_ay_mv['max_bond_A']} A, 9EQ6={w_eq_bd['max_bond_A']}/{w_eq_ap['max_bond_A']} A")

    s6_hot = [f"A:{r}" for r in range(1535, 1558)]
    scenes = [
        {
            "id": "s_9ayg",
            "keyA": "ayg_wt", "keyB": "ayg_mv",
            "colA": "#38bdf8", "colB": "#fb7185",
            "lblA": "9AYG CaV3.2 DIII WT (Sky — Mobile S6 Gate, 9.21 Å)",
            "lblB": "CaV3.2 M1549V GoF Mutant (Rose — Hydrophobic S6 Gate Lock, 5.30 Å**)",
            "btn_title": "9AYG Human CaV3.2 DIII Pore & VSD: WT vs. M1549V GoF",
            "btn_sub": "n=3 All-Atom MD • M1549V hydrophobically locks DIII-S6 (−3.91 Å global RMSD, p=0.0048**, g=−3.71; DIII-S6 p_W=0.033*)",
            "hotA": s6_hot, "hotB": s6_hot,
            "latch": ["A:1460", "A:1549", "A:1549", "S4-S5 (1460) to S6 M1549V"],
            "labels": [["M1549V GoF (DIII-S6)", "A:1549", True], ["S4-S5 Linker (1460)", "A:1460", False], ["DIII-S5 (1495)", "A:1495", False]],
            "hud_note": "Aligned on S1–S4 scaffold: WT DIII-S6 (Sky) breathes openly whereas M1549V (Rose/Yellow) clamps DIII-S6 + S4–S5, slowing T-type inactivation.",
        },
        {
            "id": "s_9eq6",
            "keyA": "eq6_bnd", "keyB": "eq6_apo",
            "colA": "#38bdf8", "colA_chB": "#14b8a6", "colB": "#a78bfa",
            "lblA": "9EQ6 Voronoi-Unwrapped CACHD1 (Sky) + FZD5 CRD (Teal)",
            "lblB": "9EQ6 Apo CACHD1 ECD (Violet — Rigid Pre-Organized Dock, p=0.87 NS)",
            "btn_title": "9EQ6 Human CACHD1–FZD5 Complex: Exact 27-Image Voronoi Audit",
            "btn_sub": "n=3 All-Atom MD • Exact triclinic Voronoi reconstruction proves 31.4 ± 5.4 persistent A–B contacts (Latch 2 = 19.29 Å, zero dissociation!)",
            "hotA": ["A:812", "A:905", "B:68", "B:122"], "hotB": ["A:812", "A:905"],
            "latch": ["A:812", "B:122", "A:905", "CACHD1–FZD5 Interface"],
            "labels": [["CACHD1 Cache-ECD", "A:812", False], ["FZD5 CRD (31.4 Contacts)", "B:122", False], ["Apo CACHD1", "A:950", True]],
            "hud_note": "Proves runner's 83.6 Å metric was a dodecahedral fractional-rounding wrap artifact: CACHD1 (Sky) & FZD5 (Teal) remain tightly bound across all 15 ns.",
        },
    ]
    slug = "study23_cachd1_cav3_ihka_epilepsy"
    app_name = "cachd1_9ayg_9eq6_allatom_4d_studio.html"
    write_4d_studio_html(
        STUDIES / slug / "apps" / app_name,
        "Study 23 · Sim_P25", slug, "cachd1_cav3_ihka_epilepsy_cockpit.html",
        "4D Explicit-Water All-Atom MD Studio — 9AYG CaV3.2 M1549V & 9EQ6 CACHD1–FZD5",
        "27-Image Triclinic Voronoi-Unwrapped & Kabsch-Aligned 0–15 ns Cα Trajectories (Zero PBC Tears)",
        "5R01NS120702 Structural Proof & Voronoi Audit",
        "Visualizes M1549V DIII-S6 hydrophobic gate locking (−3.91 Å**, g=−3.71) alongside the exact 27-image Voronoi-reconstructed 9EQ6 CACHD1–FZD5 complex.",
        scenes,
        {"ayg_wt": w_ay_wt, "ayg_mv": w_ay_mv, "eq6_bnd": w_eq_bd, "eq6_apo": w_eq_ap},
    )

    vid_name = "02_AllAtom_9AYG_M1549V_GateLock_and_9EQ6_CACHD1_3D_1080p.mp4"
    rmsd_wt = [round(float(np.sqrt(np.mean(np.sum((f_ay_wt[t] - f_ay_wt[0]) ** 2, axis=1)))), 2) for t in range(151)]
    rmsd_mv = [round(float(np.sqrt(np.mean(np.sum((f_ay_mv[t] - f_ay_mv[0]) ** 2, axis=1)))), 2) for t in range(151)]
    d_eq_b = pair_dist_series(f_eq_bd, tr_eq_bd["ch"], tr_eq_bd["res"], ("A", 812), ("B", 122))
    rmsd_ap = [round(float(np.sqrt(np.mean(np.sum((f_eq_ap[t] - f_eq_ap[0]) ** 2, axis=1)))), 2) for t in range(151)]

    render_split_3d_movie(
        STUDIES / slug / "videos" / vid_name,
        "Study 23 (Sim_P25) · 3D All-Atom CaV3.2 M1549V (9AYG) & CACHD1–FZD5 (9EQ6) MD",
        {
            "xyz_A": f_ay_wt, "res_A": tr_ay_wt["res"], "ch_A": tr_ay_wt["ch"],
            "xyz_B": f_ay_mv, "res_B": tr_ay_mv["res"], "ch_B": tr_ay_mv["ch"],
            "colA": "#38bdf8", "colB": "#fb7185",
            "hot_A": {("A", r) for r in range(1538, 1556)}, "hot_B": {("A", r) for r in range(1538, 1556)},
            "annotations": [("M1549V Gate Lock", ("A", 1549), True, "#fb7185"), ("S4-S5 Linker", ("A", 1460), False, "#38bdf8")],
            "latch_pair": (("A", 1460), ("A", 1549)), "lim": 35.0,
            "title_3d": "9AYG 3D Structure: CaV3.2 DIII WT (Sky) vs. M1549V GoF (Rose)",
            "badge": "M1549V Locking: −3.91 Å RMSD (p=0.0048**, g=−3.71)",
            "trace_A": rmsd_wt, "trace_B": rmsd_mv,
            "lbl_trace_A": "CaV3.2 WT RMSD (n=3: 9.21 Å)", "lbl_trace_B": "M1549V GoF RMSD (n=3: 5.30 Å**)",
            "ylim": (0.0, 12.5), "ylabel": "Backbone RMSD (Å)",
            "title_1d": "Live 9AYG CaV3.2 DIII Conformational Drift (0–15 ns)",
        },
        {
            "xyz_A": f_eq_bd, "res_A": tr_eq_bd["res"], "ch_A": tr_eq_bd["ch"],
            "xyz_B": f_eq_ap, "res_B": tr_eq_ap["res"], "ch_B": tr_eq_ap["ch"],
            "colA": "#38bdf8", "colA_chB": "#14b8a6", "colB": "#a78bfa",
            "hot_A": {("A", 812), ("B", 122), ("B", 68)}, "hot_B": {("A", 812)},
            "annotations": [("FZD5 CRD (Teal)", ("B", 122), False, "#14b8a6"), ("CACHD1 ECD", ("A", 812), False, "#38bdf8")],
            "latch_pair": (("A", 812), ("B", 122)), "lim": 42.0,
            "title_3d": "9EQ6 3D Structure: Voronoi CACHD1+FZD5 (Sky/Teal) vs. Apo (Violet)",
            "badge": "27-Image Voronoi: 31.4 Contacts · Rigid Dock (p=0.87 NS)",
            "trace_A": d_eq_b, "trace_B": rmsd_ap,
            "lbl_trace_A": "CACHD1–FZD5 Span (Å, Stable!)", "lbl_trace_B": "Apo CACHD1 RMSD (3.57 Å)",
            "ylim": (0.0, 34.0), "ylabel": "Distance / RMSD (Å)",
            "title_1d": "Live 9EQ6 Voronoi-Unwrapped Interface Stability (0–15 ns)",
        },
    )
    register_in_study_json(
        slug,
        (app_name, "Interactive 4D WebGL 3Dmol.js all-atom trajectory studio (0–15 ns) displaying 9AYG CaV3.2 DIII M1549V GoF gate locking (−3.91 Å**, p=0.0048**) and the exact 27-image Voronoi-reconstructed 9EQ6 CACHD1–FZD5 complex (31.4 persistent interface contacts)."),
        (vid_name, "Split-screen 1080p 3D molecular trajectory cinema showing live 9AYG CaV3.2 M1549V DIII-S6 gate rigidification and Voronoi-unwrapped 9EQ6 CACHD1–FZD5 complex dynamics across 0–15 ns."),
    )


def build_study24_p26() -> None:
    print("=== Study 24 (Sim_P26: TLR4 Myddosome 2Z5V & 2Y92) ===")
    rdir = ZMATT / "Sim_P26_TLR4_Myddosome_PIP2_Sepsis_Atlas/results"
    tr_z5_wt = unwrap_voronoi_trajectory(rdir / "P26B_01_2Z5V_MYD88_TIR_WT_rep1/ca_trajectory.npz")
    tr_z5_lp = unwrap_voronoi_trajectory(rdir / "P26B_04_2Z5V_MYD88_TIR_L265P_rep1/ca_trajectory.npz")
    tr_y9_wt = unwrap_voronoi_trajectory(rdir / "P26B_07_2Y92_TIRAP_TIR_WT_rep1/ca_trajectory.npz")
    tr_y9_sl = unwrap_voronoi_trajectory(rdir / "P26B_10_2Y92_TIRAP_TIR_S180L_rep1/ca_trajectory.npz")

    w_z5_wt, w_z5_lp, f_z5_wt, f_z5_lp = align_pair_trajectories(tr_z5_wt, tr_z5_lp)
    w_y9_wt, w_y9_sl, f_y9_wt, f_y9_sl = align_pair_trajectories(tr_y9_wt, tr_y9_sl)
    print(f"  Max contiguous C-alpha bond: 2Z5V={w_z5_wt['max_bond_A']}/{w_z5_lp['max_bond_A']} A, 2Y92={w_y9_wt['max_bond_A']}/{w_y9_sl['max_bond_A']} A")

    cd_hot = [f"A:{r}" for r in range(78, 98)] + ["A:105", "A:36", "A:130"]
    sl_hot = ["A:180", "A:204", "A:110"]
    scenes = [
        {
            "id": "s_2z5v",
            "keyA": "z5v_wt", "keyB": "z5v_lp",
            "colA": "#38bdf8", "colB": "#fb7185",
            "lblA": "2Z5V MYD88 TIR WT (Sky — Latch 2 = 18.93 Å)",
            "lblB": "Waldenström MYD88 L265P [PDB 105] (Rose — CD-Loop −21.8%*, Latch 2 = 19.87 Å)",
            "btn_title": "2Z5V Human MYD88 TIR: WT vs. Oncogenic L265P Pre-Organization",
            "btn_sub": "n=3 All-Atom MD • L265P rigidifies BCD CD-loop (−21.8%*, p=0.011*) & AA-loop (−23.8%**, p=0.005**) while expanding Latch 2 +0.95 Å",
            "hotA": cd_hot, "hotB": cd_hot,
            "latch": ["A:105", "A:130", "A:130", "Latch 2 (L265P [105] – T290 [130])"],
            "labels": [["L265P (PDB 105)", "A:105", True], ["BCD CD-Loop (88)", "A:88", True], ["BB-Loop R196 (36)", "A:36", False], ["Thr290 (130)", "A:130", False]],
            "hud_note": "RefSeq = PDB + 160: Pro265 (PDB 105) entropically pre-organizes the Type-II/III BCD oligomerization surface without destabilizing the BB-loop.",
        },
        {
            "id": "s_2y92",
            "keyA": "y92_wt", "keyB": "y92_sl",
            "colA": "#14b8a6", "colB": "#f59e0b",
            "lblA": "2Y92 TIRAP TIR WT (Teal — RMSD 2.19 Å, S180–DD204 = 7.82 Å)",
            "lblB": "Sepsis-Protective TIRAP S180L (Amber — RMSD 1.79 Å, DD-Rim +0.54 Å*)",
            "btn_title": "2Y92 Human TIRAP TIR: WT vs. Sepsis-Protective S180L",
            "btn_sub": "n=3 All-Atom MD • S180L cinches AB-loop (−2.01 Å*, p=0.017*), pushes DD-loop rim +0.54 Å* (p=0.024*), and dampens MYD88 recruitment",
            "hotA": sl_hot, "hotB": sl_hot,
            "latch": ["A:180", "A:110", "A:110", "S180L – AB-Loop (110) Cinch"],
            "labels": [["S180L Polymorphism", "A:180", True], ["DD-Loop Rim (204)", "A:204", True], ["AB-Loop (110)", "A:110", False]],
            "hud_note": "Mal/TIRAP S180L hydrophobically stabilizes the TIR core across 3/3 replicates while subtly reshaping the DD-rim where MYD88 docks.",
        },
    ]
    slug = "study24_tlr4_myddosome_pip2_sepsis"
    app_name = "myddosome_2z5v_2y92_allatom_4d_studio.html"
    write_4d_studio_html(
        STUDIES / slug / "apps" / app_name,
        "Study 24 · Sim_P26", slug, "tlr4_myddosome_pip2_sepsis_cockpit.html",
        "4D Explicit-Water All-Atom MD Studio — 2Z5V MYD88 L265P & 2Y92 TIRAP S180L",
        "Kabsch-Aligned 0–15 ns Unwrapped TIR Domain Trajectories (Amber14/TIP3P-FB, 150 mM KCl PME, Ultra-Tight 1.6–2.9 Å RMSD)",
        "Kagan Myddosome Atomic TIR Allostery",
        "Contrasts oncogenic MYD88 L265P entropic pre-organization (CD-loop −21.8%*, Latch 2 +0.95 Å) against sepsis-protective TIRAP S180L DD-rim remodeling (+0.54 Å*).",
        scenes,
        {"z5v_wt": w_z5_wt, "z5v_lp": w_z5_lp, "y92_wt": w_y9_wt, "y92_sl": w_y9_sl},
    )

    vid_name = "02_AllAtom_2Z5V_L265P_and_2Y92_S180L_TIR_3D_1080p.mp4"
    d_z5_w = pair_dist_series(f_z5_wt, tr_z5_wt["ch"], tr_z5_wt["res"], ("A", 105), ("A", 130))
    d_z5_l = pair_dist_series(f_z5_lp, tr_z5_lp["ch"], tr_z5_lp["res"], ("A", 105), ("A", 130))
    d_y9_w = pair_dist_series(f_y9_wt, tr_y9_wt["ch"], tr_y9_wt["res"], ("A", 180), ("A", 110))
    d_y9_s = pair_dist_series(f_y9_sl, tr_y9_sl["ch"], tr_y9_sl["res"], ("A", 180), ("A", 110))

    render_split_3d_movie(
        STUDIES / slug / "videos" / vid_name,
        "Study 24 (Sim_P26) · 3D All-Atom MYD88 L265P (2Z5V) & TIRAP S180L (2Y92) TIR MD",
        {
            "xyz_A": f_z5_wt, "res_A": tr_z5_wt["res"], "ch_A": tr_z5_wt["ch"],
            "xyz_B": f_z5_lp, "res_B": tr_z5_lp["res"], "ch_B": tr_z5_lp["ch"],
            "colA": "#38bdf8", "colB": "#fb7185",
            "hot_A": {("A", r) for r in range(78, 98)} | {("A", 105)},
            "hot_B": {("A", r) for r in range(78, 98)} | {("A", 105)},
            "annotations": [("L265P [105]", ("A", 105), True, "#fb7185"), ("CD-Loop (−21.8%*)", ("A", 88), True, "#fde047")],
            "latch_pair": (("A", 105), ("A", 130)), "lim": 24.0,
            "title_3d": "2Z5V 3D Structure: MYD88 TIR WT (Sky) vs. L265P (Rose)",
            "badge": "CD-Loop −21.8%* · AA-Loop −23.8%** · Latch 2 +0.95 Å",
            "trace_A": d_z5_w, "trace_B": d_z5_l,
            "lbl_trace_A": "WT Latch 2 (n=3: 18.93 Å)", "lbl_trace_B": "L265P Latch 2 (n=3: 19.87 Å)",
            "ylim": (16.5, 22.0), "ylabel": "L105–T130 (Å)",
            "title_1d": "Live 2Z5V Latch 2 Allosteric Opening (0–15 ns)",
        },
        {
            "xyz_A": f_y9_wt, "res_A": tr_y9_wt["res"], "ch_A": tr_y9_wt["ch"],
            "xyz_B": f_y9_sl, "res_B": tr_y9_sl["res"], "ch_B": tr_y9_sl["ch"],
            "colA": "#14b8a6", "colB": "#f59e0b",
            "hot_A": {("A", 180), ("A", 204), ("A", 110)}, "hot_B": {("A", 180), ("A", 204), ("A", 110)},
            "annotations": [("S180L", ("A", 180), True, "#f59e0b"), ("DD-Rim (+0.54 Å*)", ("A", 204), True, "#38bdf8")],
            "latch_pair": (("A", 180), ("A", 110)), "lim": 24.0,
            "title_3d": "2Y92 3D Structure: TIRAP TIR WT (Teal) vs. S180L (Amber)",
            "badge": "AB-Loop −2.01 Å* (p=0.017*) · DD-Rim +0.54 Å* (p=0.024*)",
            "trace_A": d_y9_w, "trace_B": d_y9_s,
            "lbl_trace_A": "WT S180–AB110 (n=3: 22.63 Å)", "lbl_trace_B": "S180L L180–AB110 (n=3: 20.62 Å*)",
            "ylim": (17.5, 25.5), "ylabel": "180–110 Span (Å)",
            "title_1d": "Live 2Y92 S180L Hydrophobic AB-Loop Cinch (0–15 ns)",
        },
    )
    register_in_study_json(
        slug,
        (app_name, "Interactive 4D WebGL 3Dmol.js all-atom trajectory studio (0–15 ns) comparing 2Z5V MYD88 TIR WT vs. oncogenic L265P (CD-loop −21.8%*, Latch 2 +0.95 Å) and 2Y92 TIRAP TIR WT vs. sepsis-protective S180L (DD-rim +0.54 Å*, AB-loop −2.01 Å*)."),
        (vid_name, "Split-screen 1080p 3D molecular trajectory cinema rendering explicit-water 2Z5V MYD88 L265P allosteric TIR pre-organization and 2Y92 TIRAP S180L stabilization across 0–15 ns."),
    )


def build_tier2_backfill_studios() -> None:
    """Backfill interactive 4D WebGL 3Dmol.js Trajectory Studios for Studies 11, 12, 14, and 15."""
    # --- Study 11 (Sim_P14: 4GQ6 Menin M327I/G331R & 2VXD NPM1c+) ---
    print("=== Backfill Study 11 (Sim_P14: 4GQ6 Menin & 2VXD NPM1) ===")
    r14 = ZMATT / "Sim_P14_NPM1c_AML_CBody_and_Oncology_DrugSponge/results"
    gq_wt = unwrap_voronoi_trajectory(r14 / "P14B_07_4GQ6_Menin_MLL1_WT_rep1/ca_trajectory.npz")
    gq_m3 = unwrap_voronoi_trajectory(r14 / "P14B_09_4GQ6_Menin_MLL1_M327I_RevRes_rep1/ca_trajectory.npz")
    gq_g3 = unwrap_voronoi_trajectory(r14 / "P14B_11_4GQ6_Menin_MLL1_G331R_RevRes_rep1/ca_trajectory.npz")
    vx_wt = unwrap_voronoi_trajectory(r14 / "P14B_01_2VXD_NPM1_WT_rep1/ca_trajectory.npz")
    vx_mu = unwrap_voronoi_trajectory(r14 / "P14B_04_2VXD_NPM1_W288C_W290A_rep1/ca_trajectory.npz")
    w_gqw, w_gqm, _, _ = align_pair_trajectories(gq_wt, gq_m3)
    _, w_gqg, _, _ = align_pair_trajectories(gq_wt, gq_g3)
    w_vxw, w_vxm, _, _ = align_pair_trajectories(vx_wt, vx_mu)
    write_4d_studio_html(
        STUDIES / "study11_npm1c_aml_cbody/apps/npm1c_2vxd_4gq6_allatom_4d_studio.html",
        "Study 11 · Sim_P14", "study11_npm1c_aml_cbody", "npm1c_cbody_drugsponge_cockpit.html",
        "4D Explicit-Water All-Atom MD Studio — 4GQ6 Menin–MLL1 Resistance & 2VXD NPM1c+",
        "Voronoi-Unwrapped & Kabsch-Aligned 0–15 ns Trajectories (Amber14/TIP3P-FB, 150 mM KCl PME)",
        "AML Menin Pocket & NPM1c+ Unfolding",
        "Shows acquired Revumenib-resistance mutations M327I (+28.9%*) and G331R (+41.7%**) breathing inside 4GQ6 Menin alongside 2VXD NPM1 C-terminal 3-helix bundle destabilization.",
        [
            {"id": "g_m327i", "keyA": "gq_wt", "keyB": "gq_m3", "colA": "#38bdf8", "colA_chB": "#10b981", "colB": "#fb7185",
             "lblA": "4GQ6 Menin WT (Sky) + MLL1 Peptide (Emerald)", "lblB": "Menin M327I Revumenib-Resistant (Rose, +28.9%* Pocket)",
             "btn_title": "4GQ6 Menin–MLL1 Complex: WT vs. M327I Revumenib Resistance", "btn_sub": "M327I crowds the central Revumenib cleft (+28.9%*, p=0.029) while preserving MLL1 peptide (Chain B) binding",
             "hotA": ["A:327", "A:331", "B:8", "B:10"], "hotB": ["A:327", "A:331", "B:8", "B:10"],
             "latch": ["A:327", "B:10", "B:10", "Menin 327 – MLL1 Cleft"],
             "labels": [["M327I Pocket", "A:327", True], ["MLL1 Peptide", "B:10", False]],
             "hud_note": "Clinical AML resistance paradox: M327I sterically clashes with Revumenib while sparing MLL1 oncogenic cofactor docking."},
            {"id": "g_g331r", "keyA": "gq_wt", "keyB": "gq_g3", "colA": "#38bdf8", "colA_chB": "#10b981", "colB": "#f59e0b",
             "lblA": "4GQ6 Menin WT (Sky) + MLL1", "lblB": "Menin G331R Revumenib-Resistant (Amber, +41.7%**)",
             "btn_title": "4GQ6 Menin–MLL1 Complex: WT vs. G331R Electrostatic Clash", "btn_sub": "G331R injects a bulky +1e guanidinium across the Revumenib pocket (+41.7%**, p=0.0034)",
             "hotA": ["A:331", "B:10"], "hotB": ["A:331", "B:10"],
             "latch": ["A:331", "B:10", "B:10", "Menin 331 – MLL1 Cleft"],
             "labels": [["G331R (+1e)", "A:331", True], ["MLL1 Peptide", "B:10", False]],
             "hud_note": "Arg331 projects directly into the cationic Revumenib binding tunnel without ejecting MLL1."},
            {"id": "v_npm1", "keyA": "vx_wt", "keyB": "vx_mu", "colA": "#10b981", "colB": "#fb7185",
             "lblA": "2VXD NPM1 C-Term 3-Helix Bundle WT (Emerald)", "lblB": "NPM1c+ W288C/W290A Hydrophobic Core Loss (Rose)",
             "btn_title": "2VXD NPM1 C-Terminal Domain: WT vs. W288C/W290A Unfolding", "btn_sub": "Loss of Trp288/Trp290 aromatic lock frays Helix-3, exposing the NES and igniting 1,091× C-body condensation",
             "hotA": ["A:44", "A:46", "A:18"], "hotB": ["A:44", "A:46", "A:18"],
             "latch": ["A:18", "A:46", "A:46", "H1–H3 Trp Core Span"],
             "labels": [["W288/W290 Lock (H3)", "A:46", True], ["Helix-1 Core", "A:18", False]],
             "hud_note": "Disrupting the Trp288/Trp290 hydrophobic core melts the folded 3-helix bundle into an unfolded −97.5e C-body scaffold."},
        ],
        {"gq_wt": w_gqw, "gq_m3": w_gqm, "gq_g3": w_gqg, "vx_wt": w_vxw, "vx_mu": w_vxm},
    )
    register_in_study_json("study11_npm1c_aml_cbody", ("npm1c_2vxd_4gq6_allatom_4d_studio.html", "Interactive 4D WebGL 3Dmol.js all-atom trajectory studio (0–15 ns) of 4GQ6 Menin–MLL1 Revumenib-resistance mutants (M327I, G331R) and 2VXD NPM1c+ W288C/W290A 3-helix bundle destabilization."), None)

    # --- Study 12 (Sim_P15: 4WB5 vs 4WB7 FLC Oncofusion & 4MX3 PRKAR1A Carney R335C) ---
    print("=== Backfill Study 12 (Sim_P15: 4WB7 FLC & 4MX3 PRKAR1A) ===")
    r15 = ZMATT / "Sim_P15_PRKAR1A_PKA_and_AR_PolyQ_Clinical_Atlas/results"
    wb5 = unwrap_voronoi_trajectory(r15 / "P15B_07_4WB5_PKACa_WT_rep1/ca_trajectory.npz")
    wb7 = unwrap_voronoi_trajectory(r15 / "P15B_10_4WB7_DNAJB1_PRKACA_FLC_rep1/ca_trajectory.npz")
    mx_w = unwrap_voronoi_trajectory(r15 / "P15B_01_4MX3_PRKAR1A_WT_rep1/ca_trajectory.npz")
    mx_m = unwrap_voronoi_trajectory(r15 / "P15B_04_4MX3_PRKAR1A_Carney_R335C_rep1/ca_trajectory.npz")
    w_b5, w_b7, _, _ = align_pair_trajectories(wb5, wb7, alt_res_offset=55)
    w_mxw, w_mxm, _, _ = align_pair_trajectories(mx_w, mx_m)
    write_4d_studio_html(
        STUDIES / "study12_prkar1a_flc_ar_polyq/apps/prkar1a_flc_4mx3_4wb7_allatom_4d_studio.html",
        "Study 12 · Sim_P15", "study12_prkar1a_flc_ar_polyq", "dual_pole_camp_ar_polyq_cockpit.html",
        "4D Explicit-Water All-Atom MD Studio — 4WB7 DNAJB1–PRKACA FLC & 4MX3 PRKAR1A",
        "Catalytic-Core Kabsch-Aligned 0–15 ns Trajectories (Amber14/TIP3P-FB, 150 mM KCl PME)",
        "FLC J-Domain Propeller & Carney R335C Allostery",
        "Superposing 4WB7 onto 4WB5's catalytic kinase core (+55 residue alignment) reveals the invariant ATP cleft (p=0.960 NS) vs. the 2.59× hyper-mobile DNAJB1 J-domain propeller (res 1–68, p=7e-5***).",
        [
            {"id": "flc_4wb7", "keyA": "wb5", "keyB": "wb7", "colA": "#38bdf8", "colB": "#fb7185",
             "lblA": "4WB5 WT PKA-Cα Catalytic Core (Sky)", "lblB": "4WB7 DNAJB1–PRKACA FLC Oncofusion (Rose, Yellow = J-Domain 1–68)",
             "btn_title": "4WB5 WT PKA-Cα vs. 4WB7 DNAJB1–PRKACA FLC Oncofusion", "btn_sub": "2.59× hyper-mobile N-terminal J-domain propeller (1–68, p=7e-5***) attached to an invariant ATP catalytic core (p=0.960)",
             "hotA": ["A:85"], "hotB": [f"A:{r}" for r in range(1, 69)],
             "labels": [["J-Domain Propeller (1–68)", "A:24", True], ["Invariant ATP Core", "A:140", True]],
             "hud_note": "Explains why orthosteric ATP-cleft kinase inhibitors lack therapeutic window in FLC: selectivity lives on the J-domain allosteric hinge!"},
            {"id": "carney_4mx3", "keyA": "mx_w", "keyB": "mx_m", "colA": "#10b981", "colB": "#f59e0b",
             "lblA": "4MX3 PRKAR1A CNB-A/B WT (Emerald)", "lblB": "Carney Complex p.R335C (Amber, +27.6%* CNB-B Mobility)",
             "btn_title": "4MX3 PRKAR1A Regulatory Subunit: WT vs. Carney p.R335C", "btn_sub": "R335C destabilizes the CNB-B cAMP-binding domain (+27.6%*, p=0.0108), unleashing basal PKA holoenzyme activity",
             "hotA": ["A:335", "A:209"], "hotB": ["A:335", "A:209"],
             "latch": ["A:209", "A:335", "A:335", "CNB-A (209) – CNB-B R335C"],
             "labels": [["Carney R335C (CNB-B)", "A:335", True], ["CNB-A PBC (209)", "A:209", False]],
             "hud_note": "Arg335 anchors the CNB-B αB/αC hinge; R335C uncouples cAMP cooperative gating."},
        ],
        {"wb5": w_b5, "wb7": w_b7, "mx_w": w_mxw, "mx_m": w_mxm},
    )
    register_in_study_json("study12_prkar1a_flc_ar_polyq", ("prkar1a_flc_4mx3_4wb7_allatom_4d_studio.html", "Interactive 4D WebGL 3Dmol.js all-atom trajectory studio (0–15 ns) superposing 4WB5 WT PKA-Cα vs. 4WB7 DNAJB1–PRKACA FLC oncofusion (2.59× J-domain propeller) and 4MX3 PRKAR1A Carney R335C."), None)

    # --- Study 14 (Sim_P17: 4BEJ DRP1 G362D/A395D & 5V4R LARP1 DM15) ---
    print("=== Backfill Study 14 (Sim_P17: 4BEJ DRP1 & 5V4R LARP1) ===")
    r17 = ZMATT / "Sim_P17_LARP1_MATOs_and_OMM_ContactSites/results"
    dr_w = unwrap_voronoi_trajectory(r17 / "P17B_07_4BEJ_DRP1_WT_rep1/ca_trajectory.npz")
    dr_g = unwrap_voronoi_trajectory(r17 / "P17B_09_4BEJ_DRP1_G362D_Enceph_rep1/ca_trajectory.npz")
    dr_a = unwrap_voronoi_trajectory(r17 / "P17B_11_4BEJ_DRP1_A395D_Waterham_rep1/ca_trajectory.npz")
    la_w = unwrap_voronoi_trajectory(r17 / "P17B_01_5V4R_LARP1_DM15_WT_rep1/ca_trajectory.npz")
    la_m = unwrap_voronoi_trajectory(r17 / "P17B_04_5V4R_LARP1_DM15_Y883A_R847E_rep1/ca_trajectory.npz")
    w_drw, w_drg, _, _ = align_pair_trajectories(dr_w, dr_g)
    _, w_dra, _, _ = align_pair_trajectories(dr_w, dr_a)
    w_law, w_lam, _, _ = align_pair_trajectories(la_w, la_m)
    write_4d_studio_html(
        STUDIES / "study14_larp1_mato_omm/apps/larp1_drp1_5v4r_4bej_allatom_4d_studio.html",
        "Study 14 · Sim_P17", "study14_larp1_mato_omm", "larp1_omm_mato_contact_cockpit.html",
        "4D Explicit-Water All-Atom MD Studio — 4BEJ DRP1 Stalk Encephalopathies & 5V4R LARP1",
        "Voronoi-Unwrapped & Kabsch-Aligned 0–15 ns Trajectories (Amber14/TIP3P-FB, 150 mM KCl PME)",
        "DRP1 Interface-2 vs. Interface-3 Double Dissociation",
        "Resolves pediatric DRP1 encephalopathy mutations G362D (Interface-2 stalk middle) vs. lethal Waterham A395D (Interface-3 stalk tip) alongside 5V4R LARP1 DM15 5'TOP cap-binding clamp.",
        [
            {"id": "drp1_g362d", "keyA": "dr_w", "keyB": "dr_g", "colA": "#38bdf8", "colB": "#fb7185",
             "lblA": "4BEJ Human DRP1 Stalk+BSE WT (Sky)", "lblB": "Pediatric Encephalopathy DRP1 G362D (Rose — Interface-2)",
             "btn_title": "4BEJ Human DRP1 Stalk: WT vs. G362D (Interface-2)", "btn_sub": "Voronoi PBC-unwrapped MD • G362D perturbs the central Stalk Interface-2 dimerization loop",
             "hotA": ["A:362", "A:395"], "hotB": ["A:362", "A:395"],
             "latch": ["A:362", "A:685", "A:685", "Stalk G362D – BSE Hinge"],
             "labels": [["G362D (Interface-2)", "A:362", True], ["A395 Locus (Int-3)", "A:395", False]],
             "hud_note": "G362D selectively disrupts Interface-2 assembly while sparing distant Interface-3."},
            {"id": "drp1_a395d", "keyA": "dr_w", "keyB": "dr_a", "colA": "#38bdf8", "colB": "#f59e0b",
             "lblA": "4BEJ Human DRP1 Stalk+BSE WT (Sky)", "lblB": "Waterham Lethal DRP1 A395D (Amber — Interface-3)",
             "btn_title": "4BEJ Human DRP1 Stalk: WT vs. Waterham A395D (Interface-3)", "btn_sub": "A395D injects −1e at Stalk Interface-3, orthogonal to G362D Interface-2",
             "hotA": ["A:395", "A:362"], "hotB": ["A:395", "A:362"],
             "latch": ["A:395", "A:685", "A:685", "Stalk A395D – BSE Hinge"],
             "labels": [["A395D (Interface-3)", "A:395", True], ["G362 Locus (Int-2)", "A:362", False]],
             "hud_note": "Structural double-dissociation across the DRP1 fission ring stalk."},
            {"id": "larp1_5v4r", "keyA": "la_w", "keyB": "la_m", "colA": "#10b981", "colB": "#a78bfa",
             "lblA": "5V4R LARP1 DM15 Cap-Pocket WT (Emerald)", "lblB": "DM15 Y883A+R847E Cap-Kill Mutant (Violet)",
             "btn_title": "5V4R LARP1 DM15 HEAT Repeats: WT vs. Y883A+R847E", "btn_sub": "Ablating Tyr883 aromatic stack + Arg847 salt bridge opens the m7GpppC 5'TOP cap-recognition pocket",
             "hotA": ["A:847", "A:883"], "hotB": ["A:847", "A:883"],
             "latch": ["A:847", "A:883", "A:883", "R847–Y883 5'TOP Cap Clamp"],
             "labels": [["Tyr883A", "A:883", True], ["Arg847E", "A:847", True]],
             "hud_note": "Atomic basis for why 5'TOP mRNA (−30e) nucleates 2.08× LARP1 MATO condensates at OMM contact sites."},
        ],
        {"dr_w": w_drw, "dr_g": w_drg, "dr_a": w_dra, "la_w": w_law, "la_m": w_lam},
    )
    register_in_study_json("study14_larp1_mato_omm", ("larp1_drp1_5v4r_4bej_allatom_4d_studio.html", "Interactive 4D WebGL 3Dmol.js all-atom trajectory studio (0–15 ns) of Voronoi-unwrapped 4BEJ DRP1 stalk encephalopathies (G362D Interface-2 vs. A395D Interface-3) and 5V4R LARP1 DM15 cap-pocket dynamics."), None)

    # --- Study 15 (Sim_P19: 2PZE CFTR G551D & 3OTF HCN4 S672R) ---
    print("=== Backfill Study 15 (Sim_P19: 2PZE CFTR G551D & 3OTF HCN4 S672R) ===")
    r19 = ZMATT / "Sim_P19_Channelome_PhosphoCondensate_Atlas/results"
    cf_w = unwrap_voronoi_trajectory(r19 / "P19B_01_2PZE_CFTR_NBD1_WT_rep1/ca_trajectory.npz")
    cf_m = unwrap_voronoi_trajectory(r19 / "P19B_04_2PZE_CFTR_NBD1_G551D_rep1/ca_trajectory.npz")
    hc_w = unwrap_voronoi_trajectory(r19 / "P19B_07_3OTF_HCN4_CNBD_WT_rep1/ca_trajectory.npz")
    hc_m = unwrap_voronoi_trajectory(r19 / "P19B_10_3OTF_HCN4_CNBD_S672R_rep1/ca_trajectory.npz")
    w_cfw, w_cfm, _, _ = align_pair_trajectories(cf_w, cf_m)
    w_hcw, w_hcm, _, _ = align_pair_trajectories(hc_w, hc_m)
    write_4d_studio_html(
        STUDIES / "study15_channelome_phospho/apps/channelome_2pze_3otf_allatom_4d_studio.html",
        "Study 15 · Sim_P19", "study15_channelome_phospho", "channelome_pka_phospho_cockpit.html",
        "4D Explicit-Water All-Atom MD Studio — 2PZE CFTR G551D & 3OTF HCN4 S672R",
        "Kabsch-Aligned 0–15 ns Explicit-Water Trajectories (Amber14/TIP3P-FB, 150 mM KCl PME, n = 3)",
        "CFTR LSGGQ Signature Lock & HCN4 Pacemaker Pocket",
        "Visualizes CFTR Class-III gating mutation G551D locking the LSGGQ signature loop (p=0.0085**) rescued by Ivacaftor (Q=0), alongside familial bradycardia HCN4 S672R CNBD allostery.",
        [
            {"id": "cftr_2pze", "keyA": "cf_w", "keyB": "cf_m", "colA": "#38bdf8", "colB": "#fb7185",
             "lblA": "2PZE Human CFTR NBD1 WT (Sky)", "lblB": "Cystic Fibrosis CFTR p.G551D (Rose — LSGGQ Lock, p=0.0085**)",
             "btn_title": "2PZE Human CFTR NBD1: WT vs. Class-III G551D Gate Lock", "btn_sub": "n=3 All-Atom MD • G551D electrostatically traps the LSGGQ signature motif (548–555), blocking ATP-driven NBD dimerization",
             "hotA": [f"A:{r}" for r in range(548, 556)] + ["A:460"], "hotB": [f"A:{r}" for r in range(548, 556)] + ["A:460"],
             "latch": ["A:460", "A:551", "A:551", "Walker-A (460) – LSGGQ G551D"],
             "labels": [["G551D (LSGGQ)", "A:551", True], ["Walker-A P-Loop", "A:460", False]],
             "hud_note": "Neutral potentiator Ivacaftor (VX-770, Q=0) crosses the −4.85 mV PKA-9pS R-domain barrier-free (0% lysosomal sink) to unlock G551D."},
            {"id": "hcn4_3otf", "keyA": "hc_w", "keyB": "hc_m", "colA": "#10b981", "colB": "#f59e0b",
             "lblA": "3OTF Human HCN4 CNBD WT (Emerald)", "lblB": "Familial Sinus Bradycardia HCN4 p.S672R (Amber)",
             "btn_title": "3OTF Human HCN4 Pacemaker CNBD: WT vs. Bradycardia p.S672R", "btn_sub": "n=3 All-Atom MD • S672R perturbs the β-roll cAMP-binding pocket, shifting pacemaker activation negative",
             "hotA": ["A:672", "A:631"], "hotB": ["A:672", "A:631"],
             "latch": ["A:631", "A:672", "A:672", "cAMP β-Roll 631 – S672R"],
             "labels": [["S672R Bradycardia", "A:672", True], ["cAMP Pocket (631)", "A:631", False]],
             "hud_note": "Links atomic CNBD cAMP gating to SA-node HCN4 (+8.5 mV) condensate electrostatics."},
        ],
        {"cf_w": w_cfw, "cf_m": w_cfm, "hc_w": w_hcw, "hc_m": w_hcm},
    )
    register_in_study_json("study15_channelome_phospho", ("channelome_2pze_3otf_allatom_4d_studio.html", "Interactive 4D WebGL 3Dmol.js all-atom trajectory studio (0–15 ns) of 2PZE CFTR NBD1 p.G551D LSGGQ signature locking and 3OTF HCN4 pacemaker CNBD p.S672R dynamics."), None)


if __name__ == "__main__":
    build_study22_p24()
    build_study23_p25()
    build_study24_p26()
    build_tier2_backfill_studios()
    print("=== ALL 7 4D WEBGL STUDIOS + 3 3D MOLECULAR MP4 MOVIES COMPLETE ===")
