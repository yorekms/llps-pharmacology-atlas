#!/usr/bin/env python3
"""CPU-only raw data audit for Sim_P17 (all 32 jobs)."""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
from pathlib import Path
import numpy as np

ROOT = Path(r"Z:\Matt\Sim_P17_LARP1_MATOs_and_OMM_ContactSites")
RES = ROOT / "results"
MANIFEST = json.loads((ROOT / "p17_manifest.json").read_text(encoding="utf-8"))

print(f"Manifest jobs: {len(MANIFEST['jobs'])}")
print("\n=== SUITE P17A: NPZ PROFILES & SPECIES PEAK LOCATIONS ===")
for job in MANIFEST["jobs"]:
    jid = job["job_id"]
    if not jid.startswith("P17A"):
        continue
    d = RES / jid
    rs = json.loads((d / "result_summary.json").read_text(encoding="utf-8"))
    z = np.load(d / "species_z_profiles.npz")
    lz = float(z["lz_nm"])
    sp_keys = [k for k in z.files if k != "lz_nm"]
    n_fr = z[sp_keys[0]].shape[0]
    n_bins = z[sp_keys[0]].shape[1]
    z_centers = (np.arange(n_bins) + 0.5) * (lz / n_bins)

    parts = []
    for k in sp_keys:
        eq = z[k][n_fr // 2 :]
        mp = eq.mean(axis=0)
        pk_i = int(np.argmax(mp))
        mn_i = int(np.argmin(mp))
        parts.append(f"{k}(max={mp[pk_i]:.2f}@{z_centers[pk_i]:.1f}nm,min={mp[mn_i]:.2f}@{z_centers[mn_i]:.1f}nm,avg={mp.mean():.2f})")
    print(f"{jid} | status={rs.get('status')} | lz={lz:.1f} | fr={n_fr} | tether={job['params'].get('tether_2d_omm')} | geom={job['params'].get('init_geometry')}")
    for p in parts:
        print(f"    {p}")

print("\n=== SUITE P17B: CA TRAJECTORIES, BOXES & SEGMENTS ===")
for job in MANIFEST["jobs"]:
    jid = job["job_id"]
    if not jid.startswith("P17B"):
        continue
    d = RES / jid
    rs = json.loads((d / "result_summary.json").read_text(encoding="utf-8"))
    z = np.load(d / "ca_trajectory.npz")
    ca_nm = z["ca_nm"]
    box_nm = z["box_nm"]
    ca_res = z["ca_res"]
    ca_ch = z["ca_ch"]
    breaks = [0]
    for i in range(1, len(ca_res)):
        if ca_ch[i] != ca_ch[i - 1] or (int(ca_res[i]) - int(ca_res[i - 1]) > 1):
            breaks.append(i)
    breaks.append(len(ca_res))
    segs = [(int(ca_res[breaks[j]]), int(ca_res[breaks[j + 1] - 1]), breaks[j + 1] - breaks[j]) for j in range(len(breaks) - 1)]
    b0 = box_nm[0]
    off_d = float(np.max(np.abs(b0 - np.diag(np.diag(b0)))))
    print(f"{jid} | status={rs.get('status')} | frames={ca_nm.shape[0]} nCA={ca_nm.shape[1]} | keys={z.files}")
    print(f"    box0_diag={np.round(np.diag(b0), 3)} off_diag={off_d:.4f} | n_segs={len(segs)} segs={segs}")
    # Check inter-segment COM distances across trajectory vs frame 0
    if len(segs) > 1:
        seg_slices = [slice(breaks[j], breaks[j + 1]) for j in range(len(breaks) - 1)]
        c0_0 = ca_nm[0, seg_slices[0]].mean(axis=0)
        jumps = []
        for s_idx in range(1, len(seg_slices)):
            # check max frame-to-frame jump of segment COM
            coms = ca_nm[:, seg_slices[s_idx]].mean(axis=1)
            diffs = np.linalg.norm(np.diff(coms, axis=0), axis=1)
            # check raw distance to seg0 COM at frame 0 vs max across traj
            d_rel = np.linalg.norm(coms - ca_nm[:, seg_slices[0]].mean(axis=1), axis=1)
            jumps.append(f"seg{s_idx}({segs[s_idx][0]}-{segs[s_idx][1]}):max_step={diffs.max():.2f}nm,d0={d_rel[0]:.2f}nm,dmax={d_rel.max():.2f}nm")
        print("    " + " | ".join(jumps))
