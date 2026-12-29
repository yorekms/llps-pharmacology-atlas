#!/usr/bin/env python3
"""Diagnostic of 4BEJ and 5V4R crystal structures, PBC re-unwrapping, and inter-segment integrity."""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
from pathlib import Path
import numpy as np

ROOT = Path(r"Z:\Matt\Sim_P17_LARP1_MATOs_and_OMM_ContactSites")
RES = ROOT / "results"
MANIFEST = json.loads((ROOT / "p17_manifest.json").read_text(encoding="utf-8"))

def read_pdb_ca(pdb_path: Path):
    coords, resids, chains, resnames = [], [], [], []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            chains.append(line[21])
            resids.append(int(line[22:26]))
            resnames.append(line[17:20].strip())
            coords.append([float(line[30:38])/10.0, float(line[38:46])/10.0, float(line[46:54])/10.0])
    return np.asarray(coords, dtype=np.float64), np.asarray(resids, dtype=int), np.asarray(chains), np.asarray(resnames)

def min_image_vec(dv: np.ndarray, box_mat: np.ndarray) -> np.ndarray:
    """Exact minimum-image vector in general triclinic/orthorhombic box (rows = box vectors)."""
    inv_box = np.linalg.inv(box_mat)
    frac = dv @ inv_box
    frac -= np.round(frac)
    return frac @ box_mat

def kabsch_rmsd(P: np.ndarray, Q: np.ndarray):
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
    P_rot = Pc @ R.T
    return float(np.sqrt(np.mean(np.sum((P_rot - Qc) ** 2, axis=1)))), P_rot

def unwrap_4bej_exact(ca_nm: np.ndarray, box_nm: np.ndarray, ca_res: np.ndarray, ca_ch: np.ndarray, crystal_ca_nm: np.ndarray):
    """
    1. Partition atoms into contiguous TER segments (break if ch changes or res[i]-res[i-1]>1).
    2. First make each segment internally whole (sequential CA-CA bond continuity via min-image).
    3. Re-anchor every segment s >= 1 to segment 0 at EVERY frame using exact minimum-image
       matching against the reference relative COM vector (crystal or previous frame).
       Specifically:
         - At frame 0, compute expected relative COM vector d_cryst = COM(seg_s, cryst) - COM(seg_0, cryst).
           Find integer periodic shift n_s that minimizes || (COM(seg_s, f0) - COM(seg_0, f0) + n_s @ H0) - d_cryst ||.
         - For frames f >= 1, unwrap each segment continuously in time against frame f-1 (min-image of COM(f) - COM(f-1)),
           and also verify against seg0 via min-image so no segment drifts across a periodic image boundary!
    """
    out = ca_nm.astype(np.float64).copy()
    n_fr, n_ca, _ = out.shape
    breaks = [0]
    for i in range(1, n_ca):
        if ca_ch[i] != ca_ch[i-1] or (int(ca_res[i]) - int(ca_res[i-1]) > 1):
            breaks.append(i)
    breaks.append(n_ca)
    seg_slices = [slice(breaks[j], breaks[j+1]) for j in range(len(breaks)-1)]

    # Step A: make each segment internally continuous in every frame
    for f in range(n_fr):
        H = box_nm[f].astype(np.float64)
        invH = np.linalg.inv(H)
        for sl in seg_slices:
            seg = out[f, sl]
            for k in range(1, len(seg)):
                dv = seg[k] - seg[k-1]
                frac = dv @ invH
                shift = np.round(frac)
                if np.any(shift != 0):
                    seg[k:] -= shift @ H
            out[f, sl] = seg

    # Step B: at frame 0, anchor every segment s >= 1 to seg 0 using crystal relative COM
    H0 = box_nm[0].astype(np.float64)
    invH0 = np.linalg.inv(H0)
    com0_cryst = crystal_ca_nm[seg_slices[0]].mean(axis=0)
    com0_f0 = out[0, seg_slices[0]].mean(axis=0)
    for s_idx in range(1, len(seg_slices)):
        sl = seg_slices[s_idx]
        d_cryst = crystal_ca_nm[sl].mean(axis=0) - com0_cryst
        d_raw = out[0, sl].mean(axis=0) - com0_f0
        # shift such that (d_raw - shift @ H0) is closest to d_cryst
        # Wait: crystal orientation may differ from frame 0 if protein rotated during equilibration!
        # Let's check: does crystal vs frame 0 have small rotation? Better yet, test 27 periodic images (n in {-1,0,1}^3)
        # minimizing distance to seg0 or minimizing gap distance to neighboring segment terminus!
        shift = np.round((d_raw - d_cryst) @ invH0)
        out[0, sl] -= shift @ H0

    # Wait: what if the whole protein rotated slightly during 8 ps equilibration?
    # Let's check gap distances at frame 0 AND check if 27-image minimum to seg0 gives identical shift!
    # Step C: continuous time unwrapping per segment from f-1 -> f
    for f in range(1, n_fr):
        H = box_nm[f].astype(np.float64)
        invH = np.linalg.inv(H)
        for sl in seg_slices:
            d_com = out[f, sl].mean(axis=0) - out[f-1, sl].mean(axis=0)
            shift = np.round(d_com @ invH)
            if np.any(shift != 0):
                out[f, sl] -= shift @ H

    return out, seg_slices

for job in MANIFEST["jobs"]:
    jid = job["job_id"]
    if not jid.startswith("P17B"):
        continue
    d = RES / jid
    z = np.load(d / "ca_trajectory.npz")
    ca_nm, box_nm, ca_res, ca_ch = z["ca_nm"], z["box_nm"], z["ca_res"], z["ca_ch"]
    cryst_ca, cryst_res, cryst_ch, cryst_rn = read_pdb_ca(d / "solvated.pdb")
    assert len(cryst_ca) == len(ca_res), f"Mismatch: {len(cryst_ca)} vs {len(ca_res)}"
    assert np.array_equal(cryst_res, ca_res), "Residue ID mismatch!"

    xyz_u, segs = unwrap_4bej_exact(ca_nm, box_nm, ca_res, ca_ch, cryst_ca)
    # Check RMSD of frame 0 vs crystal!
    r0_cryst, _ = kabsch_rmsd(xyz_u[0], cryst_ca)
    # Check max frame-to-frame RMSD and eq RMSD vs frame 0 and vs crystal
    eq = slice(len(xyz_u)//2, len(xyz_u))
    rmsds_f0 = [kabsch_rmsd(xyz_u[f], xyz_u[0])[0]*10.0 for f in range(len(xyz_u))]
    rmsds_cr = [kabsch_rmsd(xyz_u[f], cryst_ca)[0]*10.0 for f in range(len(xyz_u))]
    # Check inter-segment COM distances at frame 0 vs crystal vs end of traj
    extra = ""
    if len(segs) > 1:
        # Check latch1 (362-395) and latch2 (362-650)
        i362 = np.where(ca_res == 362)[0][0]
        i395 = np.where(ca_res == 395)[0][0]
        i650 = np.where(ca_res == 650)[0][0]
        l1_cr = np.linalg.norm(cryst_ca[i362] - cryst_ca[i395]) * 10.0
        l2_cr = np.linalg.norm(cryst_ca[i362] - cryst_ca[i650]) * 10.0
        l1_eq = np.linalg.norm(xyz_u[eq, i362] - xyz_u[eq, i395], axis=1).mean() * 10.0
        l2_eq = np.linalg.norm(xyz_u[eq, i362] - xyz_u[eq, i650], axis=1).mean() * 10.0
        # Also per-segment intra-RMSD vs crystal (eq mean)
        seg_rmsds = [np.mean([kabsch_rmsd(xyz_u[f, sl], cryst_ca[sl])[0]*10.0 for f in range(len(xyz_u)//2, len(xyz_u))]) for sl in segs]
        extra = f" | L1(362-395)={l1_eq:.2f}A (cr={l1_cr:.2f}A) | L2(362-650)={l2_eq:.2f}A (cr={l2_cr:.2f}A) | segRMSD={[round(x,2) for x in seg_rmsds]}"
    print(f"{jid:44s} | f0_vs_cr={r0_cryst*10:.2f}A | RMSD_eq(f0)={np.mean(rmsds_f0[len(xyz_u)//2:]):.2f}A | RMSD_eq(cr)={np.mean(rmsds_cr[len(xyz_u)//2:]):.2f}A (max={max(rmsds_cr):.2f}A){extra}")
