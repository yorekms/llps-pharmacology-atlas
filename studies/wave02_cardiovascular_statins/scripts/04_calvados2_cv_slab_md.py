#!/usr/bin/env python3
"""Wave 2 / Module 2D: Exact Coarse-Grained CALVADOS-2 OpenMM Slab MD Batch
for Cardiovascular Dyads (AKAP5/PDE4D, CaV1.2/CACNA1C, RyR2) & HMGCR Statin Linker.

18-slab production matrix (10.0 ns prod + 1.0 ns equil = 198 ns total MD):
  - Suite C1 (8 slabs): AKAP5 + PDE4D cardiac dyad co-condensate (Human WT,
    AKAP5 solo, PDE4D solo, Ischemia pH 6.4, AFR R188Q, AFR E314K +2e flip,
    EAS G291R, Mouse AKAP150+PDE4D).
  - Suite C2 (5 slabs): CaV1.2 (CACNA1C) C-tail IDR (Human WT, PKA S1981 +3pS,
    AMR R1972S [cardiac R1924S], AFR G1841R [cardiac G1795R] at pH 6.4 ischemia,
    Mouse Cacna1c WT).
  - Suite C3 (5 slabs): Cardiac RyR2 PKA/CaMKII hotspot (Human WT, HF +6pS
    hyperphosphorylated, Mouse Ryr2 WT) & HMGCR statin linker (Human WT, Mouse WT).

Automatically refreshes Figure 3, MD-coupled drug partitioning, ledger.json,
and generates the Wave 2 downstream handoff kit upon completion.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import multiprocessing as mp
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd

# Reuse the verified Wave 1 exact CALVADOS-2 OpenMM engine primitives
PROG_ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations")
sys.path.insert(0, str(PROG_ROOT / "wave01_synaptic_cad_condensates" / "scripts"))
from importlib import import_module
calv_engine = import_module("04_calvados2_synaptic_slab_md")

ROOT = PROG_ROOT / "wave02_cv_arb_bb_statin"
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
OUT_DIR = RES_DIR / "calvados2_slabs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_wave2_job(job: Dict) -> Dict:
    # Redirect engine OUT_DIR cleanly inside spawned worker
    calv_engine.OUT_DIR = OUT_DIR
    return calv_engine.run_single_job(job)


def build_wave2_job_manifest(seqs: Dict[str, Dict], sim_ns: float = 10.0, equil_ns: float = 1.0, threads: int = 4) -> List[Dict]:
    def mk_homo(key: str, target_beads: int = 3200) -> List[Tuple[str, str]]:
        s = calv_engine.apply_phospho(seqs[key]["seq"], seqs[key]["phospho_0idx"])
        n_ch = max(10, int(round(target_beads / len(s))))
        return [(key, s)] * n_ch

    def mk_mix(key1: str, key2: str, target_beads: int = 3200) -> List[Tuple[str, str]]:
        s1 = calv_engine.apply_phospho(seqs[key1]["seq"], seqs[key1]["phospho_0idx"])
        s2 = calv_engine.apply_phospho(seqs[key2]["seq"], seqs[key2]["phospho_0idx"])
        n_pairs = max(6, int(round(target_beads / (len(s1) + len(s2)))))
        return [(key1, s1)] * n_pairs + [(key2, s2)] * n_pairs

    base = {"sim_ns": sim_ns, "equil_ns": equil_ns, "threads": threads, "save_interval_ns": 0.25}
    return [
        # --- SUITE C1: Cardiac Dyad AKAP5 (AKAP79) + PDE4D Co-Condensate ---
        {**base, "tag": "C1_AKAP5_Human_WT_Solo",        "suite": "C1_AKAP5_PDE4D_Dyad", "ph": 7.4, "seed": 4101, "chains": mk_homo("AKAP5_Human_WT")},
        {**base, "tag": "C1_PDE4D_Human_WT_Solo",        "suite": "C1_AKAP5_PDE4D_Dyad", "ph": 7.4, "seed": 4102, "chains": mk_homo("PDE4D_Human_WT")},
        {**base, "tag": "C1_AKAP5_PDE4D_Human_WT",       "suite": "C1_AKAP5_PDE4D_Dyad", "ph": 7.4, "seed": 4103, "chains": mk_mix("AKAP5_Human_WT", "PDE4D_Human_WT")},
        {**base, "tag": "C1_AKAP5_PDE4D_Ischemia_pH64",  "suite": "C1_AKAP5_PDE4D_Dyad", "ph": 6.4, "seed": 4104, "chains": mk_mix("AKAP5_Human_WT", "PDE4D_Human_WT")},
        {**base, "tag": "C1_AKAP5_R188Q_AFR_PDE4D",      "suite": "C1_AKAP5_PDE4D_Dyad", "ph": 7.4, "seed": 4105, "chains": mk_mix("AKAP5_p.R188Q_AFR", "PDE4D_Human_WT")},
        {**base, "tag": "C1_AKAP5_E314K_AFR_PDE4D",      "suite": "C1_AKAP5_PDE4D_Dyad", "ph": 7.4, "seed": 4106, "chains": mk_mix("AKAP5_p.E314K_AFR", "PDE4D_Human_WT")},
        {**base, "tag": "C1_AKAP5_G291R_EAS_PDE4D",      "suite": "C1_AKAP5_PDE4D_Dyad", "ph": 7.4, "seed": 4107, "chains": mk_mix("AKAP5_p.G291R_EAS", "PDE4D_Human_WT")},
        {**base, "tag": "C1_AKAP5_PDE4D_Mouse_WT",       "suite": "C1_AKAP5_PDE4D_Dyad", "ph": 7.4, "seed": 4108, "chains": mk_mix("AKAP5_Mouse_WT", "PDE4D_Mouse_WT")},

        # --- SUITE C2: Cardiac CaV1.2 (CACNA1C) C-Tail IDR & gnomAD Variants ---
        {**base, "tag": "C2_CACNA1C_Human_WT_pH74",      "suite": "C2_CaV12_Ctail", "ph": 7.4, "seed": 4201, "chains": mk_homo("CACNA1C_Human_WT")},
        {**base, "tag": "C2_CACNA1C_Phospho_3pS",        "suite": "C2_CaV12_Ctail", "ph": 7.4, "seed": 4202, "chains": mk_homo("CACNA1C_Human_Phospho")},
        {**base, "tag": "C2_CACNA1C_R1972S_AMR_pH74",    "suite": "C2_CaV12_Ctail", "ph": 7.4, "seed": 4203, "chains": mk_homo("CACNA1C_R1972S_AMR")},
        {**base, "tag": "C2_CACNA1C_G1841R_AFR_pH64",    "suite": "C2_CaV12_Ctail", "ph": 6.4, "seed": 4204, "chains": mk_homo("CACNA1C_G1841R_AFR")},
        {**base, "tag": "C2_CACNA1C_Mouse_WT_pH74",      "suite": "C2_CaV12_Ctail", "ph": 7.4, "seed": 4205, "chains": mk_homo("CACNA1C_Mouse_WT")},

        # --- SUITE C3: Cardiac RyR2 HF Phospho Hotspot & HMGCR Statin Linker ---
        {**base, "tag": "C3_RYR2_Human_WT_pH74",         "suite": "C3_RyR2_and_HMGCR", "ph": 7.4, "seed": 4301, "chains": mk_homo("RYR2_Human_WT")},
        {**base, "tag": "C3_RYR2_Human_HF_6pS",          "suite": "C3_RyR2_and_HMGCR", "ph": 7.4, "seed": 4302, "chains": mk_homo("RYR2_Human_Phospho")},
        {**base, "tag": "C3_RYR2_Mouse_WT_pH74",         "suite": "C3_RyR2_and_HMGCR", "ph": 7.4, "seed": 4303, "chains": mk_homo("RYR2_Mouse_WT")},
        {**base, "tag": "C3_HMGCR_Human_WT",             "suite": "C3_RyR2_and_HMGCR", "ph": 7.4, "seed": 4304, "chains": mk_homo("HMGCR_Human_WT")},
        {**base, "tag": "C3_HMGCR_Mouse_WT",             "suite": "C3_RyR2_and_HMGCR", "ph": 7.4, "seed": 4305, "chains": mk_homo("HMGCR_Mouse_WT")},
    ]


def refresh_outputs(all_results: List[Dict], total_jobs: int) -> None:
    if not all_results:
        return
    ordered = sorted(all_results, key=lambda r: r["job_tag"])
    df = pd.DataFrame([{k: v for k, v in r.items() if k != "per_species"} for r in ordered])
    df.to_csv(RES_DIR / "calvados2_wave2_summary.csv", index=False)
    status = {
        "updated_at": datetime.now().isoformat(timespec="seconds"),
        "completed_jobs": len(ordered),
        "total_jobs": total_jobs,
        "status": "completed" if len(ordered) >= total_jobs else "running",
        "mean_ns_per_hr": round(float(df["ns_per_hr"].mean()), 1),
    }
    (RES_DIR / "wave2_batch_status.json").write_text(json.dumps(status, indent=2))
    try:
        subprocess.run([sys.executable, str(ROOT / "scripts" / "05_render_wave2_figures.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        subprocess.run([sys.executable, str(ROOT / "scripts" / "06_wave2_post_calvados_synthesis.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except Exception:
        pass


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--batch", action="store_true")
    ap.add_argument("--sim-ns", type=float, default=10.0)
    ap.add_argument("--equil-ns", type=float, default=1.0)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()

    seqs = json.loads((DATA_DIR / "calvados_wave2_sequences.json").read_text())

    if args.smoke:
        manifest = build_wave2_job_manifest(seqs, sim_ns=0.08, equil_ns=0.04, threads=args.threads)
        smoke_jobs = [j for j in manifest if j["tag"] in ("C1_PDE4D_Human_WT_Solo", "C1_AKAP5_Human_WT_Solo")]
        for j in smoke_jobs:
            j["tag"] = "SMOKE_" + j["tag"]
            j["save_interval_ns"] = 0.02
            j["verbose"] = True
        print("[WAVE 2 SMOKE TEST] Running PDE4D (+psi) vs AKAP5 (-psi) in parallel...", flush=True)
        with concurrent.futures.ProcessPoolExecutor(max_workers=2, mp_context=mp.get_context("spawn")) as ex:
            for res in ex.map(run_wave2_job, smoke_jobs):
                print(
                    f"  OK {res['job_tag']} | {res['n_beads']} beads ({res['whole_box_mg_mL']} mg/mL) | "
                    f"{res['wall_sec']}s ({res['ns_per_hr']} ns/hr) | c_dense={res['c_dense_mg_mL']} "
                    f"Kp={res['Kp_h2']}x | psi_core={res['psi_Donnan_core_mV']:+.2f} mV",
                    flush=True,
                )
        return

    manifest = build_wave2_job_manifest(seqs, sim_ns=args.sim_ns, equil_ns=args.equil_ns, threads=args.threads)
    all_results: List[Dict] = []
    todo: List[Dict] = []
    for job in manifest:
        sf = OUT_DIR / f"{job['tag']}_summary.json"
        if args.resume and sf.exists():
            all_results.append(json.loads(sf.read_text()))
        else:
            todo.append(job)

    print(
        f"[WAVE 2 CALVADOS-2 BATCH] {len(todo)} queued / {len(all_results)} done / {len(manifest)} total | "
        f"{args.sim_ns} ns prod + {args.equil_ns} ns equil | {args.workers} workers x {args.threads} threads",
        flush=True,
    )
    refresh_outputs(all_results, len(manifest))

    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as ex:
        futs = {ex.submit(run_wave2_job, job): job["tag"] for job in todo}
        for fut in concurrent.futures.as_completed(futs):
            tag = futs[fut]
            try:
                res = fut.result()
                all_results.append(res)
                print(
                    f"[{len(all_results):2d}/{len(manifest)}] DONE {tag} in {res['wall_sec']/60:.1f} min ({res['ns_per_hr']:.1f} ns/hr) | "
                    f"c_dense={res['c_dense_mg_mL']:.1f} c_dil={res['c_dilute_mg_mL']:.2f} Kp={res['Kp_h2']:.1f}x | "
                    f"order={res['order_h2']:.3f} | psi_core={res['psi_Donnan_core_mV']:+.2f} mV",
                    flush=True,
                )
                refresh_outputs(all_results, len(manifest))
            except Exception as exc:
                print(f"[ERROR] {tag} failed: {exc}", flush=True)

    # Auto-update ledger.json and generate Wave 2 downstream handoff kit upon 18/18 completion
    ledger_path = PROG_ROOT / "ledger.json"
    if ledger_path.exists() and len(all_results) == len(manifest):
        led = json.loads(ledger_path.read_text())
        led["updated_at"] = datetime.now().isoformat(timespec="seconds")
        for w in led["waves"]:
            if w["id"] == "wave02_cv_arb_bb_statin":
                w["status"] = "completed"
                w["completed_at"] = led["updated_at"]
                w["modules"] = {k: "completed" for k in w.get("modules", {})}
        ledger_path.write_text(json.dumps(led, indent=2))
        subprocess.run([sys.executable, str(PROG_ROOT / "scripts" / "generate_wave_handoff.py"), "--wave", "wave02_cv_arb_bb_statin"], check=False)

    print(f"=== WAVE 2 CALVADOS-2 BATCH COMPLETE ({len(all_results)}/{len(manifest)} in {(time.time()-t0)/3600:.2f} hr) ===", flush=True)


if __name__ == "__main__":
    main()
