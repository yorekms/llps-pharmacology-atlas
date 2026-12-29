#!/usr/bin/env python3
"""Wave 3 / Module 3D: Exact Coarse-Grained CALVADOS-2 OpenMM Slab MD Batch
for Nuclear Receptor Oncology Condensates (ER+ Breast MED1-ERa & Prostate AR-NTD/AR-V7).

18-slab production matrix (10.0 ns prod + 1.0 ns equil = 198 ns total MD):
  - Suite O1 (7 slabs): ER+ Breast Cancer MED1 + ESR1 (AF-1) Co-Condensate
      1. O1_MED1_Human_WT_Solo
      2. O1_ESR1_AF1_Human_WT_Solo
      3. O1_MED1_ESR1_Human_WT
      4. O1_MED1_ESR1_Phospho_4pS (CDK2/MAPK S104/106/118/167 endocrine resistance)
      5. O1_MED1_S1167F_ASJ_ESR1 (0.57% ASJ +1 Phe sticker)
      6. O1_MED1_S1240G_AFR_ESR1 (2.80% AFR)
      7. O1_MED1_ESR1_TumorAcidosis_pH64 (Warburg acidosis pH 6.4)
  - Suite O2 (6 slabs): Prostate Cancer AR-NTD PolyQ Length, SAS G216R & Mouse Chasm
      8. O2_AR_NTD_23Q_Human_WT
      9. O2_AR_NTD_19Q_AFR (aggressive PCa modal allele)
     10. O2_AR_NTD_24Q_EAS (EAS modal allele)
     11. O2_AR_NTD_46Q_SBMA_Pathogenic (ClinVar VID:4890749)
     12. O2_AR_NTD_G216R_SAS (1.25% SAS triple-Arg patch)
     13. O2_AR_NTD_Mouse_WT (P19091 — lacks pos-58 PolyQ!)
  - Suite O3 (5 slabs): CRPC AR-TAU5 Ack1 +6pY, AR+MED1 Co-Condensates & AR-V7 CE3
     14. O3_AR_TAU5_Human_WT (9.0% Arom + 23G PolyG)
     15. O3_AR_TAU5_CRPC_6pY (Ack1/Src/CSK 6pY hyperphosphorylation)
     16. O3_AR_NTD_23Q_MED1_CoCond (AR 23Q + MED1 heterotypic super-enhancer)
     17. O3_AR_NTD_19Q_AFR_MED1_CoCond (AR 19Q AFR + MED1 heterotypic)
     18. O3_AR_V7_TAU5_CE3_MED1 (AR-V7 LBD-deleted +4e CE3 tail + MED1)

Includes `--wait-for-active` politeness gate so it sits cleanly at 0% CPU until
any running Wave 1 n=3 replicate batch (or other CALVADOS-2 batch) completes!
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import multiprocessing as mp
import os
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd

PROG_ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations")
sys.path.insert(0, str(PROG_ROOT / "wave01_synaptic_cad_condensates" / "scripts"))
from importlib import import_module
calv_engine = import_module("04_calvados2_synaptic_slab_md")

ROOT = PROG_ROOT / "wave03_nuclear_receptor_oncology"
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
OUT_DIR = RES_DIR / "calvados2_slabs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_wave3_job(job: Dict) -> Dict:
    calv_engine.OUT_DIR = OUT_DIR
    return calv_engine.run_single_job(job)


def build_wave3_job_manifest(seqs: Dict[str, Dict], sim_ns: float = 10.0, equil_ns: float = 1.0, threads: int = 4) -> List[Dict]:
    def mk_homo(key: str, target_beads: int = 3200) -> List[Tuple[str, str]]:
        s = calv_engine.apply_phospho(seqs[key]["seq"], seqs[key]["phospho_0idx"])
        n_ch = max(10, int(round(target_beads / len(s))))
        return [(key, s)] * n_ch

    def mk_mix(key1: str, key2: str, target_beads: int = 3200) -> List[Tuple[str, str]]:
        s1 = calv_engine.apply_phospho(seqs[key1]["seq"], seqs[key1]["phospho_0idx"])
        s2 = calv_engine.apply_phospho(seqs[key2]["seq"], seqs[key2]["phospho_0idx"])
        n_pairs = max(5, int(round(target_beads / (len(s1) + len(s2)))))
        return [(key1, s1)] * n_pairs + [(key2, s2)] * n_pairs

    base = {"sim_ns": sim_ns, "equil_ns": equil_ns, "threads": threads, "save_interval_ns": 0.25}
    return [
        # --- SUITE O1: ER+ Breast Cancer MED1 + ESR1 (AF-1) Super-Enhancer ---
        {**base, "tag": "O1_MED1_Human_WT_Solo",           "suite": "O1_Breast_MED1_ERa", "ph": 7.4, "seed": 5101, "chains": mk_homo("MED1_Human_WT")},
        {**base, "tag": "O1_ESR1_AF1_Human_WT_Solo",       "suite": "O1_Breast_MED1_ERa", "ph": 7.4, "seed": 5102, "chains": mk_homo("ESR1_AF1_Human_WT")},
        {**base, "tag": "O1_MED1_ESR1_Human_WT",           "suite": "O1_Breast_MED1_ERa", "ph": 7.4, "seed": 5103, "chains": mk_mix("MED1_Human_WT", "ESR1_AF1_Human_WT")},
        {**base, "tag": "O1_MED1_ESR1_Phospho_4pS",        "suite": "O1_Breast_MED1_ERa", "ph": 7.4, "seed": 5104, "chains": mk_mix("MED1_Human_WT", "ESR1_AF1_Phospho_4pS")},
        {**base, "tag": "O1_MED1_S1167F_ASJ_ESR1",         "suite": "O1_Breast_MED1_ERa", "ph": 7.4, "seed": 5105, "chains": mk_mix("MED1_p.S1167F_ASJ", "ESR1_AF1_Human_WT")},
        {**base, "tag": "O1_MED1_S1240G_AFR_ESR1",         "suite": "O1_Breast_MED1_ERa", "ph": 7.4, "seed": 5106, "chains": mk_mix("MED1_p.S1240G_AFR", "ESR1_AF1_Human_WT")},
        {**base, "tag": "O1_MED1_ESR1_TumorAcidosis_pH64", "suite": "O1_Breast_MED1_ERa", "ph": 6.4, "seed": 5107, "chains": mk_mix("MED1_Human_WT", "ESR1_AF1_Human_WT")},

        # --- SUITE O2: Prostate Cancer AR-NTD PolyQ Length, G216R SAS & Mouse ---
        {**base, "tag": "O2_AR_NTD_23Q_Human_WT",          "suite": "O2_Prostate_AR_PolyQ", "ph": 7.4, "seed": 5201, "chains": mk_homo("AR_NTD_23Q_Human_WT")},
        {**base, "tag": "O2_AR_NTD_19Q_AFR",               "suite": "O2_Prostate_AR_PolyQ", "ph": 7.4, "seed": 5202, "chains": mk_homo("AR_NTD_19Q_AFR")},
        {**base, "tag": "O2_AR_NTD_24Q_EAS",               "suite": "O2_Prostate_AR_PolyQ", "ph": 7.4, "seed": 5203, "chains": mk_homo("AR_NTD_24Q_EAS")},
        {**base, "tag": "O2_AR_NTD_46Q_SBMA_Pathogenic",   "suite": "O2_Prostate_AR_PolyQ", "ph": 7.4, "seed": 5204, "chains": mk_homo("AR_NTD_46Q_SBMA")},
        {**base, "tag": "O2_AR_NTD_G216R_SAS",             "suite": "O2_Prostate_AR_PolyQ", "ph": 7.4, "seed": 5205, "chains": mk_homo("AR_NTD_G216R_SAS")},
        {**base, "tag": "O2_AR_NTD_Mouse_WT",              "suite": "O2_Prostate_AR_PolyQ", "ph": 7.4, "seed": 5206, "chains": mk_homo("AR_NTD_Mouse_WT")},

        # --- SUITE O3: CRPC AR-TAU5 Ack1 +6pY, AR+MED1 & AR-V7 CE3 ---
        {**base, "tag": "O3_AR_TAU5_Human_WT",             "suite": "O3_CRPC_TAU5_ARV7", "ph": 7.4, "seed": 5301, "chains": mk_homo("AR_TAU5_Human_WT")},
        {**base, "tag": "O3_AR_TAU5_CRPC_6pY",             "suite": "O3_CRPC_TAU5_ARV7", "ph": 7.4, "seed": 5302, "chains": mk_homo("AR_TAU5_CRPC_6pY")},
        {**base, "tag": "O3_AR_NTD_23Q_MED1_CoCond",       "suite": "O3_CRPC_TAU5_ARV7", "ph": 7.4, "seed": 5303, "chains": mk_mix("AR_NTD_23Q_Human_WT", "MED1_Human_WT")},
        {**base, "tag": "O3_AR_NTD_19Q_AFR_MED1_CoCond",   "suite": "O3_CRPC_TAU5_ARV7", "ph": 7.4, "seed": 5304, "chains": mk_mix("AR_NTD_19Q_AFR", "MED1_Human_WT")},
        {**base, "tag": "O3_AR_V7_TAU5_CE3_MED1",          "suite": "O3_CRPC_TAU5_ARV7", "ph": 7.4, "seed": 5305, "chains": mk_mix("AR_V7_TAU5_CE3", "MED1_Human_WT")},
    ]


def find_competing_md_pids(explicit_pids: List[int]) -> List[int]:
    my_pid = os.getpid()
    active = []
    # Check explicit PIDs first
    for p in explicit_pids:
        if p != my_pid and Path(f"/proc/{p}").exists():
            active.append(p)
    # Also detect any other running CALVADOS-2 batch runners (e.g., Wave 1/Wave 2 n=3 replicates)
    try:
        out = subprocess.check_output(["ps", "-eo", "pid,cmd"], text=True)
        for line in out.splitlines():
            parts = line.strip().split(None, 1)
            if len(parts) < 2 or not parts[0].isdigit():
                continue
            pid = int(parts[0])
            cmd = parts[1]
            if pid == my_pid:
                continue
            if any(tok in cmd for tok in ["03_run_calvados2_n3_replicates.py", "04_calvados2_cv_slab_md.py", "04_calvados2_synaptic_slab_md.py"]):
                if pid not in active:
                    active.append(pid)
    except Exception:
        pass
    return sorted(active)


def refresh_outputs(all_results: List[Dict], total_jobs: int, status_override: str | None = None, waiting_pids: List[int] | None = None) -> None:
    if all_results:
        ordered = sorted(all_results, key=lambda r: r["job_tag"])
        df = pd.DataFrame([{k: v for k, v in r.items() if k != "per_species"} for r in ordered])
        df.to_csv(RES_DIR / "calvados2_wave3_summary.csv", index=False)
        mean_spd = round(float(df["ns_per_hr"].mean()), 1)
    else:
        ordered = []
        mean_spd = 0.0

    status = {
        "updated_at": datetime.now().isoformat(timespec="seconds"),
        "completed_jobs": len(ordered),
        "total_jobs": total_jobs,
        "status": status_override or ("completed" if len(ordered) >= total_jobs else "running"),
        "mean_ns_per_hr": mean_spd,
    }
    if waiting_pids:
        status["waiting_for_pids"] = waiting_pids
    (RES_DIR / "wave3_batch_status.json").write_text(json.dumps(status, indent=2))

    if ordered:
        try:
            subprocess.run([sys.executable, str(ROOT / "scripts" / "05_render_wave3_figures.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            subprocess.run([sys.executable, str(ROOT / "scripts" / "06_wave3_post_calvados_synthesis.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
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
    ap.add_argument("--wait-for-active", action="store_true", help="Politely wait at 0% CPU until active CALVADOS-2 batches exit.")
    ap.add_argument("--wait-pids", type=int, nargs="*", default=[], help="Optional explicit PIDs to wait for.")
    args = ap.parse_args()

    seqs = json.loads((DATA_DIR / "calvados_wave3_sequences.json").read_text())

    if args.smoke:
        manifest = build_wave3_job_manifest(seqs, sim_ns=0.05, equil_ns=0.02, threads=args.threads)
        smoke_jobs = [j for j in manifest if j["tag"] in ("O1_MED1_ESR1_Human_WT", "O3_AR_V7_TAU5_CE3_MED1")]
        for j in smoke_jobs:
            j["tag"] = "SMOKE_" + j["tag"]
            j["save_interval_ns"] = 0.01
            j["verbose"] = True
        print("[WAVE 3 SMOKE TEST] Validating MED1+ERa & AR-V7+MED1 stability (1-thread nice)...", flush=True)
        for job in smoke_jobs:
            res = run_wave3_job(job)
            print(
                f"  OK {res['job_tag']} | {res['n_beads']} beads ({res['whole_box_mg_mL']} mg/mL) | "
                f"{res['wall_sec']}s ({res['ns_per_hr']} ns/hr) | c_dense={res['c_dense_mg_mL']} "
                f"Kp={res['Kp_h2']}x | psi_core={res['psi_Donnan_core_mV']:+.2f} mV",
                flush=True,
            )
        return

    manifest = build_wave3_job_manifest(seqs, sim_ns=args.sim_ns, equil_ns=args.equil_ns, threads=args.threads)
    all_results: List[Dict] = []
    todo: List[Dict] = []
    for job in manifest:
        sf = OUT_DIR / f"{job['tag']}_summary.json"
        if args.resume and sf.exists():
            all_results.append(json.loads(sf.read_text()))
        else:
            todo.append(job)

    if args.wait_for_active or args.wait_pids:
        competing = find_competing_md_pids(args.wait_pids)
        if competing:
            print(f"[WAVE 3 QUEUED] Waiting politely at 0% CPU for active MD PIDs {competing} to finish...", flush=True)
            refresh_outputs(all_results, len(manifest), status_override="queued_waiting_for_active_md", waiting_pids=competing)
            while competing:
                time.sleep(60)
                competing = find_competing_md_pids(args.wait_pids)
            print(f"[WAVE 3 RESUMING] Competing MD finished at {datetime.now().isoformat(timespec='seconds')}. Starting 18-slab batch!", flush=True)

    print(
        f"[WAVE 3 CALVADOS-2 BATCH] {len(todo)} queued / {len(all_results)} done / {len(manifest)} total | "
        f"{args.sim_ns} ns prod + {args.equil_ns} ns equil | {args.workers} workers x {args.threads} threads",
        flush=True,
    )
    refresh_outputs(all_results, len(manifest), status_override="running")

    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as ex:
        futs = {ex.submit(run_wave3_job, job): job["tag"] for job in todo}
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

    ledger_path = PROG_ROOT / "ledger.json"
    if ledger_path.exists() and len(all_results) == len(manifest):
        led = json.loads(ledger_path.read_text())
        led["updated_at"] = datetime.now().isoformat(timespec="seconds")
        for w in led["waves"]:
            if w["id"] == "wave03_nuclear_receptor_oncology":
                w["status"] = "completed"
                w["completed_at"] = led["updated_at"]
                w["modules"] = {k: "completed" for k in w.get("modules", {})}
        ledger_path.write_text(json.dumps(led, indent=2))
        subprocess.run([sys.executable, str(PROG_ROOT / "scripts" / "generate_wave_handoff.py"), "--wave", "wave03_nuclear_receptor_oncology"], check=False)

    print(f"=== WAVE 3 CALVADOS-2 BATCH COMPLETE ({len(all_results)}/{len(manifest)} in {(time.time()-t0)/3600:.2f} hr) ===", flush=True)


if __name__ == "__main__":
    main()
