#!/usr/bin/env python3
"""Wave 4 / Module 4D: Exact Coarse-Grained CALVADOS-2 OpenMM Slab MD Batch
for pH-Gated His-Rich CMGC Splicing Kinases (DYRK1A, CLK1/2/4, SRPK1/2) &
Oncology TKI Target Kinase IDRs (EGFR, ABL1, VEGFR2/KDR).

18-slab production matrix (10.0 ns prod + 1.0 ns equil = 198 ns total MD):
  - Suite K1 (7 slabs — Warburg pH 7.4 -> 6.4 His-Rich Switching):
      1. K1_DYRK1A_Human_WT_pH74 (13-His + 4-His tract, -2.9e basal)
      2. K1_DYRK1A_Human_Acidosis_pH64 (+13.7e inversion -> +10.8e!)
      3. K1_DYRK1A_SRPK1_pH74 (like-charge anionic repulsion)
      4. K1_DYRK1A_SRPK1_Acidosis_pH64 (de novo Warburg pH-triggered coacervation!)
      5. K1_CLK1_SRPK1_Human_WT_pH74 (10.7% His CLK1 + -25e SRPK1)
      6. K1_CLK1_SRPK1_Acidosis_pH64 (Warburg pH 6.4 charge polarity flip!)
      7. K1_CLK1_N99D_AFR_SRPK1_pH74 (gnomAD rs6735666 1.57% AFR, -1 to His100!)
  - Suite K2 (5 slabs — CLK2/CLK4 + SRPK2, EAS Variant & Mouse Control):
      8. K2_CLK2_SRPK2_Human_WT_pH74 (Paper 2 Exp 11 benchmark)
      9. K2_CLK2_SRPK2_Acidosis_pH64 (Warburg pH 6.4 extension)
     10. K2_CLK4_SRPK1_Human_WT_pH74 (10.9% His CLK4 + SRPK1)
     11. K2_CLK1_SRPK1_R375G_EAS_pH74 (gnomAD rs141819656 1.16% EAS, -1 to His376)
     12. K2_CLK1_SRPK1_Mouse_WT_pH74 (Mouse Clk1 + Srpk1 preclinical control)
  - Suite K3 (6 slabs — Oncology TKI Target Kinase IDRs):
     13. K3_EGFR_CTail_Human_WT_pH74 (-16.7e, 8.9% Arom NSCLC C-tail)
     14. K3_EGFR_CTail_Active_7pY (-30.3e oncogenic 7pY autophosphorylation)
     15. K3_EGFR_CTail_S1162N_AFR_pH74 (gnomAD rs41321844 1.23% AFR, -1 to His1163)
     16. K3_ABL1_CIDR_Human_WT_pH74 (+18.4e cationic CML C-IDR)
     17. K3_ABL1_CIDR_S972L_ASJ_pH74 (gnomAD rs2229067 5.39% ASJ)
     18. K3_VEGFR2_KDR_CTail_Human_WT (-20.0e RCC Sunitinib target C-tail)

Includes `--wait-for-active` politeness gate (0% CPU until active MD exits).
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

ROOT = PROG_ROOT / "wave04_tki_sponge_cmgc_ph"
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
OUT_DIR = RES_DIR / "calvados2_slabs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_wave4_job(job: Dict) -> Dict:
    calv_engine.OUT_DIR = OUT_DIR
    return calv_engine.run_single_job(job)


def build_wave4_job_manifest(seqs: Dict[str, Dict], sim_ns: float = 10.0, equil_ns: float = 1.0, threads: int = 4) -> List[Dict]:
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
        # --- SUITE K1: Warburg pH 7.4 -> 6.4 His-Rich CMGC Switching ---
        {**base, "tag": "K1_DYRK1A_Human_WT_pH74",          "suite": "K1_CMGC_pH_Switch", "ph": 7.4, "seed": 6101, "chains": mk_homo("DYRK1A_Human_WT")},
        {**base, "tag": "K1_DYRK1A_Human_Acidosis_pH64",    "suite": "K1_CMGC_pH_Switch", "ph": 6.4, "seed": 6102, "chains": mk_homo("DYRK1A_Human_WT")},
        {**base, "tag": "K1_DYRK1A_SRPK1_pH74",             "suite": "K1_CMGC_pH_Switch", "ph": 7.4, "seed": 6103, "chains": mk_mix("DYRK1A_Human_WT", "SRPK1_Human_WT")},
        {**base, "tag": "K1_DYRK1A_SRPK1_Acidosis_pH64",    "suite": "K1_CMGC_pH_Switch", "ph": 6.4, "seed": 6104, "chains": mk_mix("DYRK1A_Human_WT", "SRPK1_Human_WT")},
        {**base, "tag": "K1_CLK1_SRPK1_Human_WT_pH74",      "suite": "K1_CMGC_pH_Switch", "ph": 7.4, "seed": 6105, "chains": mk_mix("CLK1_Human_WT", "SRPK1_Human_WT")},
        {**base, "tag": "K1_CLK1_SRPK1_Acidosis_pH64",      "suite": "K1_CMGC_pH_Switch", "ph": 6.4, "seed": 6106, "chains": mk_mix("CLK1_Human_WT", "SRPK1_Human_WT")},
        {**base, "tag": "K1_CLK1_N99D_AFR_SRPK1_pH74",      "suite": "K1_CMGC_pH_Switch", "ph": 7.4, "seed": 6107, "chains": mk_mix("CLK1_p.N99D_AFR", "SRPK1_Human_WT")},

        # --- SUITE K2: CLK2/CLK4 + SRPK2, EAS Variant & Mouse Control ---
        {**base, "tag": "K2_CLK2_SRPK2_Human_WT_pH74",      "suite": "K2_CLK_SRPK_Matrix", "ph": 7.4, "seed": 6201, "chains": mk_mix("CLK2_Human_WT", "SRPK2_Human_WT")},
        {**base, "tag": "K2_CLK2_SRPK2_Acidosis_pH64",      "suite": "K2_CLK_SRPK_Matrix", "ph": 6.4, "seed": 6202, "chains": mk_mix("CLK2_Human_WT", "SRPK2_Human_WT")},
        {**base, "tag": "K2_CLK4_SRPK1_Human_WT_pH74",      "suite": "K2_CLK_SRPK_Matrix", "ph": 7.4, "seed": 6203, "chains": mk_mix("CLK4_Human_WT", "SRPK1_Human_WT")},
        {**base, "tag": "K2_CLK1_SRPK1_R375G_EAS_pH74",     "suite": "K2_CLK_SRPK_Matrix", "ph": 7.4, "seed": 6204, "chains": mk_mix("CLK1_Human_WT", "SRPK1_p.R375G_EAS")},
        {**base, "tag": "K2_CLK1_SRPK1_Mouse_WT_pH74",      "suite": "K2_CLK_SRPK_Matrix", "ph": 7.4, "seed": 6205, "chains": mk_mix("CLK1_Mouse_WT", "SRPK1_Mouse_WT")},

        # --- SUITE K3: Oncology TKI Target Kinase IDRs (EGFR, ABL1, VEGFR2) ---
        {**base, "tag": "K3_EGFR_CTail_Human_WT_pH74",      "suite": "K3_TKI_Target_IDRs", "ph": 7.4, "seed": 6301, "chains": mk_homo("EGFR_CTail_Human_WT")},
        {**base, "tag": "K3_EGFR_CTail_Active_7pY",         "suite": "K3_TKI_Target_IDRs", "ph": 7.4, "seed": 6302, "chains": mk_homo("EGFR_CTail_Active_7pY")},
        {**base, "tag": "K3_EGFR_CTail_S1162N_AFR_pH74",    "suite": "K3_TKI_Target_IDRs", "ph": 7.4, "seed": 6303, "chains": mk_homo("EGFR_CTail_S1162N_AFR")},
        {**base, "tag": "K3_ABL1_CIDR_Human_WT_pH74",       "suite": "K3_TKI_Target_IDRs", "ph": 7.4, "seed": 6304, "chains": mk_homo("ABL1_CIDR_Human_WT")},
        {**base, "tag": "K3_ABL1_CIDR_S972L_ASJ_pH74",      "suite": "K3_TKI_Target_IDRs", "ph": 7.4, "seed": 6305, "chains": mk_homo("ABL1_CIDR_S972L_ASJ")},
        {**base, "tag": "K3_VEGFR2_KDR_CTail_Human_WT",     "suite": "K3_TKI_Target_IDRs", "ph": 7.4, "seed": 6306, "chains": mk_homo("VEGFR2_KDR_Human_WT")},
    ]


def find_competing_md_pids(explicit_pids: List[int]) -> List[int]:
    my_pid = os.getpid()
    active = []
    for p in explicit_pids:
        if p != my_pid and Path(f"/proc/{p}").exists():
            active.append(p)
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
            if any(tok in cmd for tok in [
                "03_run_calvados2_n3_replicates.py",
                "09b_run_wave2_calvados2_n3_replicates.py",
                "04_calvados2_nr_slab_md.py",
                "04_calvados2_cv_slab_md.py",
                "04_calvados2_synaptic_slab_md.py",
            ]):
                if pid not in active:
                    active.append(pid)
    except Exception:
        pass
    return sorted(active)


def refresh_outputs(all_results: List[Dict], total_jobs: int, status_override: str | None = None, waiting_pids: List[int] | None = None) -> None:
    if all_results:
        ordered = sorted(all_results, key=lambda r: r["job_tag"])
        df = pd.DataFrame([{k: v for k, v in r.items() if k != "per_species"} for r in ordered])
        df.to_csv(RES_DIR / "calvados2_wave4_summary.csv", index=False)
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
    (RES_DIR / "wave4_batch_status.json").write_text(json.dumps(status, indent=2))

    if ordered:
        try:
            subprocess.run([sys.executable, str(ROOT / "scripts" / "05_render_wave4_figures.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            subprocess.run([sys.executable, str(ROOT / "scripts" / "06_wave4_post_calvados_synthesis.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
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
    ap.add_argument("--wait-for-active", action="store_true")
    ap.add_argument("--wait-pids", type=int, nargs="*", default=[])
    args = ap.parse_args()

    seqs = json.loads((DATA_DIR / "calvados_wave4_sequences.json").read_text())

    if args.smoke:
        manifest = build_wave4_job_manifest(seqs, sim_ns=0.05, equil_ns=0.02, threads=args.threads)
        smoke_jobs = [j for j in manifest if j["tag"] in ("K1_DYRK1A_SRPK1_Acidosis_pH64", "K3_ABL1_CIDR_Human_WT_pH74")]
        for j in smoke_jobs:
            j["tag"] = "SMOKE_" + j["tag"]
            j["save_interval_ns"] = 0.01
            j["verbose"] = True
        print("[WAVE 4 SMOKE TEST] Validating DYRK1A+SRPK1(pH 6.4) & ABL1 C-IDR stability (1-thread nice)...", flush=True)
        for job in smoke_jobs:
            res = run_wave4_job(job)
            print(
                f"  OK {res['job_tag']} | {res['n_beads']} beads ({res['whole_box_mg_mL']} mg/mL) | "
                f"{res['wall_sec']}s ({res['ns_per_hr']} ns/hr) | c_dense={res['c_dense_mg_mL']} "
                f"Kp={res['Kp_h2']}x | psi_core={res['psi_Donnan_core_mV']:+.2f} mV",
                flush=True,
            )
        return

    manifest = build_wave4_job_manifest(seqs, sim_ns=args.sim_ns, equil_ns=args.equil_ns, threads=args.threads)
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
            print(f"[WAVE 4 QUEUED] Waiting politely at 0% CPU for active MD PIDs {competing} to finish...", flush=True)
            refresh_outputs(all_results, len(manifest), status_override="queued_waiting_for_active_md", waiting_pids=competing)
            while competing:
                time.sleep(60)
                competing = find_competing_md_pids(args.wait_pids)
            print(f"[WAVE 4 RESUMING] Competing MD finished at {datetime.now().isoformat(timespec='seconds')}. Starting 18-slab batch!", flush=True)

    print(
        f"[WAVE 4 CALVADOS-2 BATCH] {len(todo)} queued / {len(all_results)} done / {len(manifest)} total | "
        f"{args.sim_ns} ns prod + {args.equil_ns} ns equil | {args.workers} workers x {args.threads} threads",
        flush=True,
    )
    refresh_outputs(all_results, len(manifest), status_override="running")

    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as ex:
        futs = {ex.submit(run_wave4_job, job): job["tag"] for job in todo}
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
            if w["id"] == "wave04_tki_sponge_cmgc_ph":
                w["status"] = "completed"
                w["completed_at"] = led["updated_at"]
                w["modules"] = {k: "completed" for k in w.get("modules", {})}
        ledger_path.write_text(json.dumps(led, indent=2))
        subprocess.run([sys.executable, str(PROG_ROOT / "scripts" / "generate_wave_handoff.py"), "--wave", "wave04_tki_sponge_cmgc_ph"], check=False)

    print(f"=== WAVE 4 CALVADOS-2 BATCH COMPLETE ({len(all_results)}/{len(manifest)} in {(time.time()-t0)/3600:.2f} hr) ===", flush=True)


if __name__ == "__main__":
    main()
