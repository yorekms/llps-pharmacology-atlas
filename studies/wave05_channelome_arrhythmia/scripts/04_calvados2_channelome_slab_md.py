#!/usr/bin/env python3
"""Wave 5 / Module 5D: Exact Coarse-Grained CALVADOS-2 OpenMM Slab MD Batch
for Cardiac Arrhythmia & Epilepsy Phospho-Gated Channelome (`SCN5A`, `KCNH2/hERG`,
`HCN4`, `SCN2A`, `SCN8A`, `CFTR` — Scaling Paper 2 Exp 12).

18-slab production matrix (10.0 ns prod + 1.0 ns equil = 198.0 ns total MD):
  - Suite H1 (6 slabs — Cardiac SCN5A / NaV1.5 DI-DII Loop):
      1. H1_SCN5A_Human_WT_pH74 (-5.65e, primate di-His H558-H559)
      2. H1_SCN5A_Acidosis_pH64 (acute myocardial ischemia +5.39e neutralization)
      3. H1_SCN5A_HF_CaMKII_8pST (HF CaMKII/PKA 8pST -> -21.27e anionic surge!)
      4. H1_SCN5A_H558R_Global_pH74 (rs1805124 23.1% global / 29.4% AFR)
      5. H1_SCN5A_A572D_FIN_pH74 (rs36210423 3.76% FIN, +1 to CaMKII pS571)
      6. H1_SCN5A_Mouse_WT_pH74 (Mouse Scn5a mammalian H558-R559 control)
  - Suite H2 (6 slabs — Cardiac KCNH2/hERG C-IDR & Sinoatrial HCN4 Pacemaker):
      7. H2_KCNH2_Human_WT_pH74 (near-critical -0.21e, 86.7% Arg, 14.8% Pro)
      8. H2_KCNH2_PKA_5pST (adrenergic PKA 5pST -> -9.98e switch)
      9. H2_KCNH2_K897T_Akt_pT897 (rs1805123 35.3% NFE vs 6.0% AFR + neo-pT897)
     10. H2_KCNH2_R1047L_FIN_pH74 (rs36210421 7.03% FIN Torsades risk allele)
     11. H2_HCN4_Human_WT_pH74 (SA-node cationic +13.67e, 21.6% Pro hub)
     12. H2_HCN4_Acidosis_pH64 (SA-node ischemia +16.95e surge)
  - Suite H3 (6 slabs — Epilepsy AIS SCN2A/SCN8A & CFTR R-Domain Exp 12):
     13. H3_SCN2A_Human_WT_pH74 (AIS NaV1.2 basally cationic +4.23e)
     14. H3_SCN2A_AIS_CK2_PKA_8pS (AIS CK2/PKA 8pS sign-inversion +4.23 -> -11.39e!)
     15. H3_SCN8A_Human_WT_pH74 (AIS NaV1.6 DEE epilepsy +3.00e)
     16. H3_CFTR_RDom_Human_0pS (Paper 2 Exp 12 basal unphosphorylated -4.88e)
     17. H3_CFTR_RDom_Human_PKA_8pS (Paper 2 Exp 12 canonical PKA 8pS -> -20.50e!)
     18. H3_CFTR_RDom_Mouse_0pS (Mouse Cftr R-domain 0.00% His & -2.22e control)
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

ROOT = PROG_ROOT / "wave05_channelome_phospho_llps"
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
OUT_DIR = RES_DIR / "calvados2_slabs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_wave5_job(job: Dict) -> Dict:
    calv_engine.OUT_DIR = OUT_DIR
    return calv_engine.run_single_job(job)


def build_wave5_job_manifest(seqs: Dict[str, Dict], sim_ns: float = 10.0, equil_ns: float = 1.0, threads: int = 4) -> List[Dict]:
    def mk_homo(key: str, target_beads: int = 3200) -> List[Tuple[str, str]]:
        s = calv_engine.apply_phospho(seqs[key]["seq"], seqs[key]["phospho_0idx"])
        n_ch = max(10, int(round(target_beads / len(s))))
        return [(key, s)] * n_ch

    base = {"sim_ns": sim_ns, "equil_ns": equil_ns, "threads": threads, "save_interval_ns": 0.25}
    return [
        # --- SUITE H1: Cardiac SCN5A (NaV1.5 DI-DII) ---
        {**base, "tag": "H1_SCN5A_Human_WT_pH74",      "suite": "H1_SCN5A_Cardiac", "ph": 7.4, "seed": 7101, "chains": mk_homo("SCN5A_Human_WT")},
        {**base, "tag": "H1_SCN5A_Acidosis_pH64",      "suite": "H1_SCN5A_Cardiac", "ph": 6.4, "seed": 7102, "chains": mk_homo("SCN5A_Human_WT")},
        {**base, "tag": "H1_SCN5A_HF_CaMKII_8pST",     "suite": "H1_SCN5A_Cardiac", "ph": 7.4, "seed": 7103, "chains": mk_homo("SCN5A_HF_CaMKII_8pST")},
        {**base, "tag": "H1_SCN5A_H558R_Global_pH74",  "suite": "H1_SCN5A_Cardiac", "ph": 7.4, "seed": 7104, "chains": mk_homo("SCN5A_H558R_Global")},
        {**base, "tag": "H1_SCN5A_A572D_FIN_pH74",     "suite": "H1_SCN5A_Cardiac", "ph": 7.4, "seed": 7105, "chains": mk_homo("SCN5A_A572D_FIN")},
        {**base, "tag": "H1_SCN5A_Mouse_WT_pH74",      "suite": "H1_SCN5A_Cardiac", "ph": 7.4, "seed": 7106, "chains": mk_homo("SCN5A_Mouse_WT")},

        # --- SUITE H2: Cardiac KCNH2/hERG & Sinoatrial HCN4 ---
        {**base, "tag": "H2_KCNH2_Human_WT_pH74",      "suite": "H2_hERG_HCN4",     "ph": 7.4, "seed": 7201, "chains": mk_homo("KCNH2_Human_WT")},
        {**base, "tag": "H2_KCNH2_PKA_5pST",           "suite": "H2_hERG_HCN4",     "ph": 7.4, "seed": 7202, "chains": mk_homo("KCNH2_PKA_5pST")},
        {**base, "tag": "H2_KCNH2_K897T_Akt_pT897",    "suite": "H2_hERG_HCN4",     "ph": 7.4, "seed": 7203, "chains": mk_homo("KCNH2_K897T_Akt_pT897")},
        {**base, "tag": "H2_KCNH2_R1047L_FIN_pH74",    "suite": "H2_hERG_HCN4",     "ph": 7.4, "seed": 7204, "chains": mk_homo("KCNH2_R1047L_FIN")},
        {**base, "tag": "H2_HCN4_Human_WT_pH74",       "suite": "H2_hERG_HCN4",     "ph": 7.4, "seed": 7205, "chains": mk_homo("HCN4_Human_WT")},
        {**base, "tag": "H2_HCN4_Acidosis_pH64",       "suite": "H2_hERG_HCN4",     "ph": 6.4, "seed": 7206, "chains": mk_homo("HCN4_Human_WT")},

        # --- SUITE H3: Epilepsy AIS SCN2A/SCN8A & CFTR R-Domain (Exp 12) ---
        {**base, "tag": "H3_SCN2A_Human_WT_pH74",      "suite": "H3_Epilepsy_CFTR", "ph": 7.4, "seed": 7301, "chains": mk_homo("SCN2A_Human_WT")},
        {**base, "tag": "H3_SCN2A_AIS_CK2_PKA_8pS",    "suite": "H3_Epilepsy_CFTR", "ph": 7.4, "seed": 7302, "chains": mk_homo("SCN2A_AIS_CK2_PKA_8pS")},
        {**base, "tag": "H3_SCN8A_Human_WT_pH74",      "suite": "H3_Epilepsy_CFTR", "ph": 7.4, "seed": 7303, "chains": mk_homo("SCN8A_Human_WT")},
        {**base, "tag": "H3_CFTR_RDom_Human_0pS",      "suite": "H3_Epilepsy_CFTR", "ph": 7.4, "seed": 7304, "chains": mk_homo("CFTR_RDom_Human_0pS")},
        {**base, "tag": "H3_CFTR_RDom_Human_PKA_8pS",  "suite": "H3_Epilepsy_CFTR", "ph": 7.4, "seed": 7305, "chains": mk_homo("CFTR_RDom_Human_PKA_8pS")},
        {**base, "tag": "H3_CFTR_RDom_Mouse_0pS",      "suite": "H3_Epilepsy_CFTR", "ph": 7.4, "seed": 7306, "chains": mk_homo("CFTR_RDom_Mouse_0pS")},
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
                "04_calvados2_tki_cmgc_slab_md.py",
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
        df.to_csv(RES_DIR / "calvados2_wave5_summary.csv", index=False)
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
    (RES_DIR / "wave5_batch_status.json").write_text(json.dumps(status, indent=2))

    if ordered:
        try:
            subprocess.run([sys.executable, str(ROOT / "scripts" / "05_render_wave5_figures.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            subprocess.run([sys.executable, str(ROOT / "scripts" / "06_wave5_post_calvados_synthesis.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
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

    seqs = json.loads((DATA_DIR / "calvados_wave5_sequences.json").read_text())

    if args.smoke:
        manifest = build_wave5_job_manifest(seqs, sim_ns=0.05, equil_ns=0.02, threads=args.threads)
        smoke_jobs = [j for j in manifest if j["tag"] in ("H1_SCN5A_HF_CaMKII_8pST", "H2_HCN4_Human_WT_pH74", "H3_CFTR_RDom_Human_PKA_8pS")]
        for j in smoke_jobs:
            j["tag"] = "SMOKE_" + j["tag"]
            j["save_interval_ns"] = 0.01
            j["verbose"] = True
        print("[WAVE 5 SMOKE TEST] Validating SCN5A(8pST), HCN4(+13.7e), & CFTR(PKA 8pS) stability...", flush=True)
        for job in smoke_jobs:
            res = run_wave5_job(job)
            print(
                f"  OK {res['job_tag']} | {res['n_beads']} beads ({res['whole_box_mg_mL']} mg/mL) | "
                f"{res['wall_sec']}s ({res['ns_per_hr']} ns/hr) | c_dense={res['c_dense_mg_mL']} "
                f"Kp={res['Kp_h2']}x | psi_core={res['psi_Donnan_core_mV']:+.2f} mV",
                flush=True,
            )
            # Clean up smoke files immediately so production directory stays spotless!
            for ext in ("_summary.json", "_profiles.json", "_zframes.npy"):
                p = OUT_DIR / f"{res['job_tag']}{ext}"
                if p.exists():
                    p.unlink()
        return

    manifest = build_wave5_job_manifest(seqs, sim_ns=args.sim_ns, equil_ns=args.equil_ns, threads=args.threads)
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
            print(f"[WAVE 5 QUEUED] Waiting politely at 0% CPU for active MD PIDs {competing} to finish...", flush=True)
            refresh_outputs(all_results, len(manifest), status_override="queued_waiting_for_active_md", waiting_pids=competing)
            while competing:
                time.sleep(60)
                competing = find_competing_md_pids(args.wait_pids)
            print(f"[WAVE 5 RESUMING] Competing MD finished at {datetime.now().isoformat(timespec='seconds')}. Starting 18-slab batch!", flush=True)

    print(
        f"[WAVE 5 CALVADOS-2 BATCH] {len(todo)} queued / {len(all_results)} done / {len(manifest)} total | "
        f"{args.sim_ns} ns prod + {args.equil_ns} ns equil | {args.workers} workers x {args.threads} threads",
        flush=True,
    )
    refresh_outputs(all_results, len(manifest), status_override="running")

    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as ex:
        futs = {ex.submit(run_wave5_job, job): job["tag"] for job in todo}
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
            if w["id"] == "wave05_channelome_phospho_llps":
                w["status"] = "completed"
                w["completed_at"] = led["updated_at"]
                w["modules"] = {k: "completed" for k in w.get("modules", {})}
        ledger_path.write_text(json.dumps(led, indent=2))
        subprocess.run([sys.executable, str(PROG_ROOT / "scripts" / "generate_wave_handoff.py"), "--wave", "wave05_channelome_phospho_llps"], check=False)

    print(f"=== WAVE 5 CALVADOS-2 BATCH COMPLETE ({len(all_results)}/{len(manifest)} in {(time.time()-t0)/3600:.2f} hr) ===", flush=True)


if __name__ == "__main__":
    main()
