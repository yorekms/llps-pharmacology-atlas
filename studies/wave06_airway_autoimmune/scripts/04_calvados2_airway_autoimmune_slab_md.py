#!/usr/bin/env python3
"""Wave 6 / Module 6D: Exact Coarse-Grained CALVADOS-2 OpenMM Slab MD Batch
for Chronic Airway, Mast-Cell & Autoimmune Condensates (`SRRM2`, `NPM1`, `LAT`,
`LCP2/SLP-76`, `NR3C1/GR`, `MAVS` — Final Wave 6 of the 6-Wave Program!).

18-slab production matrix (10.0 ns prod + 1.0 ns equil = 198.0 ns total MD):
  - Suite A1 (6 slabs — Nuclear Speckle SRRM2 + Nucleolar NPM1 Coacervation for MTX-Glu1..5 & HCQ):
      1. A1_SRRM2_NPM1_Human_WT_pH74     (3 SRRM2 + 14 NPM1 = 3,290 beads, +104e cationic speckle coacervate!)
      2. A1_SRRM2_NPM1_Acidosis_pH64     (inflamed RA synovium / airway acidosis pH 6.4)
      3. A1_SRRM2_CLK11pST_NPM1_pH74     (CLK/SRPK 11pST phosphorylated SRRM2 + NPM1 coacervate)
      4. A1_SRRM2_R682C_SAS_NPM1         (gnomAD 1.49% SAS Arg->Cys variant in RS-repeat + NPM1)
      5. A1_NPM1_Human_WT_Solo           (Paper 2 nucleolar acidic benchmark -17.1e, 18 chains)
      6. A1_NPM1_CK2_CDK_7pST_Solo       (CK2/CDK1 7pST hyper-anionic -30.8e dispersal switch)
  - Suite A2 (6 slabs — Mast-Cell FcεRI & TCR Immune-Synapse LAT + LCP2 for Cromolyn & DMARDs):
      7. A2_LAT_Human_WT_Solo            (Su et al. Science 2016 basal cytoplasmic IDR -23.6e)
      8. A2_LAT_FcERI_TCR_6pY_Solo       (activated mast-cell Syk / T-cell ZAP-70 6pY -> -35.3e!)
      9. A2_LAT_LCP2_Human_WT_pH74       (heterotypic 6 LAT + 5 LCP2/SLP-76 basal immune synapse)
     10. A2_LAT_6pY_LCP2_Activated       (activated 6 LAT-6pY + 5 LCP2 immune synapse!)
     11. A2_LAT_LCP2_S410C_NFE           (gnomAD 1.89% NFE LCP2 p.S410C deleting verified pS410!)
     12. A2_LAT_LCP2_Mouse_WT            (Mouse Lat -31.3e / 0.46% His + Mouse Lcp2 preclinical control)
  - Suite A3 (6 slabs — Airway Steroid-Resistance NR3C1/GR & Innate MAVS for Montelukast & ICS):
     13. A3_NR3C1_GR_Human_WT_pH74       (basal glucocorticoid receptor AF-1 NTD -16.1e)
     14. A3_NR3C1_GR_SteroidRes_8pS      (steroid-resistant asthma p38/JNK/CDK 8pS -> -31.7e!)
     15. A3_NR3C1_GR_N363S_NFE           (gnomAD 3.34% NFE rs56149945 steroid-hypersensitivity allele!)
     16. A3_MAVS_Human_WT_pH74           (human innate airway antiviral/lupus IDR -10.0e)
     17. A3_MAVS_S409F_AFR_pH74          (gnomAD 37.47% AFR rs7269320 Phe sticker +1 to pS408!)
     18. A3_MAVS_Mouse_WT_pH74           (Mouse Mavs +1.22e OPPOSITE-POLARITY preclinical trap!)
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

ROOT = PROG_ROOT / "wave06_airway_autoimmune"
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
OUT_DIR = RES_DIR / "calvados2_slabs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_wave6_job(job: Dict) -> Dict:
    calv_engine.OUT_DIR = OUT_DIR
    return calv_engine.run_single_job(job)


def build_wave6_job_manifest(seqs: Dict[str, Dict], sim_ns: float = 10.0, equil_ns: float = 1.0, threads: int = 4) -> List[Dict]:
    def seq_of(key: str) -> str:
        return calv_engine.apply_phospho(seqs[key]["seq"], seqs[key]["phospho_0idx"])

    def mk_homo(key: str, target_beads: int = 3200) -> List[Tuple[str, str]]:
        s = seq_of(key)
        n_ch = max(8, int(round(target_beads / len(s))))
        return [(key, s)] * n_ch

    def mk_hetero(key1: str, n1: int, key2: str, n2: int) -> List[Tuple[str, str]]:
        return [(key1, seq_of(key1))] * n1 + [(key2, seq_of(key2))] * n2

    base = {"sim_ns": sim_ns, "equil_ns": equil_ns, "threads": threads, "save_interval_ns": 0.25}
    return [
        # --- SUITE A1: Nuclear Speckle SRRM2 + Nucleolar NPM1 (MTX-Glu1..5 & HCQ) ---
        {**base, "tag": "A1_SRRM2_NPM1_Human_WT_pH74",  "suite": "A1_Speckle_Nucleolus", "ph": 7.4, "seed": 8101,
         "chains": mk_hetero("SRRM2_Human_WT", 3, "NPM1_Human_WT", 14)},
        {**base, "tag": "A1_SRRM2_NPM1_Acidosis_pH64",  "suite": "A1_Speckle_Nucleolus", "ph": 6.4, "seed": 8102,
         "chains": mk_hetero("SRRM2_Human_WT", 3, "NPM1_Human_WT", 14)},
        {**base, "tag": "A1_SRRM2_CLK11pST_NPM1_pH74",  "suite": "A1_Speckle_Nucleolus", "ph": 7.4, "seed": 8103,
         "chains": mk_hetero("SRRM2_CLK_11pST", 3, "NPM1_Human_WT", 14)},
        {**base, "tag": "A1_SRRM2_R682C_SAS_NPM1",      "suite": "A1_Speckle_Nucleolus", "ph": 7.4, "seed": 8104,
         "chains": mk_hetero("SRRM2_R682C_SAS", 3, "NPM1_Human_WT", 14)},
        {**base, "tag": "A1_NPM1_Human_WT_Solo",        "suite": "A1_Speckle_Nucleolus", "ph": 7.4, "seed": 8105,
         "chains": mk_homo("NPM1_Human_WT")},
        {**base, "tag": "A1_NPM1_CK2_CDK_7pST_Solo",    "suite": "A1_Speckle_Nucleolus", "ph": 7.4, "seed": 8106,
         "chains": mk_homo("NPM1_CK2_CDK_7pST")},

        # --- SUITE A2: Mast-Cell FcεRI & TCR LAT + LCP2 Immune Synapse (Cromolyn & DMARDs) ---
        {**base, "tag": "A2_LAT_Human_WT_Solo",         "suite": "A2_MastCell_LAT_LCP2", "ph": 7.4, "seed": 8201,
         "chains": mk_homo("LAT_Human_WT")},
        {**base, "tag": "A2_LAT_FcERI_TCR_6pY_Solo",    "suite": "A2_MastCell_LAT_LCP2", "ph": 7.4, "seed": 8202,
         "chains": mk_homo("LAT_FcERI_TCR_6pY")},
        {**base, "tag": "A2_LAT_LCP2_Human_WT_pH74",    "suite": "A2_MastCell_LAT_LCP2", "ph": 7.4, "seed": 8203,
         "chains": mk_hetero("LAT_Human_WT", 6, "LCP2_Human_WT", 5)},
        {**base, "tag": "A2_LAT_6pY_LCP2_Activated",    "suite": "A2_MastCell_LAT_LCP2", "ph": 7.4, "seed": 8204,
         "chains": mk_hetero("LAT_FcERI_TCR_6pY", 6, "LCP2_Human_WT", 5)},
        {**base, "tag": "A2_LAT_LCP2_S410C_NFE",        "suite": "A2_MastCell_LAT_LCP2", "ph": 7.4, "seed": 8205,
         "chains": mk_hetero("LAT_Human_WT", 6, "LCP2_S410C_NFE", 5)},
        {**base, "tag": "A2_LAT_LCP2_Mouse_WT",         "suite": "A2_MastCell_LAT_LCP2", "ph": 7.4, "seed": 8206,
         "chains": mk_hetero("LAT_Mouse_WT", 6, "LCP2_Mouse_WT", 5)},

        # --- SUITE A3: Airway Steroid-Resistance NR3C1/GR & Innate MAVS (Montelukast & ICS) ---
        {**base, "tag": "A3_NR3C1_GR_Human_WT_pH74",    "suite": "A3_Airway_GR_MAVS",    "ph": 7.4, "seed": 8301,
         "chains": mk_homo("NR3C1_Human_WT")},
        {**base, "tag": "A3_NR3C1_GR_SteroidRes_8pS",   "suite": "A3_Airway_GR_MAVS",    "ph": 7.4, "seed": 8302,
         "chains": mk_homo("NR3C1_SteroidRes_8pS")},
        {**base, "tag": "A3_NR3C1_GR_N363S_NFE",        "suite": "A3_Airway_GR_MAVS",    "ph": 7.4, "seed": 8303,
         "chains": mk_homo("NR3C1_N363S_NFE")},
        {**base, "tag": "A3_MAVS_Human_WT_pH74",        "suite": "A3_Airway_GR_MAVS",    "ph": 7.4, "seed": 8304,
         "chains": mk_homo("MAVS_Human_WT")},
        {**base, "tag": "A3_MAVS_S409F_AFR_pH74",       "suite": "A3_Airway_GR_MAVS",    "ph": 7.4, "seed": 8305,
         "chains": mk_homo("MAVS_S409F_AFR")},
        {**base, "tag": "A3_MAVS_Mouse_WT_pH74",        "suite": "A3_Airway_GR_MAVS",    "ph": 7.4, "seed": 8306,
         "chains": mk_homo("MAVS_Mouse_WT")},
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
                "04_calvados2_channelome_slab_md.py",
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
        df.to_csv(RES_DIR / "calvados2_wave6_summary.csv", index=False)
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
    (RES_DIR / "wave6_batch_status.json").write_text(json.dumps(status, indent=2))

    if ordered:
        try:
            subprocess.run([sys.executable, str(ROOT / "scripts" / "05_render_wave6_figures.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            subprocess.run([sys.executable, str(ROOT / "scripts" / "06_wave6_post_calvados_synthesis.py")], check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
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

    seqs = json.loads((DATA_DIR / "calvados_wave6_sequences.json").read_text())

    if args.smoke:
        manifest = build_wave6_job_manifest(seqs, sim_ns=0.05, equil_ns=0.02, threads=args.threads)
        smoke_jobs = [j for j in manifest if j["tag"] in (
            "A1_SRRM2_NPM1_Human_WT_pH74",
            "A2_LAT_6pY_LCP2_Activated",
            "A3_MAVS_Mouse_WT_pH74",
        )]
        for j in smoke_jobs:
            j["tag"] = "SMOKE_" + j["tag"]
            j["save_interval_ns"] = 0.01
            j["verbose"] = True
        print("[WAVE 6 SMOKE TEST] Validating SRRM2+NPM1 Coacervate, LAT(6pY)+LCP2, & Mouse Mavs (+1.2e)...", flush=True)
        for job in smoke_jobs:
            res = run_wave6_job(job)
            print(
                f"  OK {res['job_tag']} | {res['n_beads']} beads ({res['whole_box_mg_mL']} mg/mL) | "
                f"{res['wall_sec']}s ({res['ns_per_hr']} ns/hr) | c_dense={res['c_dense_mg_mL']} "
                f"Kp={res['Kp_h2']}x | psi_core={res['psi_Donnan_core_mV']:+.2f} mV",
                flush=True,
            )
            for ext in ("_summary.json", "_profiles.json", "_zframes.npy"):
                p = OUT_DIR / f"{res['job_tag']}{ext}"
                if p.exists():
                    p.unlink()
        return

    manifest = build_wave6_job_manifest(seqs, sim_ns=args.sim_ns, equil_ns=args.equil_ns, threads=args.threads)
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
            print(f"[WAVE 6 QUEUED] Waiting politely at 0% CPU for active MD PIDs {competing} to finish...", flush=True)
            refresh_outputs(all_results, len(manifest), status_override="queued_waiting_for_active_md", waiting_pids=competing)
            while competing:
                time.sleep(60)
                competing = find_competing_md_pids(args.wait_pids)
            print(f"[WAVE 6 RESUMING] Competing MD finished at {datetime.now().isoformat(timespec='seconds')}. Starting 18-slab batch!", flush=True)

    print(
        f"[WAVE 6 CALVADOS-2 BATCH] {len(todo)} queued / {len(all_results)} done / {len(manifest)} total | "
        f"{args.sim_ns} ns prod + {args.equil_ns} ns equil | {args.workers} workers x {args.threads} threads",
        flush=True,
    )
    refresh_outputs(all_results, len(manifest), status_override="running")

    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as ex:
        futs = {ex.submit(run_wave6_job, job): job["tag"] for job in todo}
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
            if w["id"] == "wave06_airway_autoimmune":
                w["status"] = "completed"
                w["completed_at"] = led["updated_at"]
                w["modules"] = {k: "completed" for k in w.get("modules", {})}
        ledger_path.write_text(json.dumps(led, indent=2))
        subprocess.run([sys.executable, str(PROG_ROOT / "scripts" / "generate_wave_handoff.py"), "--wave", "wave06_airway_autoimmune"], check=False)

    print(f"=== WAVE 6 CALVADOS-2 BATCH COMPLETE ({len(all_results)}/{len(manifest)} in {(time.time()-t0)/3600:.2f} hr) ===", flush=True)


if __name__ == "__main__":
    main()
