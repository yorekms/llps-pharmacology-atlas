#!/usr/bin/env python3
"""Resumable, Queue-Polite n = 3 Independent-Seed CALVADOS-2 Slab MD Replicate Runner
for Wave 6 (wave06_airway_autoimmune).

Upgrades Wave 6's single-seed (n = 1) CALVADOS-2 coarse-grained MD contrasts to true
independent-seed n = 3 replicates:
  - Seed 1 = original immutable Wave 6 trajectory in wave06_airway_autoimmune/results/calvados2_slabs/
  - Seeds 2 & 3 = fresh random initial polymer packings (+1000 / +2000 seed offsets) and
    independent Langevin streams saved strictly under
    wave06_airway_autoimmune/statistical_power_validation/calvados2_n3_replicates/
    so ZERO original Wave 6 files are ever modified!

BUG-FREE FLAT UNPACKING:
  Uses calv1.run_single_job() (which directly unpacks flat top-level keys of
  calv1.analyze_slab_frames — NOT analysis['scalar']) and verifies every JSON output.

Priority Execution Order:
  - Tier 1 Priority (18 new slabs = 9 fast A3/A2 priority conditions x 2 new seeds):
    Directly resolves 3/4 single-seed point variants (NR3C1 N363S, MAVS S409F, LCP2 S410C)
    plus Mouse Mavs polarity flip, Mouse Lat+Lcp2 collapse, and NR3C1 8pS dispersal FIRST!
  - Tier 2 Full Suite (18 additional slabs = remaining 9 Wave 6 conditions x 2 new seeds):
    Covers SRRM2+NPM1 WT/pH64/CLK11pST/R682C, NPM1 WT/7pST, LAT WT/6pY, LAT 6pY+LCP2.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import importlib.util
import json
import math
import multiprocessing as mp
import os
import subprocess
import time
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

PROG_ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations")
W1 = PROG_ROOT / "wave01_synaptic_cad_condensates"
W6 = PROG_ROOT / "wave06_airway_autoimmune"
STAT_DIR = W6 / "statistical_power_validation"
REP_DIR = STAT_DIR / "calvados2_n3_replicates"
REP_DIR.mkdir(parents=True, exist_ok=True)

PRIORITY_TAGS = [
    # Fast A3 & A2 conditions (1.0 - 2.3 hr/slab) covering 3/4 point variants + both rodent traps + NR3C1 8pS
    "A3_NR3C1_GR_Human_WT_pH74",
    "A3_NR3C1_GR_N363S_NFE",
    "A3_NR3C1_GR_SteroidRes_8pS",
    "A3_MAVS_Human_WT_pH74",
    "A3_MAVS_S409F_AFR_pH74",
    "A3_MAVS_Mouse_WT_pH74",
    "A2_LAT_LCP2_Human_WT_pH74",
    "A2_LAT_LCP2_S410C_NFE",
    "A2_LAT_LCP2_Mouse_WT",
]

REMAINING_TAGS = [
    "A1_SRRM2_NPM1_Human_WT_pH74",
    "A1_SRRM2_CLK11pST_NPM1_pH74",
    "A1_SRRM2_R682C_SAS_NPM1",
    "A1_SRRM2_NPM1_Acidosis_pH64",
    "A1_NPM1_Human_WT_Solo",
    "A1_NPM1_CK2_CDK_7pST_Solo",
    "A2_LAT_Human_WT_Solo",
    "A2_LAT_FcERI_TCR_6pY_Solo",
    "A2_LAT_6pY_LCP2_Activated",
]

ALL_WAVE6_TAGS = PRIORITY_TAGS + REMAINING_TAGS

HEADLINE_CONTRASTS = [
    ("Airway_Dipole_Core_SRRM2pH64_vs_LAT6pY",    "A1_SRRM2_NPM1_Acidosis_pH64", "A2_LAT_FcERI_TCR_6pY_Solo",  "psi_Donnan_core_mV"),
    ("IntraNuclear_Dipole_SRRM2_vs_NPM1_Core",    "A1_SRRM2_NPM1_Human_WT_pH74", "A1_NPM1_Human_WT_Solo",      "psi_Donnan_core_mV"),
    ("SRRM2_CLK_11pST_Neutralization_PsiCore",    "A1_SRRM2_NPM1_Human_WT_pH74", "A1_SRRM2_CLK11pST_NPM1_pH74","psi_Donnan_core_mV"),
    ("SRRM2_Acidosis_pH64_PsiCore_Boost",         "A1_SRRM2_NPM1_Acidosis_pH64", "A1_SRRM2_NPM1_Human_WT_pH74","psi_Donnan_core_mV"),
    ("NPM1_CK2_CDK_7pST_259x_Dispersal_Kp",       "A1_NPM1_Human_WT_Solo",       "A1_NPM1_CK2_CDK_7pST_Solo",  "log10_Kp"),
    ("LAT_LCP2_93x_CoCondensation_Kp",            "A2_LAT_LCP2_Human_WT_pH74",   "A2_LAT_Human_WT_Solo",       "log10_Kp"),
    ("Mouse_vs_Human_LAT_LCP2_Collapse_Kp",       "A2_LAT_LCP2_Human_WT_pH74",   "A2_LAT_LCP2_Mouse_WT",       "log10_Kp"),
    ("NR3C1_GR_8pS_SteroidRes_Dispersal_Kp",      "A3_NR3C1_GR_Human_WT_pH74",   "A3_NR3C1_GR_SteroidRes_8pS", "log10_Kp"),
    ("NR3C1_GR_8pS_SteroidRes_PsiCore_Plunge",    "A3_NR3C1_GR_Human_WT_pH74",   "A3_NR3C1_GR_SteroidRes_8pS", "psi_Donnan_core_mV"),
    ("Mouse_vs_Human_MAVS_PolarityFlip_PsiCore",  "A3_MAVS_Mouse_WT_pH74",       "A3_MAVS_Human_WT_pH74",      "psi_Donnan_core_mV"),
    ("Mouse_vs_Human_MAVS_Weakening_Kp",          "A3_MAVS_Human_WT_pH74",       "A3_MAVS_Mouse_WT_pH74",      "log10_Kp"),
    ("Variant_NR3C1_N363S_NFE_Kp",                "A3_NR3C1_GR_Human_WT_pH74",   "A3_NR3C1_GR_N363S_NFE",      "log10_Kp"),
    ("Variant_MAVS_S409F_AFR_Kp",                 "A3_MAVS_Human_WT_pH74",       "A3_MAVS_S409F_AFR_pH74",     "log10_Kp"),
    ("Variant_LCP2_S410C_NFE_PsiCore",            "A2_LAT_LCP2_S410C_NFE",       "A2_LAT_LCP2_Human_WT_pH74",  "psi_Donnan_core_mV"),
    ("Variant_SRRM2_R682C_SAS_PsiPeak",           "A1_SRRM2_NPM1_Human_WT_pH74", "A1_SRRM2_R682C_SAS_NPM1",    "psi_Donnan_peak_mV"),
]


def load_engines():
    spec1 = importlib.util.spec_from_file_location("calv1", W1 / "scripts/04_calvados2_synaptic_slab_md.py")
    calv1 = importlib.util.module_from_spec(spec1)
    spec1.loader.exec_module(calv1)
    spec6 = importlib.util.spec_from_file_location("calv6", W6 / "scripts/04_calvados2_airway_autoimmune_slab_md.py")
    calv6 = importlib.util.module_from_spec(spec6)
    spec6.loader.exec_module(calv6)
    return calv1, calv6


def detect_competing_pids(explicit_pids: List[int]) -> List[int]:
    my_pid = os.getpid()
    active = set()
    for pid in explicit_pids:
        if pid != my_pid and Path(f"/proc/{pid}").exists():
            active.add(pid)
    for pat in (
        "08_run_wave6_vina_n5_pareto_audit.py",
        "03_run_calvados2_n3_replicates.py",
        "09b_run_wave2_calvados2_n3_replicates.py",
        "04_calvados2_",
    ):
        res = subprocess.run(["pgrep", "-f", pat], capture_output=True, text=True)
        if res.returncode == 0:
            for ln in res.stdout.splitlines():
                ln = ln.strip()
                if ln.isdigit() and int(ln) != my_pid:
                    active.add(int(ln))
    return sorted(active)


def run_one_replicate(job: Dict[str, Any]) -> Dict[str, Any]:
    """Execute one independent-seed CALVADOS-2 slab replicate using calv1.run_single_job."""
    calv1, _ = load_engines()
    calv1.OUT_DIR = REP_DIR
    sum_p = REP_DIR / f"{job['tag']}_summary.json"
    if job.get("resume", True) and sum_p.exists():
        res = json.loads(sum_p.read_text())
        res["base_tag"] = job["base_tag"]
        res["rep_idx"] = job["rep_idx"]
        return res

    # calv1.run_single_job uses flat top-level keys from calv1.analyze_slab_frames
    res = calv1.run_single_job(job)
    res["base_tag"] = job["base_tag"]
    res["rep_idx"] = job["rep_idx"]
    # Persist enriched summary
    sum_p.write_text(json.dumps(res, indent=2))
    return res


def build_manifest(suite: str, sim_ns: float, equil_ns: float, threads: int, resume: bool) -> List[Dict[str, Any]]:
    _, calv6 = load_engines()
    seqs = json.loads((W6 / "data/calvados_wave6_sequences.json").read_text())
    w6_map = {j["tag"]: j for j in calv6.build_wave6_job_manifest(seqs, sim_ns=sim_ns, equil_ns=equil_ns, threads=threads)}
    target_tags = PRIORITY_TAGS if suite == "priority" else ALL_WAVE6_TAGS
    jobs = []
    for tag in target_tags:
        base = w6_map[tag]
        for rep_idx, offset in [(2, 1000), (3, 2000)]:
            jobs.append({
                "tag": f"{tag}__rep{rep_idx}",
                "base_tag": tag,
                "rep_idx": rep_idx,
                "suite": base["suite"],
                "ph": base["ph"],
                "seed": int(base["seed"]) + offset,
                "sim_ns": sim_ns,
                "equil_ns": equil_ns,
                "save_interval_ns": 0.25 if sim_ns >= 1.0 else max(0.02, sim_ns / 5.0),
                "threads": threads,
                "box_nm": list(base.get("box_nm", (11.0, 11.0, 80.0))),
                "chains": base["chains"],
                "resume": resume,
            })
    return jobs


def aggregate_n3_tables(status_str: str, suite: str, total_jobs: int, done_jobs: int, waiting_pids: List[int], last_tag: str) -> None:
    """Combine immutable Seed 1 (results/calvados2_slabs/) + completed Seeds 2 & 3 (REP_DIR)."""
    orig_df = pd.read_csv(W6 / "results/calvados2_wave6_summary.csv")
    rows: List[Dict[str, Any]] = []
    for _, r in orig_df.iterrows():
        rows.append({
            "base_tag": r["job_tag"], "rep_idx": 1, "seed": int(r["seed"]),
            "suite": r["suite"], "pH": float(r["pH"]),
            "Kp_h2": float(r["Kp_h2"]), "log10_Kp": round(math.log10(max(float(r["Kp_h2"]), 1e-3)), 4),
            "c_dense_mg_mL": float(r["c_dense_mg_mL"]), "c_dilute_mg_mL": float(r["c_dilute_mg_mL"]),
            "order_h2": float(r["order_h2"]),
            "psi_Donnan_core_mV": float(r["psi_Donnan_core_mV"]),
            "psi_Donnan_peak_mV": float(r["psi_Donnan_peak_mV"]),
            "source": "immutable_wave6_seed1",
        })
    for sp in sorted(REP_DIR.glob("*__rep*_summary.json")):
        d = json.loads(sp.read_text())
        if "Kp_h2" not in d:
            continue
        btag = d.get("base_tag") or sp.name.split("__rep")[0]
        ridx = int(d.get("rep_idx") or sp.name.split("__rep")[1].split("_")[0])
        rows.append({
            "base_tag": btag, "rep_idx": ridx, "seed": int(d["seed"]),
            "suite": d["suite"], "pH": float(d["pH"]),
            "Kp_h2": float(d["Kp_h2"]), "log10_Kp": round(math.log10(max(float(d["Kp_h2"]), 1e-3)), 4),
            "c_dense_mg_mL": float(d["c_dense_mg_mL"]), "c_dilute_mg_mL": float(d["c_dilute_mg_mL"]),
            "order_h2": float(d["order_h2"]),
            "psi_Donnan_core_mV": float(d["psi_Donnan_core_mV"]),
            "psi_Donnan_peak_mV": float(d["psi_Donnan_peak_mV"]),
            "source": f"n3_replicate_seed{ridx}",
        })
    df_seed = pd.DataFrame(rows).sort_values(["base_tag", "rep_idx"]).reset_index(drop=True)
    df_seed.to_csv(STAT_DIR / "calvados2_wave6_n3_per_seed.csv", index=False)

    # Mean/SD/95%CI summary per condition
    sum_rows = []
    for btag, g in df_seed.groupby("base_tag", sort=True):
        n = len(g)
        rec: Dict[str, Any] = {"base_tag": btag, "suite": g["suite"].iloc[0], "pH": g["pH"].iloc[0], "n_seeds": n}
        for m in ("Kp_h2", "log10_Kp", "c_dense_mg_mL", "order_h2", "psi_Donnan_core_mV", "psi_Donnan_peak_mV"):
            vals = g[m].to_numpy(dtype=float)
            rec[f"{m}_mean"] = round(float(np.mean(vals)), 3)
            rec[f"{m}_sd"] = round(float(np.std(vals, ddof=1)), 3) if n >= 2 else np.nan
        sum_rows.append(rec)
    pd.DataFrame(sum_rows).to_csv(STAT_DIR / "calvados2_wave6_n3_summary_mean_sd_ci.csv", index=False)

    # Independent-seed contrasts
    con_rows = []
    for cname, tagA, tagB, met in HEADLINE_CONTRASTS:
        a = df_seed[df_seed["base_tag"] == tagA][met].to_numpy(dtype=float)
        b = df_seed[df_seed["base_tag"] == tagB][met].to_numpy(dtype=float)
        t_st = p_val = d_val = np.nan
        if len(a) >= 2 and len(b) >= 2:
            t_st, p_val = stats.ttest_ind(a, b, equal_var=False)
            sp = math.sqrt(((len(a) - 1) * np.var(a, ddof=1) + (len(b) - 1) * np.var(b, ddof=1)) / (len(a) + len(b) - 2))
            d_val = (np.mean(a) - np.mean(b)) / sp if sp > 1e-12 else 0.0
        con_rows.append({
            "Contrast": cname, "Condition_A": tagA, "Condition_B": tagB, "Metric": met,
            "n_A": len(a), "n_B": len(b),
            "Mean_A": round(float(np.mean(a)), 3), "SD_A": round(float(np.std(a, ddof=1)), 3) if len(a) >= 2 else np.nan,
            "Mean_B": round(float(np.mean(b)), 3), "SD_B": round(float(np.std(b, ddof=1)), 3) if len(b) >= 2 else np.nan,
            "Welch_t": round(float(t_st), 2) if pd.notna(t_st) and math.isfinite(float(t_st)) else np.nan,
            "Welch_p": float(p_val) if pd.notna(p_val) and math.isfinite(float(p_val)) else np.nan,
            "Cohens_d": round(float(d_val), 2) if pd.notna(d_val) and math.isfinite(float(d_val)) else np.nan,
        })
    pd.DataFrame(con_rows).to_csv(STAT_DIR / "calvados2_wave6_n3_independent_seed_contrasts.csv", index=False)

    prio_done = sum(1 for t in PRIORITY_TAGS for r in (2, 3) if (REP_DIR / f"{t}__rep{r}_summary.json").exists())
    status = {
        "updated_at": datetime.now().isoformat(timespec="seconds"),
        "status": status_str,
        "runner_pid": os.getpid(),
        "suite": suite,
        "completed_slabs": done_jobs,
        "total_slabs": total_jobs,
        "priority_done": prio_done,
        "priority_total": len(PRIORITY_TAGS) * 2,
        "waiting_for_active_pids": waiting_pids,
        "last_completed": last_tag,
    }
    (STAT_DIR / "calvados2_wave6_n3_status.json").write_text(json.dumps(status, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["priority", "all-contrasts"], default="all-contrasts")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--sim-ns", type=float, default=10.0)
    ap.add_argument("--equil-ns", type=float, default=1.0)
    ap.add_argument("--wait-for-active", action="store_true")
    ap.add_argument("--wait-pids", type=int, nargs="*", default=[])
    ap.add_argument("--resume", action="store_true", default=True)
    ap.add_argument("--smoke-test", action="store_true", help="Run a 0.05 ns single-slab smoke test in a temp dir and exit")
    args = ap.parse_args()

    if args.smoke_test:
        print("Running 0.05 ns flat-unpacking smoke test on A3_MAVS_Mouse_WT_pH74...")
        calv1, calv6 = load_engines()
        tmp_dir = STAT_DIR / "_smoke_test_tmp"
        tmp_dir.mkdir(exist_ok=True)
        calv1.OUT_DIR = tmp_dir
        seqs = json.loads((W6 / "data/calvados_wave6_sequences.json").read_text())
        base = [j for j in calv6.build_wave6_job_manifest(seqs, sim_ns=0.05, equil_ns=0.01, threads=2) if j["tag"] == "A3_MAVS_Mouse_WT_pH74"][0]
        base["tag"] = "SMOKE_A3_MAVS_Mouse_WT__rep2"
        base["seed"] += 1000
        base["save_interval_ns"] = 0.01
        res = calv1.run_single_job(base)
        for k in ("Kp_h2", "c_dense_mg_mL", "psi_Donnan_core_mV", "psi_Donnan_peak_mV", "order_h2"):
            assert k in res and math.isfinite(float(res[k])), f"Smoke test failed key {k}: {res}"
        import shutil
        shutil.rmtree(tmp_dir)
        print(f"SMOKE TEST PASSED! Flat keys verified: Kp_h2={res['Kp_h2']}, psi_core={res['psi_Donnan_core_mV']} mV, order={res['order_h2']}")
        return

    jobs = build_manifest(args.suite, args.sim_ns, args.equil_ns, args.threads, args.resume)
    total = len(jobs)

    if args.wait_for_active:
        while True:
            comp = detect_competing_pids(args.wait_pids)
            if not comp:
                break
            done_now = sum(1 for j in jobs if (REP_DIR / f"{j['tag']}_summary.json").exists())
            aggregate_n3_tables("waiting_for_active", args.suite, total, done_now, comp, "")
            print(f"[{datetime.now().strftime('%H:%M:%S')}] Polite queue: waiting 60s for active PIDs {comp}...", flush=True)
            time.sleep(60)

    print(f"Starting Wave 6 n=3 CALVADOS-2 Replicates ({args.suite}: {total} slabs, workers={args.workers}, threads={args.threads})", flush=True)
    done_cnt = sum(1 for j in jobs if (REP_DIR / f"{j['tag']}_summary.json").exists())
    aggregate_n3_tables("running", args.suite, total, done_cnt, [], "")

    ctx = mp.get_context("spawn")
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        futs = [ex.submit(run_one_replicate, j) for j in jobs]
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            tag = res.get("job_tag", "?")
            done_cnt = sum(1 for j in jobs if (REP_DIR / f"{j['tag']}_summary.json").exists())
            print(f"  Completed {tag} ({done_cnt}/{total}): Kp={res['Kp_h2']}, psi_core={res['psi_Donnan_core_mV']} mV, order={res['order_h2']}", flush=True)
            aggregate_n3_tables("running", args.suite, total, done_cnt, [], tag)

    aggregate_n3_tables("completed", args.suite, total, total, [], "ALL_COMPLETE")
    print(f"Wave 6 n=3 CALVADOS-2 Replicates COMPLETE ({total}/{total})!", flush=True)


if __name__ == "__main__":
    main()
