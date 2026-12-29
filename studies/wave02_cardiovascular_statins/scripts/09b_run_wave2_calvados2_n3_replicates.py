#!/usr/bin/env python3
"""Resumable, Queue-Polite n = 3 Independent-Seed CALVADOS-2 Slab MD Replicate Runner
for Wave 2 (wave02_cv_arb_bb_statin).

Upgrades Wave 2's single-seed (n = 1, 5-block trajectory SEM) CALVADOS-2 coarse-grained
MD contrasts to true independent-seed n = 3 replicates:
  - Seed 1 = original immutable Wave 2 trajectory in wave02_cv_arb_bb_statin/results/calvados2_slabs/
  - Seeds 2 & 3 = fresh random initial polymer packings (+1000 / +2000 seed offsets) and
    independent Langevin streams saved strictly under
    wave02_cv_arb_bb_statin/statistical_power_validation/calvados2_n3_replicates/
    so ZERO original Wave 2 files are ever modified!

Priority Execution Order:
  - Tier 1 Priority (16 new slabs = 8 conditions x 2 new seeds): Covers the 1 underpowered
    (p = 0.157) contrast + all 4 borderline (0.01 < p < 0.05) contrasts FIRST:
      C1_AKAP5_PDE4D_Human_WT, C1_AKAP5_E314K_AFR_PDE4D, C1_AKAP5_G291R_EAS_PDE4D,
      C1_AKAP5_PDE4D_Ischemia_pH64, C3_HMGCR_Human_WT, C3_HMGCR_Mouse_WT,
      C2_CACNA1C_Human_WT_pH74, C2_CACNA1C_R1972S_AMR_pH74
  - Tier 2 Full Suite (20 additional slabs = remaining 10 Wave 2 conditions x 2 new seeds):
    Upgrades ALL 18/18 Wave 2 slabs to full n = 3 independent seeds (36 new slabs total = 396 ns new MD).

Polite Queue Guard (--wait-for-active):
  Polls every 60 s at 0% CPU until ALL other active/queued CALVADOS-2 batches finish
  (including Wave 1 n=3 replicates `03_run_calvados2_n3_replicates.py`, Wave 3 nuclear
  receptor slabs `04_calvados2_nr_slab_md.py`, or any explicitly specified --wait-pids).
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
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import openmm as mm
from openmm import unit
import pandas as pd
from scipy import stats

PROG_ROOT = Path("/home/yorekms/.gemini/antigravity/scratch/llps-pragmatic-simulations")
W1 = PROG_ROOT / "wave01_synaptic_cad_condensates"
W2 = PROG_ROOT / "wave02_cv_arb_bb_statin"
STAT_DIR = W2 / "statistical_power_validation"
REP_DIR = STAT_DIR / "calvados2_n3_replicates"
REP_DIR.mkdir(parents=True, exist_ok=True)

PRIORITY_TAGS = [
    "C1_AKAP5_PDE4D_Human_WT",
    "C1_AKAP5_E314K_AFR_PDE4D",
    "C1_AKAP5_G291R_EAS_PDE4D",
    "C1_AKAP5_PDE4D_Ischemia_pH64",
    "C3_HMGCR_Human_WT",
    "C3_HMGCR_Mouse_WT",
    "C2_CACNA1C_Human_WT_pH74",
    "C2_CACNA1C_R1972S_AMR_pH74",
]

REMAINING_TAGS = [
    "C1_AKAP5_Human_WT_Solo",
    "C1_PDE4D_Human_WT_Solo",
    "C1_AKAP5_R188Q_AFR_PDE4D",
    "C1_AKAP5_PDE4D_Mouse_WT",
    "C2_CACNA1C_Phospho_3pS",
    "C2_CACNA1C_G1841R_AFR_pH64",
    "C2_CACNA1C_Mouse_WT_pH74",
    "C3_RYR2_Human_WT_pH74",
    "C3_RYR2_Human_HF_6pS",
    "C3_RYR2_Mouse_WT_pH74",
]

ALL_WAVE2_TAGS = PRIORITY_TAGS + REMAINING_TAGS

HEADLINE_CONTRASTS = [
    ("Dyad_Dipole_PDE4D_vs_AKAP5", "C1_PDE4D_Human_WT_Solo", "C1_AKAP5_Human_WT_Solo", "psi_Donnan_core_mV"),
    ("Dyad_Dipole_PDE4D_vs_RYR2_HF6pS", "C1_PDE4D_Human_WT_Solo", "C3_RYR2_Human_HF_6pS", "psi_Donnan_core_mV"),
    ("RYR2_HF_6pS_Donnan_Collapse", "C3_RYR2_Human_WT_pH74", "C3_RYR2_Human_HF_6pS", "psi_Donnan_core_mV"),
    ("Ischemia_pH64_Dyad_Order_Lock", "C1_AKAP5_PDE4D_Ischemia_pH64", "C1_AKAP5_PDE4D_Human_WT", "order_h2"),
    ("Ischemia_pH64_Dyad_Density_Surge", "C1_AKAP5_PDE4D_Ischemia_pH64", "C1_AKAP5_PDE4D_Human_WT", "c_dense_mg_mL"),
    ("Mouse_AKAP150_vs_Human_Dyad_Kp", "C1_AKAP5_PDE4D_Human_WT", "C1_AKAP5_PDE4D_Mouse_WT", "log10_Kp"),
    ("Mouse_AKAP150_vs_Human_Dyad_Psi", "C1_AKAP5_PDE4D_Human_WT", "C1_AKAP5_PDE4D_Mouse_WT", "psi_Donnan_core_mV"),
    ("Mouse_vs_Human_CACNA1C_PsiFlip", "C2_CACNA1C_Human_WT_pH74", "C2_CACNA1C_Mouse_WT_pH74", "psi_Donnan_core_mV"),
    ("Mouse_vs_Human_HMGCR_Kp", "C3_HMGCR_Human_WT", "C3_HMGCR_Mouse_WT", "log10_Kp"),
    ("AKAP5_E314K_AFR_PsiPeak_Flip", "C1_AKAP5_E314K_AFR_PDE4D", "C1_AKAP5_PDE4D_Human_WT", "psi_Donnan_peak_mV"),
    ("AKAP5_E314K_AFR_PsiCore_Shift", "C1_AKAP5_E314K_AFR_PDE4D", "C1_AKAP5_PDE4D_Human_WT", "psi_Donnan_core_mV"),
    ("AKAP5_E314K_AFR_Order_Lock", "C1_AKAP5_E314K_AFR_PDE4D", "C1_AKAP5_PDE4D_Human_WT", "order_h2"),
    ("AKAP5_G291R_EAS_Total_Kp", "C1_AKAP5_PDE4D_Human_WT", "C1_AKAP5_G291R_EAS_PDE4D", "log10_Kp"),
    ("AKAP5_R188Q_AFR_Compaction", "C1_AKAP5_R188Q_AFR_PDE4D", "C1_AKAP5_PDE4D_Human_WT", "c_dense_mg_mL"),
    ("CACNA1C_PKA_3pS_PsiSwitch", "C2_CACNA1C_Human_WT_pH74", "C2_CACNA1C_Phospho_3pS", "psi_Donnan_core_mV"),
    ("CACNA1C_G1841R_AFR_pH64_Surge", "C2_CACNA1C_G1841R_AFR_pH64", "C2_CACNA1C_Human_WT_pH74", "psi_Donnan_core_mV"),
    ("CACNA1C_R1972S_AMR_Compaction", "C2_CACNA1C_R1972S_AMR_pH74", "C2_CACNA1C_Human_WT_pH74", "c_dense_mg_mL"),
]


def load_engines():
    spec1 = importlib.util.spec_from_file_location("calv1", W1 / "scripts/04_calvados2_synaptic_slab_md.py")
    calv1 = importlib.util.module_from_spec(spec1)
    spec1.loader.exec_module(calv1)
    spec2 = importlib.util.spec_from_file_location("calv2", W2 / "scripts/04_calvados2_cv_slab_md.py")
    calv2 = importlib.util.module_from_spec(spec2)
    spec2.loader.exec_module(calv2)
    return calv1, calv2


def detect_other_active_calvados_pids(explicit_pids: List[int]) -> List[int]:
    my_pid = os.getpid()
    active = set()
    for pid in explicit_pids:
        if pid == my_pid:
            continue
        if Path(f"/proc/{pid}").exists():
            active.add(pid)
    # Also dynamically check any competing CALVADOS-2 batch runners (Wave 1 n=3, Wave 3+, etc.)
    for pattern in (
        "03_run_calvados2_n3_replicates.py",
        "04_calvados2_nr_slab_md.py",
        "04_calvados2_cv_slab_md.py",
        "04_calvados2_synaptic_slab_md.py",
    ):
        res = subprocess.run(["pgrep", "-f", pattern], capture_output=True, text=True)
        if res.returncode == 0:
            for ln in res.stdout.splitlines():
                ln = ln.strip()
                if ln.isdigit() and int(ln) != my_pid:
                    active.add(int(ln))
    return sorted(active)


def build_replicate_manifest(suite: str, sim_ns: float, equil_ns: float, threads: int) -> List[Dict[str, Any]]:
    _, calv2 = load_engines()
    seqs = json.loads((W2 / "data/calvados_wave2_sequences.json").read_text())
    w2_map = {j["tag"]: j for j in calv2.build_wave2_job_manifest(seqs, sim_ns=sim_ns, equil_ns=equil_ns, threads=threads)}
    target_tags = PRIORITY_TAGS if suite == "priority" else ALL_WAVE2_TAGS
    jobs = []
    for tag in target_tags:
        base = w2_map[tag]
        for rep_idx, offset in [(2, 1000), (3, 2000)]:
            jobs.append({
                "base_tag": tag,
                "rep_tag": f"{tag}__rep{rep_idx}",
                "rep_idx": rep_idx,
                "suite": base["suite"],
                "ph": base["ph"],
                "seed": int(base["seed"]) + offset,
                "sim_ns": sim_ns,
                "equil_ns": equil_ns,
                "save_interval_ns": 0.25,
                "threads": threads,
                "box_nm": list(base.get("box_nm", (11.0, 11.0, 80.0))),
                "chains": base["chains"],
            })
    return jobs


def run_replicate_job(job: Dict[str, Any]) -> Dict[str, Any]:
    calv1, _ = load_engines()
    rep_tag = job["rep_tag"]
    ph = job["ph"]
    sim_ns = job["sim_ns"]
    equil_ns = job["equil_ns"]
    save_interval_ns = job["save_interval_ns"]
    threads = job["threads"]
    seed = job["seed"]
    box_nm = tuple(job["box_nm"])
    chains = job["chains"]

    t0 = time.time()
    system, init_pos, meta = calv1.build_calvados2_slab_system(chains, box_nm=box_nm, ph=ph, seed=seed)

    dt_ps = 0.01
    integrator = mm.LangevinMiddleIntegrator(meta["temp_k"] * unit.kelvin, 0.01 / unit.picosecond, dt_ps * unit.picosecond)
    integrator.setRandomNumberSeed(seed)
    platform = mm.Platform.getPlatformByName("CPU")
    ctx = mm.Context(system, integrator, platform, {"Threads": str(threads)})
    ctx.setPositions(init_pos * unit.nanometer)

    mm.LocalEnergyMinimizer.minimize(ctx, 10.0 * unit.kilojoule_per_mole / unit.nanometer, 300)
    ctx.setVelocitiesToTemperature(meta["temp_k"] * unit.kelvin, seed)

    integrator.setStepSize(0.002 * unit.picosecond)
    ctx.setParameter("k_pull", 0.008)
    integrator.step(1000)

    integrator.setStepSize(dt_ps * unit.picosecond)
    equil_steps = int(round(equil_ns * 1000.0 / dt_ps))
    if equil_steps > 0:
        pull_steps = max(1000, int(0.5 * equil_steps))
        ctx.setParameter("k_pull", 0.008)
        integrator.step(pull_steps)
        ctx.setParameter("k_pull", 0.0)
        integrator.step(max(0, equil_steps - pull_steps))
    else:
        ctx.setParameter("k_pull", 0.0)

    steps_per_frame = max(100, int(round(save_interval_ns * 1000.0 / dt_ps)))
    n_frames = max(4, int(round(sim_ns / save_interval_ns)))
    lz = box_nm[2]
    masses = meta["masses"]
    z_frames = np.zeros((n_frames, meta["n_beads"]), dtype=np.float32)

    t_prod0 = time.time()
    for fi in range(n_frames):
        integrator.step(steps_per_frame)
        pos_nm = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        z_frames[fi] = calv1.center_slab_z(pos_nm[:, 2], masses, lz).astype(np.float32)

    prod_sec = time.time() - t_prod0
    total_sec = time.time() - t0
    ns_per_hr = sim_ns / max(1e-6, prod_sec / 3600.0)
    analysis = calv1.analyze_slab_frames(z_frames, meta)

    result = {
        "base_tag": job["base_tag"],
        "rep_tag": rep_tag,
        "rep_idx": job["rep_idx"],
        "suite": job["suite"],
        "pH": ph,
        "sim_ns": sim_ns,
        "equil_ns": equil_ns,
        "n_chains": meta["n_chains"],
        "n_beads": meta["n_beads"],
        "n_charged": meta["n_charged"],
        "whole_box_mg_mL": meta["whole_box_mg_mL"],
        "net_charge_per_chain": meta["net_charge_per_chain"],
        "threads": threads,
        "seed": seed,
        "wall_sec": round(total_sec, 1),
        "ns_per_hr": round(ns_per_hr, 2),
        "completed_at": datetime.now().isoformat(timespec="seconds"),
        **analysis["scalar"],
    }
    np.save(REP_DIR / f"{rep_tag}_zframes.npy", z_frames)
    (REP_DIR / f"{rep_tag}_profiles.json").write_text(json.dumps(analysis["profiles"]))
    (REP_DIR / f"{rep_tag}_summary.json").write_text(json.dumps(result, indent=2))
    return result


def aggregate_replicates() -> None:
    """Combine immutable Wave 2 Seed-1 summaries with completed Seeds 2 & 3 into n=3 Mean/SD/95% CI & Welch contrasts."""
    seed1_df = pd.read_csv(W2 / "results/calvados2_wave2_summary.csv")
    rows = []
    for _, r in seed1_df.iterrows():
        rows.append({
            "base_tag": r["job_tag"], "rep_tag": f"{r['job_tag']}__rep1", "rep_idx": 1,
            "suite": r["suite"], "pH": r["pH"], "seed": int(r["seed"]),
            "order_h2": float(r["order_h2"]), "c_dense_mg_mL": float(r["c_dense_mg_mL"]),
            "c_dilute_mg_mL": float(r["c_dilute_mg_mL"]), "Kp_h2": float(r["Kp_h2"]),
            "log10_Kp": round(math.log10(max(float(r["Kp_h2"]), 1e-3)), 4),
            "psi_Donnan_core_mV": float(r["psi_Donnan_core_mV"]),
            "psi_Donnan_peak_mV": float(r["psi_Donnan_peak_mV"]),
        })
    for sf in sorted(REP_DIR.glob("*_summary.json")):
        d = json.loads(sf.read_text())
        rows.append({
            "base_tag": d["base_tag"], "rep_tag": d["rep_tag"], "rep_idx": int(d["rep_idx"]),
            "suite": d["suite"], "pH": d["pH"], "seed": int(d["seed"]),
            "order_h2": float(d["order_h2"]), "c_dense_mg_mL": float(d["c_dense_mg_mL"]),
            "c_dilute_mg_mL": float(d["c_dilute_mg_mL"]), "Kp_h2": float(d["Kp_h2"]),
            "log10_Kp": round(math.log10(max(float(d["Kp_h2"]), 1e-3)), 4),
            "psi_Donnan_core_mV": float(d["psi_Donnan_core_mV"]),
            "psi_Donnan_peak_mV": float(d["psi_Donnan_peak_mV"]),
        })
    df_all = pd.DataFrame(rows).sort_values(["base_tag", "rep_idx"]).reset_index(drop=True)
    df_all.to_csv(STAT_DIR / "calvados2_wave2_n3_per_seed.csv", index=False)

    sum_rows = []
    for btag, g in df_all.groupby("base_tag"):
        n = len(g)
        t_c = float(stats.t.ppf(0.975, df=n - 1)) if n >= 2 else float("nan")
        entry = {"base_tag": btag, "suite": g["suite"].iloc[0], "pH": g["pH"].iloc[0], "n_seeds": n}
        for col in ("Kp_h2", "log10_Kp", "c_dense_mg_mL", "psi_Donnan_core_mV", "psi_Donnan_peak_mV", "order_h2"):
            v = g[col].to_numpy(dtype=float)
            sd = float(np.std(v, ddof=1)) if n >= 2 else float("nan")
            entry[f"{col}_mean"] = round(float(np.mean(v)), 3)
            entry[f"{col}_sd"] = round(sd, 3) if not math.isnan(sd) else np.nan
            entry[f"{col}_95CI"] = round(t_c * sd / math.sqrt(n), 3) if n >= 2 else np.nan
        sum_rows.append(entry)
    pd.DataFrame(sum_rows).to_csv(STAT_DIR / "calvados2_wave2_n3_summary_mean_sd_ci.csv", index=False)

    c_rows = []
    for cname, tA, tB, metric in HEADLINE_CONTRASTS:
        a = df_all[df_all["base_tag"] == tA][metric].to_numpy(dtype=float)
        b = df_all[df_all["base_tag"] == tB][metric].to_numpy(dtype=float)
        if len(a) >= 2 and len(b) >= 2:
            ts, pv = stats.ttest_ind(a, b, equal_var=False)
            sp = math.sqrt(((len(a) - 1) * np.var(a, ddof=1) + (len(b) - 1) * np.var(b, ddof=1)) / (len(a) + len(b) - 2))
            d = float((np.mean(a) - np.mean(b)) / sp) if sp > 1e-12 else float("inf")
        else:
            ts, pv, d = np.nan, np.nan, np.nan
        c_rows.append({
            "Contrast": cname, "Condition_A": tA, "Condition_B": tB, "Metric": metric,
            "n_A": len(a), "n_B": len(b),
            "Mean_A": round(float(np.mean(a)), 3), "SD_A": round(float(np.std(a, ddof=1)), 3) if len(a) >= 2 else np.nan,
            "Mean_B": round(float(np.mean(b)), 3), "SD_B": round(float(np.std(b, ddof=1)), 3) if len(b) >= 2 else np.nan,
            "Welch_t": round(float(ts), 2) if not np.isnan(ts) else np.nan,
            "Welch_p": float(pv) if not np.isnan(pv) else np.nan,
            "Cohens_d": round(d, 2) if not np.isnan(d) else np.nan,
        })
    pd.DataFrame(c_rows).to_csv(STAT_DIR / "calvados2_wave2_n3_independent_seed_contrasts.csv", index=False)


def write_status(status: str, suite: str, done: int, total: int, prio_done: int, prio_total: int, wait_pids: List[int], last: str = "") -> None:
    payload = {
        "updated_at": datetime.now().isoformat(timespec="seconds"),
        "status": status,
        "runner_pid": os.getpid(),
        "suite": suite,
        "completed_slabs": done,
        "total_slabs": total,
        "priority_done": prio_done,
        "priority_total": prio_total,
        "waiting_for_active_pids": wait_pids,
        "last_completed": last,
    }
    (STAT_DIR / "calvados2_wave2_n3_status.json").write_text(json.dumps(payload, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["priority", "all-contrasts"], default="all-contrasts")
    ap.add_argument("--sim-ns", type=float, default=10.0)
    ap.add_argument("--equil-ns", type=float, default=1.0)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--wait-for-active", action="store_true")
    ap.add_argument("--wait-pids", type=str, default="")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--aggregate-only", action="store_true")
    args = ap.parse_args()

    if args.aggregate_only:
        aggregate_replicates()
        print("Aggregated Wave 2 CALVADOS-2 replicates.")
        return

    explicit_pids = [int(x) for x in args.wait_pids.split(",") if x.strip().isdigit()]
    jobs = build_replicate_manifest(args.suite, args.sim_ns, args.equil_ns, args.threads)
    prio_set = {f"{t}__rep{r}" for t in PRIORITY_TAGS for r in (2, 3)}

    done_tags = set()
    todo = []
    for j in jobs:
        if args.resume and (REP_DIR / f"{j['rep_tag']}_summary.json").exists():
            done_tags.add(j["rep_tag"])
        else:
            todo.append(j)

    active_pids = detect_other_active_calvados_pids(explicit_pids)
    if args.dry_run:
        print(f"[DRY RUN] Wave 2 CALVADOS-2 n=3 Replicate Manifest (suite={args.suite}):")
        print(f"  Total new slabs: {len(jobs)} ({len(prio_set & {j['rep_tag'] for j in jobs})} priority Tier-1 + {len(jobs) - len(prio_set & {j['rep_tag'] for j in jobs})} Tier-2)")
        print(f"  Already completed: {len(done_tags)} | Remaining: {len(todo)}")
        print(f"  Total new MD ns: {len(todo) * (args.sim_ns + args.equil_ns):.1f} ns")
        print(f"  Competing active/queued CALVADOS-2 PIDs detected: {active_pids}")
        for j in jobs[:10]:
            nb = sum(len(s) for _, s in j["chains"])
            print(f"    {j['rep_tag']:42s} | pH={j['ph']} | seed={j['seed']} | {len(j['chains']):2d} ch / {nb} beads")
        print(f"    ... ({len(jobs) - 10} more slabs)")
        return

    prio_total = len(prio_set & {j["rep_tag"] for j in jobs})
    if args.wait_for_active or explicit_pids:
        while True:
            active_pids = detect_other_active_calvados_pids(explicit_pids)
            if not active_pids:
                break
            write_status("queued_waiting_for_active_md", args.suite, len(done_tags), len(jobs),
                         len(done_tags & prio_set), prio_total, active_pids)
            print(f"[{datetime.now().strftime('%H:%M:%S')}] Waiting politely behind active/queued CALVADOS-2 PIDs {active_pids} (0% CPU)...", flush=True)
            time.sleep(60)

    print(f"[{datetime.now().strftime('%H:%M:%S')}] Queue clear! Starting Wave 2 n=3 CALVADOS-2 batch ({len(todo)}/{len(jobs)} slabs, {args.workers}x{args.threads} CPU)...", flush=True)
    write_status("running", args.suite, len(done_tags), len(jobs), len(done_tags & prio_set), prio_total, [])

    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as ex:
        futs = {ex.submit(run_replicate_job, j): j["rep_tag"] for j in todo}
        for fut in concurrent.futures.as_completed(futs):
            rtag = futs[fut]
            try:
                res = fut.result()
                done_tags.add(rtag)
                aggregate_replicates()
                write_status("running", args.suite, len(done_tags), len(jobs),
                             len(done_tags & prio_set), prio_total, [], last=rtag)
                print(
                    f"[{len(done_tags):2d}/{len(jobs)}] DONE {rtag} | Kp={res['Kp_h2']}x | "
                    f"c_dense={res['c_dense_mg_mL']} | psi_core={res['psi_Donnan_core_mV']:+.2f} mV | {res['ns_per_hr']} ns/hr",
                    flush=True,
                )
            except Exception as exc:
                print(f"[ERROR] {rtag}: {exc}", flush=True)

    aggregate_replicates()
    write_status("completed", args.suite, len(done_tags), len(jobs), len(done_tags & prio_set), prio_total, [])
    print(f"=== WAVE 2 n=3 CALVADOS-2 REPLICATE BATCH COMPLETE ({len(done_tags)}/{len(jobs)}) ===", flush=True)


if __name__ == "__main__":
    main()
