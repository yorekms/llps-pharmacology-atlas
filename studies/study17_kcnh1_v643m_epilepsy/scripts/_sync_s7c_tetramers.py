"""Safely sync newly completed Suite S7C full-length 4-subunit tetramer runs from
Z:\\Matt\\Distributed_GPU\\Sim_S7C_FullTetramer\\results into Z:\\Matt\\KCNH1_V643M\\
(read-only on the active worker directory; only copies jobs with a finished result_summary.json).
"""
from __future__ import annotations

import csv
import json
import shutil
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC_S7C = Path(r"Z:\Matt\Distributed_GPU\Sim_S7C_FullTetramer\results")
DST_S7C = ROOT / "06_Completed_Simulation_Suites" / "Suite_S7C_FullLength_8EOW_Tetramers_LiveSync"
OUT_CSV = ROOT / "05_Statistical_Tables_and_ANOVA_Data" / "Table5_S7C_FullLength_8EOW_Tetramer_Completed_Runs.csv"

KEEP_FILES = {
    "result_summary.json",
    "progress.json",
    "protein_init.pdb",
    "protein_frames_nm.npz",
}


def main() -> None:
    DST_S7C.mkdir(parents=True, exist_ok=True)
    newly_synced = 0
    total_done = 0
    in_progress = []

    if SRC_S7C.exists():
        for jdir in sorted(SRC_S7C.iterdir()):
            if not jdir.is_dir() or not jdir.name.startswith(("S7C_", "S7D_")):
                continue
            sf = jdir / "result_summary.json"
            if sf.exists():
                total_done += 1
                target = DST_S7C / jdir.name
                was_there = (target / "result_summary.json").exists()
                target.mkdir(parents=True, exist_ok=True)
                for f in jdir.iterdir():
                    if f.is_file() and f.name in KEEP_FILES:
                        df = target / f.name
                        if not df.exists() or df.stat().st_size != f.stat().st_size:
                            shutil.copy2(f, df)
                if not was_there:
                    newly_synced += 1
            else:
                pf = jdir / "progress.json"
                pct_str = "starting"
                if pf.exists():
                    try:
                        p = json.loads(pf.read_text(encoding="utf-8"))
                        if p.get("total_steps"):
                            pct_str = f"{100.0 * p['done_steps'] / p['total_steps']:.1f}%"
                    except Exception:
                        pass
                in_progress.append(f"{jdir.name} ({pct_str})")

    rows = []
    for jdir in sorted(DST_S7C.iterdir()):
        sf = jdir / "result_summary.json"
        if jdir.is_dir() and sf.exists():
            d = json.loads(sf.read_text(encoding="utf-8"))
            rows.append({
                "job_id": d.get("job_id", jdir.name),
                "status": d.get("status", ""),
                "n_solvated_atoms": d.get("n_solvated_atoms", ""),
                "prod_ns": d.get("prod_ns", ""),
                "frames_saved": d.get("frames_saved", ""),
                "d_643_579_mut_A": d.get("d_616_552_mut_A", ""),
                "d_643_579_wt_A": d.get("d_616_552_wt_A", ""),
                "hb_643O_T698N_occ_pct": d.get("hb_616O_T671N_occ_pct", ""),
                "pore_gate_Q476_radius_A": d.get("pore_gate_Q476_radius_A", ""),
                "pore_gate_Y479_radius_A": d.get("pore_gate_Y479_radius_A", ""),
                "filter_G438_radius_A": d.get("filter_G438_radius_A", ""),
                "clinker_twist_deg": d.get("clinker_twist_deg", ""),
                "backbone_rmsd_eq_A": d.get("backbone_rmsd_eq_A", ""),
                "worker_id": d.get("worker_id", ""),
                "elapsed_hours": round(float(d.get("elapsed_seconds", 0.0)) / 3600.0, 2),
                "completed_utc": d.get("completed_utc", ""),
            })
    if rows and (newly_synced > 0 or not OUT_CSV.exists()):
        OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
        with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    suites_dir = ROOT / "06_Completed_Simulation_Suites"
    zip_out = suites_dir / "All_Completed_S7A_S7B_S7C_Result_Summaries.zip"
    if newly_synced > 0 or not zip_out.exists():
        summary_files = sorted(suites_dir.rglob("result_summary.json"))
        if summary_files:
            with zipfile.ZipFile(zip_out, "w", compression=zipfile.ZIP_DEFLATED) as zf:
                for sf_item in summary_files:
                    zf.write(sf_item, sf_item.relative_to(suites_dir).as_posix())

    print("======================================================================")
    print(f" KCNH1 Suite S7C Full-Tetramer Sync Complete!")
    print(f"   Completed S7C Tetramers Archived : {total_done} / 14 (+ {newly_synced} newly copied)")
    if in_progress:
        print(f"   Actively Running on GPUs Now     : {', '.join(in_progress)}")
    print(f"   Updated CSV Table                : {OUT_CSV.name}")
    print(f"   Updated Summary Archive          : {zip_out.name}")
    print("======================================================================")


if __name__ == "__main__":
    main()
