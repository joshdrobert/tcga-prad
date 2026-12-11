#!/usr/bin/env python3
"""
Task 1 & 2: Reconcile Official TCIA v2 Radionuclide Metadata (PSMA-PET-CT-Lesions-CLINICAL_v01_20251118.tsv)
and execute Targeted Radionuclide Sensitivity Analysis.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXT_DIR = PROJECT_ROOT / "twc2027_psma_extension"
TSV_PATH = EXT_DIR / "data" / "raw" / "PSMA-PET-CT-Lesions-CLINICAL_v01_20251118.tsv"
PROC_DIR = EXT_DIR / "data" / "processed"
RES_DIR = EXT_DIR / "results"

RANDOM_SEED = 42


def cluster_bootstrap_prop(df: pd.DataFrame, col: str, n_boot: int = 1500) -> tuple[float, float, float]:
    rng = np.random.RandomState(RANDOM_SEED)
    patients = df["PatientID"].unique()
    grouped = {p: g[col].values for p, g in df.groupby("PatientID")}
    est = float(df[col].mean())
    boots = [np.mean(np.concatenate([grouped[p] for p in rng.choice(patients, size=len(patients), replace=True)])) for _ in range(n_boot)]
    return est, float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


def patient_bootstrap_prop(arr: np.ndarray, n_boot: int = 1500) -> tuple[float, float, float]:
    rng = np.random.RandomState(RANDOM_SEED)
    est = float(np.mean(arr))
    boots = [np.mean(rng.choice(arr, size=len(arr), replace=True)) for _ in range(n_boot)]
    return est, float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


def main():
    tsv = pd.read_csv(TSV_PATH, sep="\t")
    scan_df = pd.read_csv(PROC_DIR / "tcia_psma_scan_level.csv")

    # Drop previously reconciled columns if re-running (idempotency)
    drop_cols = ["pet_radionuclide", "ct_contrast_agent", "Age_at_Imaging", "pt_manufacturer", "pt_model_name"]
    scan_df = scan_df.drop(columns=[c for c in drop_cols if c in scan_df.columns])

    # Normalize join keys: (PatientID, YYYY-MM-DD)
    tsv["join_date"] = pd.to_datetime(tsv["study_date"]).dt.strftime("%Y-%m-%d")
    scan_df["join_date"] = pd.to_datetime(scan_df["StudyDate"]).dt.strftime("%Y-%m-%d")

    assert not tsv.duplicated(["case_identifier_number", "join_date"]).any(), "Duplicate keys in official TSV!"
    assert not scan_df.duplicated(["PatientID", "join_date"]).any(), "Duplicate keys in scan_df!"

    merged = scan_df.merge(
        tsv[["case_identifier_number", "join_date", "pet_radionuclide", "ct_contrast_agent", "Age_at_Imaging", "Manufacturer", "manufacturer_model_name"]].rename(
            columns={"Manufacturer": "pt_manufacturer", "manufacturer_model_name": "pt_model_name"}
        ),
        left_on=["PatientID", "join_date"],
        right_on=["case_identifier_number", "join_date"],
        how="left",
    )
    assert merged["pet_radionuclide"].notna().all(), "Unmatched examinations found!"
    assert len(merged) == 597

    # Update manufacturer/model_name to use authoritative PT device metadata
    merged["manufacturer"] = merged["pt_manufacturer"]
    merged["model_name"] = merged["pt_model_name"]

    # Save updated scan-level and patient-baseline CSVs
    merged.drop(columns=["case_identifier_number", "join_date"]).to_csv(PROC_DIR / "tcia_psma_scan_level.csv", index=False)
    baseline_df = merged[merged["scan_order"] == 1].drop(columns=["case_identifier_number", "join_date"]).copy()
    baseline_df.to_csv(PROC_DIR / "tcia_psma_patient_baseline.csv", index=False)

    rad_counts = merged["pet_radionuclide"].value_counts().to_dict()
    print("Official Radionuclide Counts:", rad_counts)

    # Compare against ProtocolName-derived tracer
    cross = pd.crosstab(merged["tracer"], merged["pet_radionuclide"])
    print("\nProtocolName vs Official Radionuclide:\n", cross)

    # Longitudinal same-radionuclide analysis
    long_df = merged[merged["total_patient_scans"] >= 2].copy()
    long_rows = []
    for pid, g in long_df.groupby("PatientID"):
        g = g.sort_values(["study_date_dt", "StudyInstanceUID"])
        first, last = g.iloc[0], g.iloc[-1]
        r_first, r_last = first["pet_radionuclide"], last["pet_radionuclide"]
        pos_first, pos_last = int(first["ep_any_lesion"]), int(last["ep_any_lesion"])
        if pos_first == 1 and pos_last == 1:
            traj = "First_Last_Positive"
        elif pos_first == 0 and pos_last == 0:
            traj = "First_Last_Negative"
        elif pos_first == 0 and pos_last == 1:
            traj = "Converted_Neg_to_Pos"
        else:
            traj = "Converted_Pos_to_Neg"
        rel_change = (last["total_vol_ml"] - first["total_vol_ml"]) / first["total_vol_ml"] if first["total_vol_ml"] > 0 else np.nan
        long_rows.append({
            "PatientID": pid,
            "n_scans": len(g),
            "first_vol_ml": float(first["total_vol_ml"]),
            "last_vol_ml": float(last["total_vol_ml"]),
            "delta_vol_ml": float(last["total_vol_ml"] - first["total_vol_ml"]),
            "rel_vol_change": rel_change,
            "first_radionuclide": r_first,
            "last_radionuclide": r_last,
            "same_radionuclide": (r_first == r_last),
            "all_scans_positive": bool((g["ep_any_lesion"] == 1).all()),
            "status_trajectory": traj,
        })
    long_pat_df = pd.DataFrame(long_rows)
    long_pat_df.to_csv(PROC_DIR / "tcia_psma_longitudinal_patients.csv", index=False)

    same_rad = long_pat_df[long_pat_df["same_radionuclide"]]
    diff_rad = long_pat_df[~long_pat_df["same_radionuclide"]]
    fl_same = same_rad[same_rad["status_trajectory"] == "First_Last_Positive"]
    fl_same_50 = (fl_same["rel_vol_change"].abs() >= 0.5).astype(int).values
    e_s, lo_s, hi_s = patient_bootstrap_prop(fl_same_50)

    fl_same_5ml = fl_same[fl_same["first_vol_ml"] >= 5.0]
    e_5, lo_5, hi_5 = patient_bootstrap_prop((fl_same_5ml["rel_vol_change"].abs() >= 0.5).astype(int).values)

    fl_same_10ml = fl_same[fl_same["first_vol_ml"] >= 10.0]
    e_10, lo_10, hi_10 = patient_bootstrap_prop((fl_same_10ml["rel_vol_change"].abs() >= 0.5).astype(int).values)

    print(f"\nLongitudinal same-radionuclide: {len(same_rad)}/{len(long_pat_df)}; diff-radionuclide: {len(diff_rad)}")
    print(f"Same-radionuclide First-Last Positive (N={len(fl_same)}): {fl_same_50.sum()}/{len(fl_same)} = {e_s*100:.1f}% (95% CI {lo_s*100:.1f}% to {hi_s*100:.1f}%)")
    print(f"  Baseline >=5 mL (N={len(fl_same_5ml)}): {e_5*100:.1f}% (95% CI {lo_5*100:.1f}% to {hi_5*100:.1f}%)")
    print(f"  Baseline >=10 mL (N={len(fl_same_10ml)}): {e_10*100:.1f}% (95% CI {lo_10*100:.1f}% to {hi_10*100:.1f}%)")

    # By-radionuclide scan-level endpoints
    ep_lines = []
    for rad in ["18F", "68Ga"]:
        sub = merged[merged["pet_radionuclide"] == rad]
        pos_sub = sub[sub["ep_any_lesion"] == 1]
        med_v = pos_sub["total_vol_ml"].median()
        iqr_v = (pos_sub["total_vol_ml"].quantile(0.25), pos_sub["total_vol_ml"].quantile(0.75))
        e_any, lo_any, hi_any = cluster_bootstrap_prop(sub, "ep_any_lesion")
        e_20, lo_20, hi_20 = cluster_bootstrap_prop(sub, "ep_vol_ge_20ml")
        ep_lines.append(
            f"- **{rad} (N={len(sub)} scans):** Any lesion `{e_any*100:.1f}%` (95% CI `{lo_any*100:.1f}%–{hi_any*100:.1f}%`); "
            f"`>=20 mL` `{e_20*100:.1f}%` (95% CI `{lo_20*100:.1f}%–{hi_20*100:.1f}%`); "
            f"Positive-scan median volume `{med_v:.2f} mL` (IQR `{iqr_v[0]:.2f}–{iqr_v[1]:.2f} mL`)."
        )

    rad_md = f"""# RADIOTRACER SENSITIVITY ANALYSIS (Official TCIA v2 Metadata)
**Date:** 2026-12-11  
**Source TSV:** `PSMA-PET-CT-Lesions-CLINICAL_v01_20251118.tsv` (SHA-256: `737bf9666814a2f90c7201f42ae2f0a2f8e049901a3773b322fa4182b89fbb99`)  

## 1. Radionuclide Completeness & Reconciliation
- **Total Reconciled Examinations:** **597 / 597 (100.0%)** (0 unmatched, 0 duplicate keys).
- **18F-PSMA:** **{rad_counts.get('18F', 0)}** examinations
- **68Ga-PSMA:** **{rad_counts.get('68Ga', 0)}** examinations

## 2. Scan-Level Tumor Burden & Endpoints by Radionuclide (Patient-Cluster Bootstrap 95% CI)
{chr(10).join(ep_lines)}

## 3. Longitudinal Same-Radionuclide Sensitivity ($N={len(long_pat_df)}$ Longitudinal Patients)
- **Same Radionuclide (First & Last Scan):** **{len(same_rad)} / {len(long_pat_df)}** patients
- **Different Radionuclide (First vs Last Scan):** **{len(diff_rad)} / {len(long_pat_df)}** patients
- **Same-Radionuclide, First-to-Last Positive ($N={len(fl_same)}$):**
  - **$\ge 50\%$ Relative Volume Shift:** **{fl_same_50.sum()} / {len(fl_same)} ({e_s*100:.1f}%, 95% CI {lo_s*100:.1f}%–{hi_s*100:.1f}%)**
  - **Baseline $\ge 5$ mL ($N={len(fl_same_5ml)}$):** **{e_5*100:.1f}% (95% CI {lo_5*100:.1f}%–{hi_5*100:.1f}%)**
  - **Baseline $\ge 10$ mL ($N={len(fl_same_10ml)}$):** **{e_10*100:.1f}% (95% CI {lo_10*100:.1f}%–{hi_10*100:.1f}%)**

*Note: Between-radionuclide differences are descriptive and may reflect confounding by scanner model, acquisition protocol, and patient case-mix rather than causal tracer effects.*
"""
    (EXT_DIR / "RADIOTRACER_SENSITIVITY_ANALYSIS.md").write_text(rad_md)

    # Update tcia_psma_summary.json with official radionuclide counts and same-radionuclide longitudinal results
    with open(RES_DIR / "tcia_psma_summary.json") as f:
        summary = json.load(f)
    summary["tracer_distribution_scans"] = rad_counts
    summary["same_radionuclide_longitudinal"] = {
        "n_same_radionuclide_patients": int(len(same_rad)),
        "n_diff_radionuclide_patients": int(len(diff_rad)),
        "n_first_last_positive": int(len(fl_same)),
        "n_volume_shift_ge50pct": int(fl_same_50.sum()),
        "proportion_ge50pct": e_s,
        "boot_95ci": [lo_s, hi_s],
        "baseline_ge5ml_proportion": e_5,
        "baseline_ge5ml_95ci": [lo_5, hi_5],
        "baseline_ge10ml_proportion": e_10,
        "baseline_ge10ml_95ci": [lo_10, hi_10],
    }
    with open(RES_DIR / "tcia_psma_summary.json", "w") as f:
        json.dump(summary, f, indent=2)


if __name__ == "__main__":
    main()
