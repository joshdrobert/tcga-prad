#!/usr/bin/env python3
"""
Quantitative PSMA-Avid Tumor Burden & Operational Endpoint Sensitivity Analysis
on TCIA PSMA-PET-CT-Lesions (N=597 scans, N=378 patients).
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pydicom
from scipy import ndimage

PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXT_DIR = PROJECT_ROOT / "twc2027_psma_extension"
SERIES_JSON = EXT_DIR / "data" / "raw" / "tcia_psma_series.json"
PATIENT_STUDY_JSON = EXT_DIR / "data" / "raw" / "tcia_psma_patient_study.json"
SEG_DIR = EXT_DIR / "data" / "raw" / "seg_dicoms"
PROC_DIR = EXT_DIR / "data" / "processed"
RES_DIR = EXT_DIR / "results"
PROC_DIR.mkdir(parents=True, exist_ok=True)
RES_DIR.mkdir(parents=True, exist_ok=True)

RANDOM_SEED = 42


def parse_tracer(protocol: str) -> str:
    p = str(protocol).lower()
    if "ga68" in p or "68ga" in p:
        return "68Ga-PSMA-11"
    if "f18" in p or "18f" in p:
        return "18F-PSMA"
    return "Other/Unspecified"


def parse_age(age_str) -> float:
    if pd.isna(age_str):
        return np.nan
    s = str(age_str).strip().upper()
    if s.endswith("Y"):
        try:
            return float(s[:-1])
        except ValueError:
            return np.nan
    try:
        return float(s)
    except ValueError:
        return np.nan


def extract_seg_metrics(dcm_path: Path) -> dict:
    ds = pydicom.dcmread(str(dcm_path))
    arr = ds.pixel_array

    # Extract voxel spacing (mm)
    dx, dy, dz = 1.0, 1.0, 1.0
    try:
        pm = ds.SharedFunctionalGroupsSequence[0].PixelMeasuresSequence[0]
        ps = [float(x) for x in pm.PixelSpacing]
        dx, dy = ps[0], ps[1]
        if hasattr(pm, "SpacingBetweenSlices"):
            dz = float(pm.SpacingBetweenSlices)
        elif hasattr(pm, "SliceThickness"):
            dz = float(pm.SliceThickness)
    except Exception:
        pass

    voxel_vol_ml = (dx * dy * dz) / 1000.0
    mask = arr > 0
    n_pos_voxels = int(np.sum(mask))
    total_vol_ml = float(n_pos_voxels * voxel_vol_ml)

    if n_pos_voxels == 0:
        n_components = 0
        largest_comp_ml = 0.0
    else:
        if mask.ndim == 2:
            mask_3d = mask[np.newaxis, :, :]
        elif mask.ndim > 3:
            mask_3d = np.any(mask, axis=0)
        else:
            mask_3d = mask
        struct = np.ones((3, 3, 3), dtype=int)
        labeled, n_components = ndimage.label(mask_3d, structure=struct)
        if n_components > 0:
            counts = np.bincount(labeled.ravel())[1:]
            largest_comp_ml = float(np.max(counts) * voxel_vol_ml)
        else:
            largest_comp_ml = 0.0

    return {
        "n_pos_voxels": n_pos_voxels,
        "voxel_vol_ml": voxel_vol_ml,
        "total_vol_ml": total_vol_ml,
        "n_components": int(n_components),
        "largest_comp_ml": largest_comp_ml,
        "lesion_positive": int(n_pos_voxels > 0),
    }


def cluster_bootstrap_prop(df: pd.DataFrame, col: str, n_boot: int = 1500) -> tuple[float, float, float]:
    rng = np.random.RandomState(RANDOM_SEED)
    patients = df["PatientID"].unique()
    grouped = {p: g[col].values for p, g in df.groupby("PatientID")}
    est = float(df[col].mean())
    boots = []
    for _ in range(n_boot):
        sampled_p = rng.choice(patients, size=len(patients), replace=True)
        vals = np.concatenate([grouped[p] for p in sampled_p])
        boots.append(np.mean(vals))
    return est, float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


def main():
    with open(SERIES_JSON) as f:
        series_df = pd.DataFrame(json.load(f))
    with open(PATIENT_STUDY_JSON) as f:
        ps_df = pd.DataFrame(json.load(f))

    seg_series = series_df[series_df["Modality"] == "SEG"].copy()
    pt_series = series_df[series_df["Modality"] == "PT"][
        ["StudyInstanceUID", "ProtocolName", "Manufacturer", "ManufacturerModelName"]
    ].drop_duplicates("StudyInstanceUID")

    merged = seg_series.merge(
        ps_df[["StudyInstanceUID", "PatientAge", "PatientSex", "StudyDate"]],
        on="StudyInstanceUID",
        how="left",
        suffixes=("", "_ps"),
    ).merge(pt_series, on="StudyInstanceUID", how="left", suffixes=("", "_pt"))

    merged["tracer"] = merged["ProtocolName_pt"].fillna(merged["ProtocolName"]).apply(parse_tracer)
    merged["age_years"] = merged["PatientAge"].apply(parse_age)
    merged["study_date_dt"] = pd.to_datetime(merged["StudyDate"], errors="coerce")

    records = []
    for idx, row in merged.iterrows():
        uid = row["SeriesInstanceUID"]
        dcm_path = SEG_DIR / f"{uid}.dcm"
        if not dcm_path.exists():
            raise FileNotFoundError(f"Missing SEG file: {dcm_path}")
        metrics = extract_seg_metrics(dcm_path)
        rec = {
            "PatientID": row["PatientID"],
            "StudyInstanceUID": row["StudyInstanceUID"],
            "SeriesInstanceUID": uid,
            "StudyDate": row["StudyDate"],
            "study_date_dt": row["study_date_dt"],
            "age_years": row["age_years"],
            "tracer": row["tracer"],
            "manufacturer": row["Manufacturer"],
            **metrics,
        }
        records.append(rec)
        if (len(records)) % 100 == 0 or len(records) == len(merged):
            print(f"Processed {len(records)}/{len(merged)} SEG masks...")

    scan_df = pd.DataFrame(records).sort_values(["PatientID", "study_date_dt", "StudyInstanceUID"])
    scan_df["scan_order"] = scan_df.groupby("PatientID").cumcount() + 1
    scan_df["total_patient_scans"] = scan_df.groupby("PatientID")["StudyInstanceUID"].transform("count")

    # Operational imaging endpoints
    scan_df["ep_any_lesion"] = (scan_df["total_vol_ml"] > 0).astype(int)
    scan_df["ep_multi_lesion_ge2"] = (scan_df["n_components"] >= 2).astype(int)
    scan_df["ep_poly_lesion_ge5"] = (scan_df["n_components"] >= 5).astype(int)
    scan_df["ep_vol_ge_5ml"] = (scan_df["total_vol_ml"] >= 5.0).astype(int)
    scan_df["ep_vol_ge_20ml"] = (scan_df["total_vol_ml"] >= 20.0).astype(int)

    scan_df.to_csv(PROC_DIR / "tcia_psma_scan_level.csv", index=False)

    # Patient-level baseline (first scan per patient, N=378)
    baseline_df = scan_df[scan_df["scan_order"] == 1].copy()
    baseline_df.to_csv(PROC_DIR / "tcia_psma_patient_baseline.csv", index=False)

    # Longitudinal analysis (patients with >= 2 scans)
    long_df = scan_df[scan_df["total_patient_scans"] >= 2].copy()
    long_patients = []
    for pid, g in long_df.groupby("PatientID"):
        g = g.sort_values(["study_date_dt", "StudyInstanceUID"])
        first, last = g.iloc[0], g.iloc[-1]
        delta_vol = float(last["total_vol_ml"] - first["total_vol_ml"])
        delta_comp = int(last["n_components"] - first["n_components"])
        pos_first, pos_last = int(first["ep_any_lesion"]), int(last["ep_any_lesion"])
        if pos_first == 1 and pos_last == 1:
            status_traj = "Persistent_Positive"
        elif pos_first == 0 and pos_last == 0:
            status_traj = "Persistent_Negative"
        elif pos_first == 0 and pos_last == 1:
            status_traj = "Converted_Neg_to_Pos"
        else:
            status_traj = "Converted_Pos_to_Neg"

        rel_change = np.nan
        if first["total_vol_ml"] > 0:
            rel_change = (last["total_vol_ml"] - first["total_vol_ml"]) / first["total_vol_ml"]

        long_patients.append({
            "PatientID": pid,
            "n_scans": len(g),
            "first_vol_ml": float(first["total_vol_ml"]),
            "last_vol_ml": float(last["total_vol_ml"]),
            "delta_vol_ml": delta_vol,
            "rel_vol_change": rel_change,
            "first_components": int(first["n_components"]),
            "last_components": int(last["n_components"]),
            "delta_components": delta_comp,
            "status_trajectory": status_traj,
        })
    long_pat_df = pd.DataFrame(long_patients)
    long_pat_df.to_csv(PROC_DIR / "tcia_psma_longitudinal_patients.csv", index=False)

    # Summary JSON
    ep_cols = ["ep_any_lesion", "ep_multi_lesion_ge2", "ep_poly_lesion_ge5", "ep_vol_ge_5ml", "ep_vol_ge_20ml"]
    scan_endpoints = {}
    for col in ep_cols:
        est, lo, hi = cluster_bootstrap_prop(scan_df, col)
        scan_endpoints[col] = {
            "n_positive": int(scan_df[col].sum()),
            "n_total": int(len(scan_df)),
            "proportion": est,
            "cluster_boot_95ci": [lo, hi],
        }

    pos_scans = scan_df[scan_df["ep_any_lesion"] == 1]
    pers_pos = long_pat_df[long_pat_df["status_trajectory"] == "Persistent_Positive"]
    pers_pos_vol_inc_50 = int((pers_pos["rel_vol_change"] >= 0.5).sum())
    pers_pos_vol_dec_50 = int((pers_pos["rel_vol_change"] <= -0.5).sum())

    summary = {
        "cohort_counts": {
            "total_patients": int(scan_df["PatientID"].nunique()),
            "total_scans": int(len(scan_df)),
            "single_scan_patients": int((baseline_df["total_patient_scans"] == 1).sum()),
            "longitudinal_patients": int(len(long_pat_df)),
            "longitudinal_scans": int(len(long_df)),
            "lesion_positive_scans": int(scan_df["ep_any_lesion"].sum()),
            "lesion_negative_scans": int((1 - scan_df["ep_any_lesion"]).sum()),
            "lesion_positive_baseline_patients": int(baseline_df["ep_any_lesion"].sum()),
        },
        "tracer_distribution_scans": scan_df["tracer"].value_counts().to_dict(),
        "burden_distribution_positive_scans": {
            "median_vol_ml": float(pos_scans["total_vol_ml"].median()),
            "iqr_vol_ml": [float(pos_scans["total_vol_ml"].quantile(0.25)), float(pos_scans["total_vol_ml"].quantile(0.75))],
            "median_components": float(pos_scans["n_components"].median()),
            "iqr_components": [float(pos_scans["n_components"].quantile(0.25)), float(pos_scans["n_components"].quantile(0.75))],
            "max_vol_ml": float(pos_scans["total_vol_ml"].max()),
            "max_components": int(pos_scans["n_components"].max()),
        },
        "operational_endpoints_scan_level": scan_endpoints,
        "longitudinal_trajectories": long_pat_df["status_trajectory"].value_counts().to_dict(),
        "persistent_positive_burden_shifts": {
            "n_persistent_positive": int(len(pers_pos)),
            "n_volume_increase_ge50pct": pers_pos_vol_inc_50,
            "n_volume_decrease_ge50pct": pers_pos_vol_dec_50,
            "pct_with_ge50pct_shift": float((pers_pos_vol_inc_50 + pers_pos_vol_dec_50) / max(len(pers_pos), 1)),
        },
    }

    with open(RES_DIR / "tcia_psma_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print("\n=== TCIA PSMA-PET-CT-LESIONS SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
