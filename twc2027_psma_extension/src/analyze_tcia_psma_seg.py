#!/usr/bin/env python3
"""
Repaired Quantitative PSMA-Avid Tumor Burden & Operational Endpoint Sensitivity Analysis
on TCIA PSMA-PET-CT-Lesions (N=597 scans, N=378 patients).

Key Repairs:
1. Decodes binary masks using highdicom + pydicom with physical z-grid reconstruction
   (preserving empty-slice gaps in sparse DICOM SEG files).
2. Computes 3D connected components under 6-, 18-, and 26-connectivity, plus minimum
   component volume sensitivity (>=0.1 mL, >=0.5 mL).
3. Reports both Patient-Baseline (N=378) and Scan-Level (N=597, cluster-bootstrapped)
   estimates, plus longitudinal first-to-last and consecutive-scan analyses (N=164).
"""

import json
from pathlib import Path

import highdicom as hd
import numpy as np
import pandas as pd
import pydicom
from scipy import ndimage

PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXT_DIR = PROJECT_ROOT / "twc2027_psma_extension"
SERIES_JSON = EXT_DIR / "data" / "raw" / "tcia_psma_series.json"
PATIENT_STUDY_JSON = EXT_DIR / "data" / "raw" / "tcia_psma_patient_study.json"
SEG_DIR = EXT_DIR / "data" / "raw" / "seg_dicoms"
QC_CSV = EXT_DIR / "SEGMENTATION_QC.csv"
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
    return "Unknown/Unspecified"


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


def get_slice_normal(iop: list[float]) -> np.ndarray:
    if len(iop) != 6:
        raise ValueError(f"Expected 6 elements in ImageOrientationPatient, got {len(iop)}")
    row_cos = np.array(iop[:3], dtype=float)
    col_cos = np.array(iop[3:6], dtype=float)
    normal = np.cross(row_cos, col_cos)
    norm = np.linalg.norm(normal)
    if norm < 1e-6:
        raise ValueError("Invalid/degenerate ImageOrientationPatient: cross product norm is zero")
    return normal / norm


def reconstruct_physical_volume(dcm_path: Path, dx: float, dy: float, dz: float) -> np.ndarray:
    """Reconstruct 3D binary mask on a uniform physical z-grid."""
    if dx <= 0 or dy <= 0 or dz <= 0:
        raise ValueError(f"Invalid voxel spacing: dx={dx}, dy={dy}, dz={dz}")
    seg = hd.seg.segread(str(dcm_path))
    arr = seg.pixel_array
    if arr.ndim == 2:
        arr = arr[np.newaxis, :, :]

    try:
        iop = [float(x) for x in seg.SharedFunctionalGroupsSequence[0].PlaneOrientationSequence[0].ImageOrientationPatient]
    except Exception as e:
        raise ValueError(f"Missing ImageOrientationPatient in {dcm_path.name}: {e}")
    normal = get_slice_normal(iop)

    z_coords = []
    for pf in seg.PerFrameFunctionalGroupsSequence:
        ipp = np.array([float(x) for x in pf.PlanePositionSequence[0].ImagePositionPatient], dtype=float)
        z_coords.append(float(np.dot(ipp, normal)))
    z_arr = np.array(z_coords, dtype=float)

    z_min = float(np.min(z_arr))
    z_indices = np.round((z_arr - z_min) / dz).astype(int)
    n_z = int(np.max(z_indices)) + 1

    vol = np.zeros((n_z, arr.shape[1], arr.shape[2]), dtype=bool)
    for frame_i, zi in enumerate(z_indices):
        vol[zi] |= (arr[frame_i] > 0)
    return vol


def extract_repaired_metrics(dcm_path: Path, dx: float, dy: float, dz: float) -> dict:
    vol = reconstruct_physical_volume(dcm_path, dx, dy, dz)
    voxel_vol_ml = (dx * dy * dz) / 1000.0
    n_pos_voxels = int(np.sum(vol))
    total_vol_ml = float(n_pos_voxels * voxel_vol_ml)

    if n_pos_voxels == 0:
        return {
            "n_pos_voxels": 0,
            "voxel_vol_ml": voxel_vol_ml,
            "total_vol_ml": 0.0,
            "n_comp_26": 0,
            "n_comp_18": 0,
            "n_comp_6": 0,
            "n_comp_26_ge01ml": 0,
            "n_comp_26_ge05ml": 0,
            "largest_comp_ml": 0.0,
            "lesion_positive": 0,
        }

    # 26-connectivity
    struct26 = np.ones((3, 3, 3), dtype=int)
    lab26, n26 = ndimage.label(vol, structure=struct26)
    counts26 = np.bincount(lab26.ravel())[1:]
    vols26 = counts26 * voxel_vol_ml
    largest_comp_ml = float(np.max(vols26)) if len(vols26) > 0 else 0.0
    n26_ge01 = int(np.sum(vols26 >= 0.1))
    n26_ge05 = int(np.sum(vols26 >= 0.5))

    # 18-connectivity
    struct18 = ndimage.generate_binary_structure(3, 2)
    _, n18 = ndimage.label(vol, structure=struct18)

    # 6-connectivity
    struct6 = ndimage.generate_binary_structure(3, 1)
    _, n6 = ndimage.label(vol, structure=struct6)

    return {
        "n_pos_voxels": n_pos_voxels,
        "voxel_vol_ml": voxel_vol_ml,
        "total_vol_ml": total_vol_ml,
        "n_comp_26": int(n26),
        "n_comp_18": int(n18),
        "n_comp_6": int(n6),
        "n_comp_26_ge01ml": n26_ge01,
        "n_comp_26_ge05ml": n26_ge05,
        "largest_comp_ml": largest_comp_ml,
        "lesion_positive": 1,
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


def patient_bootstrap_prop(df: pd.DataFrame, col: str, n_boot: int = 1500) -> tuple[float, float, float]:
    rng = np.random.RandomState(RANDOM_SEED)
    vals = df[col].values
    est = float(np.mean(vals))
    boots = [np.mean(rng.choice(vals, size=len(vals), replace=True)) for _ in range(n_boot)]
    return est, float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


def main():
    with open(SERIES_JSON) as f:
        series_df = pd.DataFrame(json.load(f))
    with open(PATIENT_STUDY_JSON) as f:
        ps_df = pd.DataFrame(json.load(f))
    qc_df = pd.read_csv(QC_CSV)

    seg_series = series_df[series_df["Modality"] == "SEG"].copy()
    pt_series = series_df[series_df["Modality"] == "PT"][
        ["StudyInstanceUID", "ProtocolName", "Manufacturer", "ManufacturerModelName"]
    ].drop_duplicates("StudyInstanceUID")

    merged = (
        seg_series.merge(
            ps_df[["StudyInstanceUID", "PatientAge", "PatientSex", "StudyDate"]],
            on="StudyInstanceUID",
            how="left",
            suffixes=("", "_ps"),
        )
        .merge(pt_series, on="StudyInstanceUID", how="left", suffixes=("", "_pt"))
        .merge(
            qc_df[["SeriesInstanceUID", "dx_mm", "dy_mm", "dz_validated_mm", "qc_status"]],
            on="SeriesInstanceUID",
            how="left",
        )
    )
    merged = merged[merged["qc_status"] == "PASS"].copy()
    merged["tracer"] = merged["ProtocolName_pt"].fillna(merged["ProtocolName"]).apply(parse_tracer)
    merged["age_years"] = merged["PatientAge"].apply(parse_age)
    merged["study_date_dt"] = pd.to_datetime(merged["StudyDate"], errors="coerce")

    records = []
    for i, (_, row) in enumerate(merged.iterrows(), 1):
        uid = row["SeriesInstanceUID"]
        dcm_path = SEG_DIR / f"{uid}.dcm"
        metrics = extract_repaired_metrics(dcm_path, row["dx_mm"], row["dy_mm"], row["dz_validated_mm"])
        records.append({
            "PatientID": row["PatientID"],
            "StudyInstanceUID": row["StudyInstanceUID"],
            "SeriesInstanceUID": uid,
            "StudyDate": row["StudyDate"],
            "study_date_dt": row["study_date_dt"],
            "age_years": row["age_years"],
            "tracer": row["tracer"],
            "manufacturer": row["Manufacturer"],
            "model_name": row["ManufacturerModelName"],
            **metrics,
        })
        if i % 100 == 0 or i == len(merged):
            print(f"Reconstructed & analyzed {i}/{len(merged)} examinations...")

    scan_df = pd.DataFrame(records).sort_values(["PatientID", "study_date_dt", "StudyInstanceUID"])
    scan_df["scan_order"] = scan_df.groupby("PatientID").cumcount() + 1
    scan_df["total_patient_scans"] = scan_df.groupby("PatientID")["StudyInstanceUID"].transform("count")

    # Exploratory operational imaging endpoints
    scan_df["ep_any_lesion"] = (scan_df["total_vol_ml"] > 0).astype(int)
    scan_df["ep_comp_ge2"] = (scan_df["n_comp_26"] >= 2).astype(int)
    scan_df["ep_comp_ge5"] = (scan_df["n_comp_26"] >= 5).astype(int)
    scan_df["ep_vol_ge_5ml"] = (scan_df["total_vol_ml"] >= 5.0).astype(int)
    scan_df["ep_vol_ge_20ml"] = (scan_df["total_vol_ml"] >= 20.0).astype(int)

    scan_df.to_csv(PROC_DIR / "tcia_psma_scan_level.csv", index=False)

    baseline_df = scan_df[scan_df["scan_order"] == 1].copy()
    baseline_df.to_csv(PROC_DIR / "tcia_psma_patient_baseline.csv", index=False)

    # Longitudinal analysis (N=164 patients)
    long_df = scan_df[scan_df["total_patient_scans"] >= 2].copy()
    long_patients = []
    for pid, g in long_df.groupby("PatientID"):
        g = g.sort_values(["study_date_dt", "StudyInstanceUID"])
        first, last = g.iloc[0], g.iloc[-1]
        all_pos = bool((g["ep_any_lesion"] == 1).all())
        pos_first, pos_last = int(first["ep_any_lesion"]), int(last["ep_any_lesion"])
        if pos_first == 1 and pos_last == 1:
            traj = "First_Last_Positive"
        elif pos_first == 0 and pos_last == 0:
            traj = "First_Last_Negative"
        elif pos_first == 0 and pos_last == 1:
            traj = "Converted_Neg_to_Pos"
        else:
            traj = "Converted_Pos_to_Neg"

        rel_change = np.nan
        if first["total_vol_ml"] > 0:
            rel_change = (last["total_vol_ml"] - first["total_vol_ml"]) / first["total_vol_ml"]

        long_patients.append({
            "PatientID": pid,
            "n_scans": len(g),
            "first_vol_ml": float(first["total_vol_ml"]),
            "last_vol_ml": float(last["total_vol_ml"]),
            "delta_vol_ml": float(last["total_vol_ml"] - first["total_vol_ml"]),
            "rel_vol_change": rel_change,
            "first_comp_26": int(first["n_comp_26"]),
            "last_comp_26": int(last["n_comp_26"]),
            "all_scans_positive": all_pos,
            "status_trajectory": traj,
        })
    long_pat_df = pd.DataFrame(long_patients)
    long_pat_df.to_csv(PROC_DIR / "tcia_psma_longitudinal_patients.csv", index=False)

    ep_cols = ["ep_any_lesion", "ep_comp_ge2", "ep_vol_ge_5ml", "ep_comp_ge5", "ep_vol_ge_20ml"]
    scan_ep = {}
    pat_ep = {}
    for col in ep_cols:
        s_est, s_lo, s_hi = cluster_bootstrap_prop(scan_df, col)
        scan_ep[col] = {
            "n_positive": int(scan_df[col].sum()),
            "n_total": int(len(scan_df)),
            "proportion": s_est,
            "cluster_boot_95ci": [s_lo, s_hi],
        }
        p_est, p_lo, p_hi = patient_bootstrap_prop(baseline_df, col)
        pat_ep[col] = {
            "n_positive": int(baseline_df[col].sum()),
            "n_total": int(len(baseline_df)),
            "proportion": p_est,
            "boot_95ci": [p_lo, p_hi],
        }

    pos_scans = scan_df[scan_df["ep_any_lesion"] == 1]
    fl_pos = long_pat_df[long_pat_df["status_trajectory"] == "First_Last_Positive"]
    fl_inc50 = int((fl_pos["rel_vol_change"] >= 0.5).sum())
    fl_dec50 = int((fl_pos["rel_vol_change"] <= -0.5).sum())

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
            "median_comp_26": float(pos_scans["n_comp_26"].median()),
            "iqr_comp_26": [float(pos_scans["n_comp_26"].quantile(0.25)), float(pos_scans["n_comp_26"].quantile(0.75))],
            "median_comp_6": float(pos_scans["n_comp_6"].median()),
            "median_comp_26_ge01ml": float(pos_scans["n_comp_26_ge01ml"].median()),
        },
        "operational_endpoints_scan_level": scan_ep,
        "operational_endpoints_patient_baseline": pat_ep,
        "longitudinal_trajectories": long_pat_df["status_trajectory"].value_counts().to_dict(),
        "first_last_positive_burden_shifts": {
            "n_first_last_positive": int(len(fl_pos)),
            "n_all_scans_positive": int(fl_pos["all_scans_positive"].sum()),
            "n_volume_increase_ge50pct": fl_inc50,
            "n_volume_decrease_ge50pct": fl_dec50,
            "pct_with_ge50pct_shift": float((fl_inc50 + fl_dec50) / max(len(fl_pos), 1)),
        },
    }

    with open(RES_DIR / "tcia_psma_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print("\n=== REPAIRED TCIA PSMA-PET-CT-LESIONS SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
