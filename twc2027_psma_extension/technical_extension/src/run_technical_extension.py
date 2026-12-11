#!/usr/bin/env python3
"""
Technical Extension (Audited):
1. Longitudinal Measurement-Error Sensitivity (Gaussian SD 5%-30%, 95% simulation intervals,
   computed systematic correlated error, individual & combined opposing extremes) on N=140.
2. Spacing-Aware Physical Morphological Perturbations (4.0 mm anisotropic EDT dilation,
   <0.5 mL small-component omission) with longitudinal RECIP-informed category disagreement
   under consistent and differential perturbations on N=20 patients (40 scans).
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage

PROJECT_ROOT = Path(__file__).resolve().parents[3]
EXT_DIR = PROJECT_ROOT / "twc2027_psma_extension"
TECH_DIR = EXT_DIR / "technical_extension"
RES_DIR = TECH_DIR / "results"
TAB_DIR = TECH_DIR / "tables"
RES_DIR.mkdir(parents=True, exist_ok=True)
TAB_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(EXT_DIR / "src"))
import analyze_tcia_psma_seg as aps

RANDOM_SEED = 42


def classify_recip_vol(rel: np.ndarray) -> np.ndarray:
    """0=intermediate (-30% < rel < +20%), 1=reduction (<=-30%), 2=increase (>=+20%)."""
    out = np.zeros(len(rel), dtype=int)
    out[rel <= -0.30] = 1
    out[rel >= 0.20] = 2
    return out


def physical_dilate_mm(vol: np.ndarray, dx: float, dy: float, dz: float, radius_mm: float = 4.0) -> np.ndarray:
    """Spacing-aware physical dilation using padded Euclidean distance transform."""
    pad = int(np.ceil(radius_mm / min(dx, dy, dz))) + 1
    padded = np.pad(vol, pad_width=pad, mode="constant", constant_values=False)
    dist = ndimage.distance_transform_edt(~padded, sampling=(dz, dy, dx))
    dilated_pad = dist <= radius_mm
    return dilated_pad[pad:-pad, pad:-pad, pad:-pad]


def main():
    long_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_longitudinal_patients.csv")
    fl = long_df[long_df["status_trajectory"] == "First_Last_Positive"].copy()
    v1 = fl["first_vol_ml"].values
    v2 = fl["last_vol_ml"].values
    rel_ref = (v2 - v1) / v1
    cls_ref = classify_recip_vol(rel_ref)

    rng = np.random.RandomState(RANDOM_SEED)
    err_rows = []
    for sd in [0.05, 0.10, 0.15, 0.20, 0.30]:
        # Computed systematic correlated error
        rel_sys = (v2 * (1 + sd) - v1 * (1 + sd)) / (v1 * (1 + sd))
        sys_disagree = float(np.mean(classify_recip_vol(rel_sys) != cls_ref))

        # Individual opposing-error scenarios and either extreme
        rel_opp_down = (v2 * (1 - sd) - v1 * (1 + sd)) / (v1 * (1 + sd))
        rel_opp_up = (v2 * (1 + sd) - v1 * (1 - sd)) / (v1 * (1 - sd))
        cls_down = classify_recip_vol(rel_opp_down)
        cls_up = classify_recip_vol(rel_opp_up)
        opp_down_disagree = float(np.mean(cls_down != cls_ref))
        opp_up_disagree = float(np.mean(cls_up != cls_ref))
        either_opp_disagree = float(np.mean((cls_down != cls_ref) | (cls_up != cls_ref)))

        # Independent Gaussian error N(0, sd^2) across 1500 MC draws (95% simulation interval)
        disagree_rates = []
        for _ in range(1500):
            e1 = np.clip(1.0 + rng.normal(0, sd, len(v1)), 0.05, 5.0)
            e2 = np.clip(1.0 + rng.normal(0, sd, len(v2)), 0.05, 5.0)
            rel_mc = (v2 * e2 - v1 * e1) / (v1 * e1)
            disagree_rates.append(np.mean(classify_recip_vol(rel_mc) != cls_ref))

        err_rows.append({
            "Gaussian_SD_Pct": int(sd * 100),
            "Systematic_Disagree_Pct": round(sys_disagree * 100, 1),
            "Independent_MC_Mean_Disagree_Pct": round(float(np.mean(disagree_rates)) * 100, 1),
            "MC_Sim_Interval_Low": round(float(np.percentile(disagree_rates, 2.5)) * 100, 1),
            "MC_Sim_Interval_High": round(float(np.percentile(disagree_rates, 97.5)) * 100, 1),
            "Opposing_Down_Disagree_Pct": round(opp_down_disagree * 100, 1),
            "Opposing_Up_Disagree_Pct": round(opp_up_disagree * 100, 1),
            "Either_Opposing_Extreme_Disagree_Pct": round(either_opp_disagree * 100, 1),
        })

    err_df = pd.DataFrame(err_rows)
    err_df.to_csv(TAB_DIR / "table1_measurement_error_sensitivity.csv", index=False)

    # 2. Spacing-Aware Physical Morphological Perturbations (4.0 mm EDT dilation, <0.5 mL omission)
    scan_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_scan_level.csv")
    qc_df = pd.read_csv(EXT_DIR / "SEGMENTATION_QC.csv")
    scan_df = scan_df.merge(qc_df[["SeriesInstanceUID", "dx_mm", "dy_mm", "dz_validated_mm"]], on="SeriesInstanceUID")

    sample_pids = fl["PatientID"].sample(n=20, random_state=RANDOM_SEED).tolist()
    pat_pert = []
    for pid in sample_pids:
        g = scan_df[scan_df["PatientID"] == pid].sort_values(["study_date_dt", "StudyInstanceUID"])
        s1, s2 = g.iloc[0], g.iloc[-1]

        def proc_scan(s):
            dcm_path = EXT_DIR / "data" / "raw" / "seg_dicoms" / f"{s['SeriesInstanceUID']}.dcm"
            vol = aps.reconstruct_physical_volume(dcm_path, s["dx_mm"], s["dy_mm"], s["dz_validated_mm"])
            vox_ml = (s["dx_mm"] * s["dy_mm"] * s["dz_validated_mm"]) / 1000.0
            v_orig = float(np.sum(vol) * vox_ml)
            dil = physical_dilate_mm(vol, s["dx_mm"], s["dy_mm"], s["dz_validated_mm"], radius_mm=4.0)
            dice_dil = 2.0 * np.sum(vol & dil) / (np.sum(vol) + np.sum(dil))
            v_dil = float(np.sum(dil) * vox_ml)

            lab, _ = ndimage.label(vol, structure=np.ones((3, 3, 3), dtype=int))
            counts = np.bincount(lab.ravel())
            keep = (counts * vox_ml) >= 0.5
            keep[0] = False
            omitted = keep[lab]
            v_omit = float(np.sum(omitted) * vox_ml)
            dice_omit = 2.0 * np.sum(vol & omitted) / max(np.sum(vol) + np.sum(omitted), 1)
            return v_orig, v_dil, float(dice_dil), v_omit, float(dice_omit)

        v1_o, v1_d, d1_d, v1_om, d1_om = proc_scan(s1)
        v2_o, v2_d, d2_d, v2_om, d2_om = proc_scan(s2)

        rel_o = (v2_o - v1_o) / v1_o
        rel_cons_d = (v2_d - v1_d) / v1_d
        rel_diff_d = (v2_d - v1_o) / v1_o
        rel_cons_om = (v2_om - v1_om) / max(v1_om, 1e-6)

        c_o = int(classify_recip_vol(np.array([rel_o]))[0])
        c_cd = int(classify_recip_vol(np.array([rel_cons_d]))[0])
        c_dd = int(classify_recip_vol(np.array([rel_diff_d]))[0])
        c_co = int(classify_recip_vol(np.array([rel_cons_om]))[0])

        pat_pert.append({
            "PatientID": pid,
            "v1_orig_ml": v1_o, "v2_orig_ml": v2_o,
            "v1_dil4mm_ml": v1_d, "v2_dil4mm_ml": v2_d,
            "mean_dice_dil4mm": (d1_d + d2_d) / 2.0,
            "mean_dice_omit05ml": (d1_om + d2_om) / 2.0,
            "cls_orig": c_o,
            "disagree_consistent_dil4mm": int(c_cd != c_o),
            "disagree_differential_dil4mm": int(c_dd != c_o),
            "disagree_consistent_omit05ml": int(c_co != c_o),
        })

    p_df = pd.DataFrame(pat_pert)
    p_df.to_csv(TAB_DIR / "table2_spatial_perturbation_patients.csv", index=False)

    summary = {
        "measurement_error_table": err_rows,
        "perturbation_cohort_n": len(p_df),
        "median_dice_dil4mm": round(float(p_df["mean_dice_dil4mm"].median()), 3),
        "median_dice_omit05ml": round(float(p_df["mean_dice_omit05ml"].median()), 3),
        "disagree_consistent_dil4mm_n": int(p_df["disagree_consistent_dil4mm"].sum()),
        "disagree_differential_dil4mm_n": int(p_df["disagree_differential_dil4mm"].sum()),
        "disagree_consistent_omit05ml_n": int(p_df["disagree_consistent_omit05ml"].sum()),
    }
    with open(RES_DIR / "technical_extension_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print(err_df.to_string(index=False))
    print("\nPerturbation Summary:", {k: v for k, v in summary.items() if k != "measurement_error_table"})


if __name__ == "__main__":
    main()
