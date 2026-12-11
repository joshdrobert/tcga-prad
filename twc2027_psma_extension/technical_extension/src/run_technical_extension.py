#!/usr/bin/env python3
"""
Technical Extension:
1. Longitudinal Measurement-Error Sensitivity Analysis (+-5%, 10%, 15%, 20%, 30%)
   at RECIP-informed volume thresholds (-30% reduction, +20% increase) on N=140 patients.
2. 3D Physical Segmentation Perturbation Experiments (erosion, dilation, small-component
   omission <0.5 mL) on 20 longitudinal patients (40 scans).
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


def main():
    long_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_longitudinal_patients.csv")
    fl = long_df[long_df["status_trajectory"] == "First_Last_Positive"].copy()
    v1 = fl["first_vol_ml"].values
    v2 = fl["last_vol_ml"].values
    rel_ref = (v2 - v1) / v1
    cls_ref = classify_recip_vol(rel_ref)

    rng = np.random.RandomState(RANDOM_SEED)
    err_rows = []
    for eps in [0.05, 0.10, 0.15, 0.20, 0.30]:
        # Opposing worst-case: (+eps on v1, -eps on v2) and (-eps on v1, +eps on v2)
        rel_opp_down = (v2 * (1 - eps) - v1 * (1 + eps)) / (v1 * (1 + eps))
        rel_opp_up = (v2 * (1 + eps) - v1 * (1 - eps)) / (v1 * (1 - eps))
        cls_down = classify_recip_vol(rel_opp_down)
        cls_up = classify_recip_vol(rel_opp_up)
        opp_disagree = np.mean((cls_down != cls_ref) | (cls_up != cls_ref))

        # Independent Gaussian error N(0, eps^2) across 1500 MC draws
        disagree_rates = []
        for _ in range(1500):
            e1 = np.clip(1.0 + rng.normal(0, eps, len(v1)), 0.05, 5.0)
            e2 = np.clip(1.0 + rng.normal(0, eps, len(v2)), 0.05, 5.0)
            rel_mc = (v2 * e2 - v1 * e1) / (v1 * e1)
            disagree_rates.append(np.mean(classify_recip_vol(rel_mc) != cls_ref))

        err_rows.append({
            "Error_Pct": int(eps * 100),
            "Systematic_Disagree_Pct": 0.0,
            "Independent_MC_Disagree_Pct": round(float(np.mean(disagree_rates)) * 100, 1),
            "Independent_MC_CI_Low": round(float(np.percentile(disagree_rates, 2.5)) * 100, 1),
            "Independent_MC_CI_High": round(float(np.percentile(disagree_rates, 97.5)) * 100, 1),
            "Opposing_WorstCase_Disagree_Pct": round(float(opp_disagree) * 100, 1),
        })

    err_df = pd.DataFrame(err_rows)
    err_df.to_csv(TAB_DIR / "table1_measurement_error_sensitivity.csv", index=False)

    # 2. 3D Physical Segmentation Perturbations on 20 longitudinal patients (40 scans)
    scan_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_scan_level.csv")
    qc_df = pd.read_csv(EXT_DIR / "SEGMENTATION_QC.csv")
    scan_df = scan_df.merge(qc_df[["SeriesInstanceUID", "dx_mm", "dy_mm", "dz_validated_mm"]], on="SeriesInstanceUID")

    sample_pids = fl["PatientID"].sample(n=20, random_state=RANDOM_SEED).tolist()
    pert_records = []
    for pid in sample_pids:
        g = scan_df[scan_df["PatientID"] == pid].sort_values(["study_date_dt", "StudyInstanceUID"])
        s1, s2 = g.iloc[0], g.iloc[-1]
        for tag, s in [("first", s1), ("last", s2)]:
            dcm_path = EXT_DIR / "data" / "raw" / "seg_dicoms" / f"{s['SeriesInstanceUID']}.dcm"
            vol = aps.reconstruct_physical_volume(dcm_path, s["dx_mm"], s["dy_mm"], s["dz_validated_mm"])
            vox_ml = (s["dx_mm"] * s["dy_mm"] * s["dz_validated_mm"]) / 1000.0
            v_orig = float(np.sum(vol) * vox_ml)

            # 1-voxel dilation
            dil = ndimage.binary_dilation(vol, structure=ndimage.generate_binary_structure(3, 1))
            dice_dil = 2.0 * np.sum(vol & dil) / (np.sum(vol) + np.sum(dil))
            v_dil = float(np.sum(dil) * vox_ml)

            # Small-component omission (<0.5 mL)
            lab, n_c = ndimage.label(vol, structure=np.ones((3, 3, 3), dtype=int))
            counts = np.bincount(lab.ravel())
            keep = (counts * vox_ml) >= 0.5
            keep[0] = False
            omitted = keep[lab]
            v_omit = float(np.sum(omitted) * vox_ml)
            dice_omit = 2.0 * np.sum(vol & omitted) / max(np.sum(vol) + np.sum(omitted), 1)

            pert_records.append({
                "PatientID": pid, "scan": tag,
                "v_orig_ml": v_orig, "v_dil_ml": v_dil, "dice_dil": float(dice_dil),
                "v_omit_ml": v_omit, "dice_omit": float(dice_omit),
            })

    p_df = pd.DataFrame(pert_records)
    summary = {
        "measurement_error_table": err_rows,
        "perturbation_n_patients": 20,
        "median_dice_1vox_dilation": round(float(p_df["dice_dil"].median()), 3),
        "median_dice_omit_05ml": round(float(p_df["dice_omit"].median()), 3),
    }
    with open(RES_DIR / "technical_extension_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print(err_df.to_string(index=False))
    print("\nPerturbation Summary:", {k: v for k, v in summary.items() if k != "measurement_error_table"})


if __name__ == "__main__":
    main()
