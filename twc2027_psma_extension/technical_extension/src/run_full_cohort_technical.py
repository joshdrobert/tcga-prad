#!/usr/bin/env python3
"""
Full-Cohort (N=140, 280 Scans) Technical Extension:
1. Decision-boundary proximity (-30% or +20%) & partially correlated Gaussian errors (rho=0..1.0).
2. Full 140-patient spacing-aware physical dilation (2, 4, 6 mm), erosion (2, 4, 6 mm),
   and small-component omission (0.1, 0.5, 1.0 mL) with explicit zero-baseline-volume tracking.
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
    out = np.zeros(len(rel), dtype=int)
    out[rel <= -0.30] = 1
    out[rel >= 0.20] = 2
    return out


def physical_dilate_mm(vol: np.ndarray, dx: float, dy: float, dz: float, radius_mm: float) -> np.ndarray:
    pad = int(np.ceil(radius_mm / min(dx, dy, dz))) + 1
    padded = np.pad(vol, pad_width=pad, mode="constant", constant_values=False)
    dist = ndimage.distance_transform_edt(~padded, sampling=(dz, dy, dx))
    return (dist <= radius_mm)[pad:-pad, pad:-pad, pad:-pad]


def physical_erode_mm(vol: np.ndarray, dx: float, dy: float, dz: float, radius_mm: float) -> np.ndarray:
    pad = int(np.ceil(radius_mm / min(dx, dy, dz))) + 1
    padded = np.pad(vol, pad_width=pad, mode="constant", constant_values=False)
    dist = ndimage.distance_transform_edt(padded, sampling=(dz, dy, dx))
    return (dist > radius_mm)[pad:-pad, pad:-pad, pad:-pad]


def omit_small_components(vol: np.ndarray, vox_ml: float, min_ml: float) -> np.ndarray:
    lab, _ = ndimage.label(vol, structure=np.ones((3, 3, 3), dtype=int))
    counts = np.bincount(lab.ravel())
    keep = (counts * vox_ml) >= min_ml
    keep[0] = False
    return keep[lab]


def main():
    long_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_longitudinal_patients.csv")
    fl = long_df[long_df["status_trajectory"] == "First_Last_Positive"].copy()
    v1 = fl["first_vol_ml"].values
    v2 = fl["last_vol_ml"].values
    rel_ref = (v2 - v1) / v1
    cls_ref = classify_recip_vol(rel_ref)

    # 1. Decision-boundary proximity (percentage points to nearest of -30% or +20%)
    dist_pp = np.minimum(np.abs(rel_ref - (-0.30)), np.abs(rel_ref - 0.20)) * 100.0
    prox_stats = {
        f"within_{pp}pp_n": int(np.sum(dist_pp <= pp)) for pp in [2.5, 5, 10, 20]
    }
    prox_stats["median_dist_pp"] = round(float(np.median(dist_pp)), 1)

    # 2. Partially correlated Gaussian errors (SD=10% and 20%, rho in [0, 0.25, 0.5, 0.75, 1.0])
    rng = np.random.RandomState(RANDOM_SEED)
    corr_rows = []
    patient_mc_10_rho0 = None
    for sd in [0.10, 0.20]:
        for rho in [0.0, 0.25, 0.50, 0.75, 1.0]:
            rates = []
            pat_dis = np.zeros(len(v1), dtype=float)
            for _ in range(1500):
                z1 = rng.normal(0, 1, len(v1))
                z2 = rho * z1 + np.sqrt(max(1.0 - rho**2, 0.0)) * rng.normal(0, 1, len(v1))
                e1 = np.clip(1.0 + sd * z1, 0.05, 5.0)
                e2 = np.clip(1.0 + sd * z2, 0.05, 5.0)
                rel_mc = (v2 * e2 - v1 * e1) / (v1 * e1)
                dis = (classify_recip_vol(rel_mc) != cls_ref)
                rates.append(np.mean(dis))
                pat_dis += dis
            if sd == 0.10 and rho == 0.0:
                patient_mc_10_rho0 = pat_dis / 1500.0
            corr_rows.append({
                "SD_Pct": int(sd * 100), "Rho": rho,
                "Mean_Disagree_Pct": round(float(np.mean(rates)) * 100, 1),
                "Sim_Int_Low": round(float(np.percentile(rates, 2.5)) * 100, 1),
                "Sim_Int_High": round(float(np.percentile(rates, 97.5)) * 100, 1),
            })
    pd.DataFrame(corr_rows).to_csv(TAB_DIR / "table3_correlated_error_sensitivity.csv", index=False)

    prox_stats["mc10_disagree_le_5pp_pct"] = round(float(np.mean(patient_mc_10_rho0[dist_pp <= 5.0])) * 100, 1)
    prox_stats["mc10_disagree_5_to_10pp_pct"] = round(float(np.mean(patient_mc_10_rho0[(dist_pp > 5.0) & (dist_pp <= 10.0)])) * 100, 1)
    prox_stats["mc10_disagree_gt_10pp_pct"] = round(float(np.mean(patient_mc_10_rho0[dist_pp > 10.0])) * 100, 1)

    # 3. Full 140-patient (280-scan) spatial perturbations
    scan_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_scan_level.csv")
    qc_df = pd.read_csv(EXT_DIR / "SEGMENTATION_QC.csv")
    scan_df = scan_df.merge(qc_df[["SeriesInstanceUID", "dx_mm", "dy_mm", "dz_validated_mm"]], on="SeriesInstanceUID")

    pert_configs = [
        ("dilate_2mm", "dilate", 2.0),
        ("dilate_4mm", "dilate", 4.0),
        ("dilate_6mm", "dilate", 6.0),
        ("erode_2mm", "erode", 2.0),
        ("erode_4mm", "erode", 4.0),
        ("erode_6mm", "erode", 6.0),
        ("omit_0.1ml", "omit", 0.1),
        ("omit_0.5ml", "omit", 0.5),
        ("omit_1.0ml", "omit", 1.0),
    ]

    # Preload 280 masks once for speed & verify against scan_df
    masks = {}
    for pid in fl["PatientID"]:
        g = scan_df[scan_df["PatientID"] == pid].sort_values(["study_date_dt", "StudyInstanceUID"])
        for tag, s in [("first", g.iloc[0]), ("last", g.iloc[-1])]:
            dcm_path = EXT_DIR / "data" / "raw" / "seg_dicoms" / f"{s['SeriesInstanceUID']}.dcm"
            vol = aps.reconstruct_physical_volume(dcm_path, s["dx_mm"], s["dy_mm"], s["dz_validated_mm"])
            vox_ml = (float(s["dx_mm"]) * float(s["dy_mm"]) * float(s["dz_validated_mm"])) / 1000.0
            assert abs(float(np.sum(vol) * vox_ml) - float(s["total_vol_ml"])) < 1e-4
            masks[(pid, tag)] = (vol, float(s["dx_mm"]), float(s["dy_mm"]), float(s["dz_validated_mm"]))

    # Precompute EDT once per mask (3x faster) and run all 9 perturbation configs
    pert_data = {name: {"cons_dis": [], "diff_fu_dis": [], "zero_base": 0, "dices": []} for name, _, _ in pert_configs}
    patient_pert_rows = []

    for pid in fl["PatientID"]:
        v1_m, dx1, dy1, dz1 = masks[(pid, "first")]
        v2_m, dx2, dy2, dz2 = masks[(pid, "last")]
        vox1, vox2 = (dx1 * dy1 * dz1) / 1000.0, (dx2 * dy2 * dz2) / 1000.0
        v1_o, v2_o = float(np.sum(v1_m) * vox1), float(np.sum(v2_m) * vox2)
        c_o = int(classify_recip_vol(np.array([(v2_o - v1_o) / v1_o]))[0])

        pad1 = int(np.ceil(6.0 / min(dx1, dy1, dz1))) + 1
        p1_pad = np.pad(v1_m, pad_width=pad1, mode="constant", constant_values=False)
        d1_out = ndimage.distance_transform_edt(~p1_pad, sampling=(dz1, dy1, dx1))[pad1:-pad1, pad1:-pad1, pad1:-pad1]
        d1_in = ndimage.distance_transform_edt(p1_pad, sampling=(dz1, dy1, dx1))[pad1:-pad1, pad1:-pad1, pad1:-pad1]

        pad2 = int(np.ceil(6.0 / min(dx2, dy2, dz2))) + 1
        p2_pad = np.pad(v2_m, pad_width=pad2, mode="constant", constant_values=False)
        d2_out = ndimage.distance_transform_edt(~p2_pad, sampling=(dz2, dy2, dx2))[pad2:-pad2, pad2:-pad2, pad2:-pad2]
        d2_in = ndimage.distance_transform_edt(p2_pad, sampling=(dz2, dy2, dx2))[pad2:-pad2, pad2:-pad2, pad2:-pad2]

        for name, kind, param in pert_configs:
            if kind == "dilate":
                p1, p2 = (d1_out <= param), (d2_out <= param)
            elif kind == "erode":
                p1, p2 = (d1_in > param), (d2_in > param)
            else:
                p1, p2 = omit_small_components(v1_m, vox1, param), omit_small_components(v2_m, vox2, param)

            v1_p, v2_p = float(np.sum(p1) * vox1), float(np.sum(p2) * vox2)
            d1 = 2.0 * np.sum(v1_m & p1) / max(np.sum(v1_m) + np.sum(p1), 1)
            d2 = 2.0 * np.sum(v2_m & p2) / max(np.sum(v2_m) + np.sum(p2), 1)
            pert_data[name]["dices"].extend([float(d1), float(d2)])

            c_diff = int(classify_recip_vol(np.array([(v2_p - v1_o) / v1_o]))[0])
            pert_data[name]["diff_fu_dis"].append(int(c_diff != c_o))

            if v1_p == 0.0:
                pert_data[name]["zero_base"] += 1
                cons_flag = np.nan
            else:
                c_cons = int(classify_recip_vol(np.array([(v2_p - v1_p) / v1_p]))[0])
                cons_flag = int(c_cons != c_o)
                pert_data[name]["cons_dis"].append(cons_flag)

            patient_pert_rows.append({
                "PatientID": pid, "Perturbation": name,
                "v1_orig_ml": v1_o, "v2_orig_ml": v2_o,
                "v1_pert_ml": v1_p, "v2_pert_ml": v2_p,
                "dice_first": float(d1), "dice_last": float(d2),
                "cls_orig": c_o,
                "disagree_consistent": cons_flag,
                "disagree_diff_fu": int(c_diff != c_o),
                "zero_baseline_excluded": int(v1_p == 0.0),
            })

    pd.DataFrame(patient_pert_rows).to_csv(TAB_DIR / "table5_full_cohort_perturbation_patients.csv", index=False)

    # Paired bootstrap 95% CIs for differential vs consistent (dilate_4mm, erode_4mm)
    paired_cis = {}
    for pname in ["dilate_4mm", "erode_4mm"]:
        d_arr = np.array(pert_data[pname]["diff_fu_dis"], dtype=float)
        c_arr = np.array(pert_data[pname]["cons_dis"], dtype=float)
        diff_arr = d_arr - c_arr
        boots = [np.mean(rng.choice(diff_arr, size=len(diff_arr), replace=True)) for _ in range(1500)]
        paired_cis[pname] = {
            "diff_pp": round(float(np.mean(diff_arr)) * 100, 1),
            "ci95_low_pp": round(float(np.percentile(boots, 2.5)) * 100, 1),
            "ci95_high_pp": round(float(np.percentile(boots, 97.5)) * 100, 1),
        }

    pert_summary_rows = []
    for name, _, _ in pert_configs:
        d = pert_data[name]
        pert_summary_rows.append({
            "Perturbation": name,
            "Median_Dice": round(float(np.median(d["dices"])), 3),
            "Zero_Baseline_Excluded": d["zero_base"],
            "Consistent_Evaluable_N": len(d["cons_dis"]),
            "Consistent_Disagree_N": int(np.sum(d["cons_dis"])),
            "Consistent_Disagree_Pct": round(float(np.mean(d["cons_dis"])) * 100, 1) if d["cons_dis"] else np.nan,
            "Differential_FU_Disagree_N": int(np.sum(d["diff_fu_dis"])),
            "Differential_FU_Disagree_Pct": round(float(np.mean(d["diff_fu_dis"])) * 100, 1),
        })

    pert_df = pd.DataFrame(pert_summary_rows)
    pert_df.to_csv(TAB_DIR / "table4_full_cohort_perturbations.csv", index=False)

    with open(RES_DIR / "full_technical_summary.json", "w") as f:
        json.dump({
            "boundary_proximity": prox_stats,
            "correlated_errors": corr_rows,
            "full_cohort_perturbations": pert_summary_rows,
            "paired_diff_cis": paired_cis,
        }, f, indent=2)

    print("Boundary Proximity:", prox_stats)
    print("Paired Diff CIs:", paired_cis)
    print("\nFull 140-Patient Spatial Perturbations:")
    print(pert_df.to_string(index=False))


if __name__ == "__main__":
    main()
