#!/usr/bin/env python3
"""
Clinical Extension Analysis Engine:
1. RECIP-informed quantitative volume thresholds (-30% reduction, +20% increase)
2. Comprehensive threshold sensitivity (10%, 20%, 30%, 40%, 50%, 75%, 90%)
3. Acquisition consistency (same_radionuclide, same_scanner, combined)
4. Imaging interval analysis (days between first and last scans, Spearman rho)
5. Consecutive-scan pairs (N=219) & >=3-scan trajectory analysis (N=32)
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parents[3]
BASE_PROC = PROJECT_ROOT / "twc2027_psma_extension" / "data" / "processed"
CLIN_DIR = PROJECT_ROOT / "twc2027_psma_extension" / "clinical_extension"
RES_DIR = CLIN_DIR / "results"
TAB_DIR = CLIN_DIR / "tables"
RES_DIR.mkdir(parents=True, exist_ok=True)
TAB_DIR.mkdir(parents=True, exist_ok=True)

RANDOM_SEED = 42


def boot_ci(arr: np.ndarray, B: int = 1500) -> tuple[float, float, float]:
    rng = np.random.RandomState(RANDOM_SEED)
    est = float(np.mean(arr))
    b = [np.mean(rng.choice(arr, size=len(arr), replace=True)) for _ in range(B)]
    return est, float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def cluster_boot_ci(df: pd.DataFrame, col: str, B: int = 1500) -> tuple[float, float, float]:
    rng = np.random.RandomState(RANDOM_SEED)
    pids = df["PatientID"].unique()
    grp = {p: g[col].values for p, g in df.groupby("PatientID")}
    est = float(df[col].mean())
    b = [np.mean(np.concatenate([grp[p] for p in rng.choice(pids, size=len(pids), replace=True)])) for _ in range(B)]
    return est, float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def main():
    scan_df = pd.read_csv(BASE_PROC / "tcia_psma_scan_level.csv")
    long_df = pd.read_csv(BASE_PROC / "tcia_psma_longitudinal_patients.csv")
    scan_df["study_date_dt"] = pd.to_datetime(scan_df["StudyDate"])

    # Merge first/last dates, scanners, radionuclides
    long_scans = scan_df[scan_df["total_patient_scans"] >= 2].sort_values(["PatientID", "study_date_dt", "StudyInstanceUID"])

    pat_meta = []
    consec_rows = []
    traj3_rows = []

    for pid, g in long_scans.groupby("PatientID"):
        g = g.sort_values(["study_date_dt", "StudyInstanceUID"]).reset_index(drop=True)
        first, last = g.iloc[0], g.iloc[-1]
        elapsed_days = float((last["study_date_dt"] - first["study_date_dt"]).days)
        same_scanner_model = (first["model_name"] == last["model_name"])
        same_rad = (first["pet_radionuclide"] == last["pet_radionuclide"])
        pat_meta.append({
            "PatientID": pid,
            "elapsed_days": elapsed_days,
            "same_scanner_model": same_scanner_model,
            "same_rad_and_scanner_model": same_rad and same_scanner_model,
        })

        # Consecutive pairs
        for i in range(len(g) - 1):
            s1, s2 = g.iloc[i], g.iloc[i + 1]
            v1, v2 = float(s1["total_vol_ml"]), float(s2["total_vol_ml"])
            both_pos = int(v1 > 0 and v2 > 0)
            rel = (v2 - v1) / v1 if v1 > 0 else np.nan
            consec_rows.append({
                "PatientID": pid,
                "pair_idx": i + 1,
                "v1_ml": v1,
                "v2_ml": v2,
                "delta_ml": v2 - v1,
                "rel_change": rel,
                "both_pos": both_pos,
                "dec_30": int(both_pos and rel <= -0.30),
                "inc_20": int(both_pos and rel >= 0.20),
                "days": float((s2["study_date_dt"] - s1["study_date_dt"]).days),
                "same_rad": (s1["pet_radionuclide"] == s2["pet_radionuclide"]),
                "same_scanner_model": (s1["model_name"] == s2["model_name"]),
            })

        # >=3-scan trajectories
        if len(g) >= 3 and first["total_vol_ml"] > 0:
            vols = g["total_vol_ml"].values
            rels = (vols - vols[0]) / vols[0]
            diffs = np.diff(vols)
            has_reversal = bool(np.any(diffs > 0) and np.any(diffs < 0))
            fl_rel = (vols[-1] - vols[0]) / vols[0]
            fl_quiet = (-0.30 < fl_rel < 0.20)
            inter_30_dec = bool(np.any(rels[1:-1] <= -0.30))
            inter_20_inc = bool(np.any(rels[1:-1] >= 0.20))
            traj3_rows.append({
                "PatientID": pid,
                "n_scans": len(g),
                "baseline_ml": float(vols[0]),
                "peak_to_trough_ml": float(np.max(vols) - np.min(vols)),
                "max_red_pct": float(np.min(rels) * 100.0),
                "max_inc_pct": float(np.max(rels) * 100.0),
                "has_reversal": has_reversal,
                "fl_quiet_but_inter_shift": bool(fl_quiet and (inter_30_dec or inter_20_inc)),
            })

    meta_df = pd.DataFrame(pat_meta)
    fl = long_df.merge(meta_df, on="PatientID")
    fl_pos = fl[fl["status_trajectory"] == "First_Last_Positive"].copy()

    # 1. RECIP-informed thresholds (-30% reduction, +20% increase)
    dec30 = (fl_pos["rel_vol_change"] <= -0.30).astype(int).values
    inc20 = (fl_pos["rel_vol_change"] >= 0.20).astype(int).values
    either_recip = ((fl_pos["rel_vol_change"] <= -0.30) | (fl_pos["rel_vol_change"] >= 0.20)).astype(int).values

    dec30_df = fl_pos[fl_pos["rel_vol_change"] <= -0.30]
    inc20_df = fl_pos[fl_pos["rel_vol_change"] >= 0.20]

    recip_res = {
        "n_first_last_positive": int(len(fl_pos)),
        "dec_30pct": {
            "n": int(dec30.sum()),
            "prop": boot_ci(dec30)[0],
            "ci95": list(boot_ci(dec30)[1:]),
            "median_abs_delta_ml": float(dec30_df["delta_vol_ml"].median()),
            "iqr_abs_delta_ml": [float(dec30_df["delta_vol_ml"].quantile(0.25)), float(dec30_df["delta_vol_ml"].quantile(0.75))],
        },
        "inc_20pct": {
            "n": int(inc20.sum()),
            "prop": boot_ci(inc20)[0],
            "ci95": list(boot_ci(inc20)[1:]),
            "median_abs_delta_ml": float(inc20_df["delta_vol_ml"].median()),
            "iqr_abs_delta_ml": [float(inc20_df["delta_vol_ml"].quantile(0.25)), float(inc20_df["delta_vol_ml"].quantile(0.75))],
        },
        "either_dec30_or_inc20": {"n": int(either_recip.sum()), "prop": boot_ci(either_recip)[0], "ci95": list(boot_ci(either_recip)[1:])},
    }

    # 2. Comprehensive threshold sensitivity (10% to 90%)
    thresh_rows = []
    for thr in [0.10, 0.20, 0.30, 0.40, 0.50, 0.75, 0.90]:
        d_arr = (fl_pos["rel_vol_change"] <= -thr).astype(int).values
        i_arr = (fl_pos["rel_vol_change"] >= thr).astype(int).values
        e_arr = ((fl_pos["rel_vol_change"] <= -thr) | (fl_pos["rel_vol_change"] >= thr)).astype(int).values
        ed, ld, hd = boot_ci(d_arr)
        ei, li, hi = boot_ci(i_arr)
        ee, le, he = boot_ci(e_arr)
        thresh_rows.append({
            "Threshold_Pct": int(thr * 100),
            "Dec_N": int(d_arr.sum()), "Dec_Pct": round(ed * 100, 1), "Dec_CI_Low": round(ld * 100, 1), "Dec_CI_High": round(hd * 100, 1),
            "Inc_N": int(i_arr.sum()), "Inc_Pct": round(ei * 100, 1), "Inc_CI_Low": round(li * 100, 1), "Inc_CI_High": round(hi * 100, 1),
            "Either_N": int(e_arr.sum()), "Either_Pct": round(ee * 100, 1), "Either_CI_Low": round(le * 100, 1), "Either_CI_High": round(he * 100, 1),
        })
    pd.DataFrame(thresh_rows).to_csv(TAB_DIR / "table1_threshold_sensitivity.csv", index=False)

    # 3. Acquisition consistency subgroups
    acq_res = {}
    for name, sub in [
        ("same_radionuclide", fl_pos[fl_pos["same_radionuclide"]]),
        ("same_scanner_model", fl_pos[fl_pos["same_scanner_model"]]),
        ("same_rad_and_scanner_model", fl_pos[fl_pos["same_rad_and_scanner_model"]]),
        ("interval_le_180d", fl_pos[fl_pos["elapsed_days"] <= 180]),
        ("interval_gt_180d", fl_pos[fl_pos["elapsed_days"] > 180]),
        ("baseline_lt_10ml", fl_pos[fl_pos["first_vol_ml"] < 10.0]),
        ("baseline_ge_10ml", fl_pos[fl_pos["first_vol_ml"] >= 10.0]),
    ]:
        arr = ((sub["rel_vol_change"] <= -0.30) | (sub["rel_vol_change"] >= 0.20)).astype(int).values
        e, lo, hi = boot_ci(arr)
        acq_res[name] = {"n": int(len(sub)), "either_dec30_or_inc20_n": int(arr.sum()), "prop": e, "ci95": [lo, hi]}

    # 4. Imaging interval analysis
    rho_abs, p_abs = stats.spearmanr(fl_pos["elapsed_days"], fl_pos["delta_vol_ml"].abs())
    rho_rel, p_rel = stats.spearmanr(fl_pos["elapsed_days"], fl_pos["rel_vol_change"].abs())
    interval_res = {
        "first_last_median_days": float(fl_pos["elapsed_days"].median()),
        "first_last_iqr_days": [float(fl_pos["elapsed_days"].quantile(0.25)), float(fl_pos["elapsed_days"].quantile(0.75))],
        "first_last_range_days": [float(fl_pos["elapsed_days"].min()), float(fl_pos["elapsed_days"].max())],
        "consecutive_pair_median_days": float(consec_df["days"].median()),
        "consecutive_pair_iqr_days": [float(consec_df["days"].quantile(0.25)), float(consec_df["days"].quantile(0.75))],
        "spearman_days_vs_abs_delta_rho": float(rho_abs),
        "spearman_days_vs_abs_delta_p": float(p_abs),
        "spearman_days_vs_abs_rel_rho": float(rho_rel),
        "spearman_days_vs_abs_rel_p": float(p_rel),
    }

    # 5. Consecutive-scan pairs & >=3-scan trajectories
    consec_df = pd.DataFrame(consec_rows)
    consec_pos = consec_df[consec_df["both_pos"] == 1].copy()
    consec_pos["either_recip"] = ((consec_pos["dec_30"] == 1) | (consec_pos["inc_20"] == 1)).astype(int)
    ce, clo, chi = cluster_boot_ci(consec_pos, "either_recip")
    traj3_df = pd.DataFrame(traj3_rows)

    summary = {
        "recip_informed_first_last": recip_res,
        "acquisition_consistency": acq_res,
        "imaging_intervals": interval_res,
        "consecutive_pairs": {
            "total_pairs": int(len(consec_df)),
            "both_pos_pairs": int(len(consec_pos)),
            "either_dec30_or_inc20_n": int(consec_pos["either_recip"].sum()),
            "cluster_prop": ce,
            "cluster_ci95": [clo, chi],
        },
        "trajectories_ge3_scans": {
            "n_patients": int(len(traj3_df)),
            "n_direction_reversals": int(traj3_df["has_reversal"].sum()),
            "n_fl_quiet_with_intermediate_shift": int(traj3_df["fl_quiet_but_inter_shift"].sum()),
            "median_peak_to_trough_ml": float(traj3_df["peak_to_trough_ml"].median()),
        },
    }
    with open(RES_DIR / "clinical_extension_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    traj3_df.to_csv(TAB_DIR / "table2_ge3_scan_trajectories.csv", index=False)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
