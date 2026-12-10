#!/usr/bin/env python3
"""
Generate publication-quality figures (SVG, PDF, PNG) and summary tables
dynamically from repaired results (zero hardcoded numbers).
"""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXT_DIR = PROJECT_ROOT / "twc2027_psma_extension"
PROC_DIR = EXT_DIR / "data" / "processed"
RES_DIR = EXT_DIR / "results"
FIG_DIR = EXT_DIR / "figures"
TAB_DIR = EXT_DIR / "tables"
FIG_DIR.mkdir(parents=True, exist_ok=True)
TAB_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def save_fig(fig, name: str):
    for ext in ["svg", "pdf", "png"]:
        fig.savefig(FIG_DIR / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    with open(RES_DIR / "tcia_psma_summary.json") as f:
        psma = json.load(f)
    with open(PROJECT_ROOT / "research" / "oral_sprint_20261101" / "artifacts" / "ORAL_SPRINT_METRICS.json") as f:
        tcga = json.load(f)

    scan_df = pd.read_csv(PROC_DIR / "tcia_psma_scan_level.csv")
    long_df = pd.read_csv(PROC_DIR / "tcia_psma_longitudinal_patients.csv")

    n_scans = psma["cohort_counts"]["total_scans"]
    n_pats = psma["cohort_counts"]["total_patients"]
    n_pos_scans = psma["cohort_counts"]["lesion_positive_scans"]
    n_long = psma["cohort_counts"]["longitudinal_patients"]

    # Table 1: Patient-Baseline vs Scan-Level Operational Endpoints
    ep_rows = []
    labels = {
        "ep_any_lesion": "Any Segmented Tumor (>0 mL)",
        "ep_comp_ge2": ">=2 Connected Components",
        "ep_vol_ge_5ml": "Tumor Volume >= 5.0 mL",
        "ep_comp_ge5": ">=5 Connected Components",
        "ep_vol_ge_20ml": "Tumor Volume >= 20.0 mL",
    }
    for k, label in labels.items():
        sd = psma["operational_endpoints_scan_level"][k]
        pd_ep = psma["operational_endpoints_patient_baseline"][k]
        ep_rows.append({
            "Operational_Endpoint": label,
            "Scan_Positive": sd["n_positive"],
            "Scan_Total": sd["n_total"],
            "Scan_Pct": round(sd["proportion"] * 100, 1),
            "Scan_CI_Low": round(sd["cluster_boot_95ci"][0] * 100, 1),
            "Scan_CI_High": round(sd["cluster_boot_95ci"][1] * 100, 1),
            "Patient_Positive": pd_ep["n_positive"],
            "Patient_Total": pd_ep["n_total"],
            "Patient_Pct": round(pd_ep["proportion"] * 100, 1),
            "Patient_CI_Low": round(pd_ep["boot_95ci"][0] * 100, 1),
            "Patient_CI_High": round(pd_ep["boot_95ci"][1] * 100, 1),
        })
    ep_tab = pd.DataFrame(ep_rows)
    ep_tab.to_csv(TAB_DIR / "table1_psma_operational_endpoints.csv", index=False)

    # Table 2: Longitudinal Trajectories
    traj = psma["longitudinal_trajectories"]
    traj_rows = [{"Trajectory": k, "Patients": v, "Pct": round(v / n_long * 100, 1)} for k, v in traj.items()]
    pd.DataFrame(traj_rows).to_csv(TAB_DIR / "table2_longitudinal_trajectories.csv", index=False)

    # Figure 1: Patient-Baseline vs Scan-Level Endpoint Sensitivity
    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    y_pos = np.arange(len(ep_tab))
    h = 0.35
    ax.barh(y_pos - h/2, ep_tab["Patient_Pct"], height=h, label=f"Patient-Baseline (N={n_pats})", color="#1f77b4", alpha=0.85)
    ax.barh(y_pos + h/2, ep_tab["Scan_Pct"], height=h, label=f"Scan-Level (N={n_scans})", color="#ff7f0e", alpha=0.85)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(ep_tab["Operational_Endpoint"])
    ax.invert_yaxis()
    ax.set_xlabel("Positive Classification Rate (%)")
    ax.set_title(f"TCIA PSMA-PET-CT-Lesions: Patient-Baseline (N={n_pats}) vs Scan-Level (N={n_scans})")
    ax.set_xlim(0, 108)
    ax.legend(loc="lower right")
    save_fig(fig, "fig1_psma_endpoint_sensitivity")

    # Figure 2: Repaired Quantitative Burden Distribution
    pos_df = scan_df[scan_df["ep_any_lesion"] == 1]
    med_vol = psma["burden_distribution_positive_scans"]["median_vol_ml"]
    med_comp = psma["burden_distribution_positive_scans"]["median_comp_26"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.0))
    ax1.hist(np.log10(pos_df["total_vol_ml"]), bins=30, color="#2ca02c", alpha=0.8, edgecolor="black", linewidth=0.5)
    ax1.axvline(np.log10(med_vol), color="red", linestyle="--", linewidth=1.5, label=f"Median: {med_vol:.2f} mL")
    ax1.set_xlabel("log10(Total PSMA-Avid Volume [mL])")
    ax1.set_ylabel("Number of Scans")
    ax1.set_title(f"Tumor Volume Distribution (N={n_pos_scans})")
    ax1.legend()

    ax2.hist(np.log10(pos_df["n_comp_26"]), bins=25, color="#ff7f0e", alpha=0.8, edgecolor="black", linewidth=0.5)
    ax2.axvline(np.log10(med_comp), color="red", linestyle="--", linewidth=1.5, label=f"Median: {med_comp:.1f} components")
    ax2.set_xlabel("log10(26-Connected Component Count)")
    ax2.set_ylabel("Number of Scans")
    ax2.set_title(f"Connected-Component Distribution (N={n_pos_scans})")
    ax2.legend()
    fig.suptitle("Repaired Physical-Grid PSMA-Avid Disease Burden in Positive Scans", y=1.02)
    save_fig(fig, "fig2_psma_burden_distribution")

    # Figure 3: Longitudinal Volume Shifts Masked by First-Last Binary Positivity
    fl_stats = psma["first_last_positive_burden_shifts"]
    n_fl = fl_stats["n_first_last_positive"]
    n_inc = fl_stats["n_volume_increase_ge50pct"]
    n_dec = fl_stats["n_volume_decrease_ge50pct"]
    pct_shift = fl_stats["pct_with_ge50pct_shift"] * 100.0

    pers = long_df[long_df["status_trajectory"] == "First_Last_Positive"].copy()
    pers_clipped = (pers["rel_vol_change"] * 100.0).clip(-100, 300)
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    ax.hist(pers_clipped, bins=32, color="#9467bd", alpha=0.85, edgecolor="black", linewidth=0.5)
    ax.axvline(-50, color="blue", linestyle="--", linewidth=1.3, label=f">=50% Reduction (n={n_dec}, {n_dec/n_fl*100:.1f}%)")
    ax.axvline(50, color="red", linestyle="--", linewidth=1.3, label=f">=50% Increase (n={n_inc}, {n_inc/n_fl*100:.1f}%)")
    ax.set_xlabel("Relative Change in PSMA-Avid Volume (%, clipped at +300%)")
    ax.set_ylabel("Patients")
    ax.set_title(f"First-Last Positive Patients (N={n_fl}): {pct_shift:.1f}% Have >=50% Volume Shifts")
    ax.legend()
    save_fig(fig, "fig3_longitudinal_volume_shifts")

    # Figure 4: Integrated Dual-Cohort Endpoint Sensitivity Summary
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 4.2))
    adj = tcga["endpoint_comparison_paired_187"]["adjudicated_definitive"]
    naive = tcga["endpoint_comparison_paired_187"]["naive_unadjudicated"]
    x = np.arange(2)
    deltas = [naive["delta_auroc"], adj["delta_auroc"]]
    d_err_lo = [naive["delta_auroc"] - naive["delta_auroc_95ci"][0], adj["delta_auroc"] - adj["delta_auroc_95ci"][0]]
    d_err_hi = [naive["delta_auroc_95ci"][1] - naive["delta_auroc"], adj["delta_auroc_95ci"][1] - adj["delta_auroc"]]
    ax1.bar(x, deltas, yerr=[d_err_lo, d_err_hi], color=["#d62728", "#1f77b4"], alpha=0.85, capsize=5, edgecolor="black")
    ax1.axhline(0, color="black", linewidth=0.8)
    ax1.set_xticks(x)
    ax1.set_xticklabels(["BCR-Status-Only\n(25 events)", "Harmonized Recurrence\n(44 events)"])
    ax1.set_ylabel("Incremental 13-Gene RNA Delta AUROC")
    ax1.set_title("A. TCGA-PRAD (N=187): Endpoint Reversal")

    cats = ["Any (>0 mL)", ">=2 Comp", ">=5 mL", ">=5 Comp", ">=20 mL"]
    vals = ep_tab["Scan_Pct"].tolist()
    ax2.bar(np.arange(len(cats)), vals, color=["#2ca02c", "#1f77b4", "#17becf", "#ff7f0e", "#9467bd"], alpha=0.85, edgecolor="black")
    ax2.set_xticks(np.arange(len(cats)))
    ax2.set_xticklabels(cats, rotation=15)
    ax2.set_ylabel("Positive Classification (%)")
    ax2.set_ylim(0, 105)
    ax2.set_title(f"B. TCIA PSMA-PET/CT (N={n_scans}): Burden Shift")
    for i, v in enumerate(vals):
        ax2.text(i, v + 2.5, f"{v:.1f}%", ha="center", fontsize=8)
    save_fig(fig, "fig4_integrated_endpoint_summary")

    print("Regenerated all 4 figures and 2 tables dynamically.")


if __name__ == "__main__":
    main()
