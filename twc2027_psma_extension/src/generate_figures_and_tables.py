#!/usr/bin/env python3
"""
Generate publication-quality figures (SVG, PDF, PNG) and summary tables
for the TWC2027 PSMA PET/CT Study Extension.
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

    # Table 1: Operational Imaging Endpoint Sensitivity
    ep_rows = []
    labels = {
        "ep_any_lesion": "Any PSMA-Avid Lesion (>0 mL)",
        "ep_multi_lesion_ge2": "Multi-Lesion (>=2 Components)",
        "ep_vol_ge_5ml": "Tumor Volume >= 5.0 mL",
        "ep_poly_lesion_ge5": "Polymetastatic (>=5 Components)",
        "ep_vol_ge_20ml": "High Tumor Volume >= 20.0 mL",
    }
    for k, label in labels.items():
        d = psma["operational_endpoints_scan_level"][k]
        ep_rows.append({
            "Operational_Endpoint": label,
            "Positive_Scans": d["n_positive"],
            "Total_Scans": d["n_total"],
            "Proportion_Pct": round(d["proportion"] * 100, 1),
            "Cluster_Boot_95CI_Low_Pct": round(d["cluster_boot_95ci"][0] * 100, 1),
            "Cluster_Boot_95CI_High_Pct": round(d["cluster_boot_95ci"][1] * 100, 1),
        })
    ep_tab = pd.DataFrame(ep_rows)
    ep_tab.to_csv(TAB_DIR / "table1_psma_operational_endpoints.csv", index=False)

    # Table 2: Longitudinal Trajectories
    traj = psma["longitudinal_trajectories"]
    traj_rows = [{"Trajectory": k, "Patients": v, "Pct": round(v / 164 * 100, 1)} for k, v in traj.items()]
    pd.DataFrame(traj_rows).to_csv(TAB_DIR / "table2_longitudinal_trajectories.csv", index=False)

    # Figure 1: Operational Imaging Endpoint Sensitivity (N=597 scans)
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    y_pos = np.arange(len(ep_tab))
    props = ep_tab["Proportion_Pct"].values
    err_low = props - ep_tab["Cluster_Boot_95CI_Low_Pct"].values
    err_high = ep_tab["Cluster_Boot_95CI_High_Pct"].values - props
    bars = ax.barh(y_pos, props, xerr=[err_low, err_high], color="#1f77b4", alpha=0.85, capsize=4, edgecolor="black", linewidth=0.6)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(ep_tab["Operational_Endpoint"])
    ax.invert_yaxis()
    ax.set_xlabel("Positive Classification Rate (%, 95% Patient-Cluster Bootstrap CI)")
    ax.set_title("TCIA PSMA-PET-CT-Lesions (N=597 Scans, 378 Patients):\nOperational Endpoint Sensitivity")
    ax.set_xlim(0, 105)
    for bar, p, n in zip(bars, props, ep_tab["Positive_Scans"]):
        ax.text(p + 3.5, bar.get_y() + bar.get_height() / 2, f"{p:.1f}% ({n}/597)", va="center", fontsize=9)
    save_fig(fig, "fig1_psma_endpoint_sensitivity")

    # Figure 2: PSMA-Avid Tumor Burden Distribution (Positive Scans, N=539)
    pos_df = scan_df[scan_df["ep_any_lesion"] == 1]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.0))
    ax1.hist(np.log10(pos_df["total_vol_ml"]), bins=30, color="#2ca02c", alpha=0.8, edgecolor="black", linewidth=0.5)
    ax1.axvline(np.log10(50.88), color="red", linestyle="--", linewidth=1.5, label="Median: 50.9 mL")
    ax1.set_xlabel("log10(Total PSMA-Avid Volume [mL])")
    ax1.set_ylabel("Number of Scans")
    ax1.set_title("Tumor Volume Distribution (N=539)")
    ax1.legend()

    ax2.hist(np.log10(pos_df["n_components"]), bins=25, color="#ff7f0e", alpha=0.8, edgecolor="black", linewidth=0.5)
    ax2.axvline(np.log10(8.0), color="red", linestyle="--", linewidth=1.5, label="Median: 8 lesions")
    ax2.set_xlabel("log10(Connected-Component Lesion Count)")
    ax2.set_ylabel("Number of Scans")
    ax2.set_title("Lesion Count Distribution (N=539)")
    ax2.legend()
    fig.suptitle("Quantitative PSMA-Avid Disease Burden in Positive Examinations", y=1.02)
    save_fig(fig, "fig2_psma_burden_distribution")

    # Figure 3: Longitudinal Volume Shifts Masked by Persistent Binary Positivity (N=140)
    pers = long_df[long_df["status_trajectory"] == "Persistent_Positive"].copy()
    pers["rel_pct"] = pers["rel_vol_change"] * 100.0
    pers_clipped = pers["rel_pct"].clip(-100, 300)
    fig, ax = plt.subplots(figsize=(7.5, 4.0))
    ax.hist(pers_clipped, bins=32, color="#9467bd", alpha=0.85, edgecolor="black", linewidth=0.5)
    ax.axvline(-50, color="blue", linestyle="--", linewidth=1.3, label=">=50% Reduction (n=27, 19.3%)")
    ax.axvline(50, color="red", linestyle="--", linewidth=1.3, label=">=50% Increase (n=56, 40.0%)")
    ax.set_xlabel("Relative Change in PSMA-Avid Volume (%, clipped at +300%)")
    ax.set_ylabel("Patients")
    ax.set_title("Persistently PSMA-Positive Patients (N=140): 59.3% Have >=50% Volume Shifts")
    ax.legend()
    save_fig(fig, "fig3_longitudinal_volume_shifts")

    # Figure 4: Integrated Dual-Cohort Endpoint Sensitivity Summary
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.0, 4.2))
    # Panel A: TCGA-PRAD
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
    ax1.set_title("A. TCGA-PRAD (N=187): Endpoint Reversal\n(DID = +0.1070, 95% CI: +0.0111 to +0.2013)")

    # Panel B: TCIA PSMA
    cats = ["Any Lesion\n(>0 mL)", ">=2 Lesions", ">=5 Lesions", "Vol >=20 mL"]
    vals = [90.3, 73.7, 55.3, 54.3]
    ax2.bar(np.arange(len(cats)), vals, color=["#2ca02c", "#1f77b4", "#ff7f0e", "#9467bd"], alpha=0.85, edgecolor="black")
    ax2.set_xticks(np.arange(len(cats)))
    ax2.set_xticklabels(cats)
    ax2.set_ylabel("Positive Classification (%)")
    ax2.set_ylim(0, 105)
    ax2.set_title("B. TCIA PSMA-PET/CT (N=597): Burden Shift")
    for i, v in enumerate(vals):
        ax2.text(i, v + 2.5, f"{v:.1f}%", ha="center", fontsize=9)
    save_fig(fig, "fig4_integrated_endpoint_summary")

    print("Generated all 4 figures (SVG, PDF, PNG) and 2 tables cleanly.")


if __name__ == "__main__":
    main()
