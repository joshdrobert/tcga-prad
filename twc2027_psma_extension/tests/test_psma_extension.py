import json
from pathlib import Path
import pandas as pd

EXT_DIR = Path(__file__).resolve().parents[1]


def test_tcia_psma_summary_invariants():
    with open(EXT_DIR / "results" / "tcia_psma_summary.json") as f:
        s = json.load(f)

    c = s["cohort_counts"]
    assert c["total_patients"] == 378
    assert c["total_scans"] == 597
    assert c["lesion_positive_scans"] == 539
    assert c["lesion_negative_scans"] == 58
    assert c["single_scan_patients"] + c["longitudinal_patients"] == c["total_patients"]
    assert c["longitudinal_patients"] == 164

    # Check longitudinal sum
    traj = s["longitudinal_trajectories"]
    assert sum(traj.values()) == 164
    assert s["persistent_positive_burden_shifts"]["n_persistent_positive"] == traj["Persistent_Positive"]


def test_scan_and_patient_csv_integrity():
    scan_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_scan_level.csv")
    pat_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_patient_baseline.csv")
    assert len(scan_df) == 597
    assert len(pat_df) == 378
    assert pat_df["PatientID"].nunique() == 378


def test_figures_and_tables_exist():
    for name in [
        "fig1_psma_endpoint_sensitivity",
        "fig2_psma_burden_distribution",
        "fig3_longitudinal_volume_shifts",
        "fig4_integrated_endpoint_summary",
    ]:
        for ext in ["svg", "pdf", "png"]:
            assert (EXT_DIR / "figures" / f"{name}.{ext}").is_file()
    assert (EXT_DIR / "tables" / "table1_psma_operational_endpoints.csv").is_file()
    assert (EXT_DIR / "tables" / "table2_longitudinal_trajectories.csv").is_file()
