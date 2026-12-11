import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

TECH_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TECH_DIR / "src"))
import run_technical_extension as rte
import run_full_cohort_technical as rfct


def test_classify_recip_vol_and_multiplicative_cancellation():
    """Substantive test of RECIP-informed boundaries and identical multiplicative bias cancellation."""
    v1 = np.array([100.0, 100.0, 100.0])
    v2 = np.array([70.0, 120.0, 85.0])  # -30%, +20%, -15%
    rel = (v2 - v1) / v1
    cls = rte.classify_recip_vol(rel)
    assert list(cls) == [1, 2, 0]

    # Identical multiplicative bias (e.g. +25% on both) must cancel out completely
    rel_sys = (v2 * 1.25 - v1 * 1.25) / (v1 * 1.25)
    assert list(rte.classify_recip_vol(rel_sys)) == [1, 2, 0]


def test_anisotropic_physical_dilate_mm():
    """Verify spacing-aware 4.0 mm EDT dilation respects anisotropic (dz, dy, dx) spacing."""
    vol = np.zeros((5, 5, 5), dtype=bool)
    vol[2, 2, 2] = True
    # dx=2, dy=2, dz=5 -> 4.0 mm dilation expands in x,y (2 voxels) but NOT in z (5 mm > 4 mm)
    dil = rte.physical_dilate_mm(vol, dx=2.0, dy=2.0, dz=5.0, radius_mm=4.0)
    assert dil[2, 2, 4] == True   # 2*2mm = 4mm <= 4mm
    assert dil[3, 2, 2] == False  # 1*5mm = 5mm > 4mm


def test_technical_extension_outputs_and_abstract():
    with open(TECH_DIR / "results" / "technical_extension_summary.json") as f:
        s = json.load(f)
    rows = s["measurement_error_table"]
    assert len(rows) == 5
    assert all(r["Systematic_Disagree_Pct"] == 0.0 for r in rows)
    assert rows[1]["Gaussian_SD_Pct"] == 10 and rows[1]["Independent_MC_Mean_Disagree_Pct"] == 10.4
    assert s["disagree_consistent_dil4mm_n"] == 1
    assert s["disagree_differential_dil4mm_n"] == 7

    md = (TECH_DIR / "TWC2027_Technical_Extension_Abstract.md").read_text()
    body = md.split("## Abstract Body\n\n")[1].strip().replace("**", "")
    assert len("".join(body.split())) <= 2500
    assert "10.1%" in body
    assert "42.4%" in body
    assert (TECH_DIR / "figures" / "fig2_representative_patients_mip.png").is_file()


def test_full_cohort_erosion_omission_empty_and_patient_csv():
    """Direct regression tests for physical_erode_mm, omit_small_components, empty masks, and 1,260-row CSV."""
    empty = np.zeros((4, 4, 4), dtype=bool)
    assert np.sum(rfct.physical_erode_mm(empty, 2.0, 2.0, 2.0, 2.0)) == 0
    assert np.sum(rfct.omit_small_components(empty, 0.008, 0.1)) == 0

    df_pat = pd.read_csv(TECH_DIR / "tables" / "table5_full_cohort_perturbation_patients.csv")
    assert len(df_pat) == 140 * 9

    with open(TECH_DIR / "results" / "full_technical_summary.json") as f:
        fs = json.load(f)
    assert fs["boundary_proximity"]["mc10_disagree_le_5pp_pct"] > fs["boundary_proximity"]["mc10_disagree_gt_10pp_pct"]
    assert fs["paired_diff_cis"]["dilate_4mm"]["diff_pp"] == 16.4
    assert fs["paired_diff_cis"]["erode_4mm"]["diff_pp"] == 21.4
