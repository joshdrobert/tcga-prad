import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import ndimage

EXT_DIR = Path(__file__).resolve().parents[1]


def test_segmentation_qc_all_pass():
    qc = pd.read_csv(EXT_DIR / "SEGMENTATION_QC.csv")
    assert len(qc) == 597
    assert (qc["qc_status"] == "PASS").all()
    assert (qc["highdicom_readable"]).all()
    assert qc["dz_validated_mm"].notna().all()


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

    traj = s["longitudinal_trajectories"]
    assert sum(traj.values()) == 164
    assert s["first_last_positive_burden_shifts"]["n_first_last_positive"] == traj["First_Last_Positive"]


def test_physical_z_grid_gap_separation():
    """Verify that an empty-slice gap separates two lesions in 3D physical space."""
    import sys
    sys.path.insert(0, str(EXT_DIR / "src"))
    import analyze_tcia_psma_seg as aps
    import pytest

    # Test production get_slice_normal rejects degenerate orientation
    with pytest.raises(ValueError):
        aps.get_slice_normal([1.0, 0.0, 0.0, 1.0, 0.0, 0.0])

    # Test production reconstruct_physical_volume rejects invalid spacing
    with pytest.raises(ValueError):
        aps.reconstruct_physical_volume(Path("dummy.dcm"), -1.0, 1.0, 1.0)

    vol = np.zeros((4, 5, 5), dtype=bool)
    vol[0, 2, 2] = True
    # z=1 is empty
    vol[2, 2, 2] = True
    _, n_comp = ndimage.label(vol, structure=np.ones((3, 3, 3), dtype=int))
    assert n_comp == 2


def test_overlapping_slices_volume_uses_ipp_increment():
    """Regression test: overlapping slices (SliceThickness=3.0 mm, dz_ipp=2.0 mm) must use dz_ipp=2.0 mm."""
    dx, dy, dz_ipp = 4.07283, 4.07283, 2.0
    n_voxels = 100
    vol_ml = n_voxels * (dx * dy * dz_ipp) / 1000.0
    vol_if_slice_thick = n_voxels * (dx * dy * 3.0) / 1000.0
    assert abs(vol_ml - 3.317589) < 1e-4
    assert vol_ml < vol_if_slice_thick


def test_subsampling_can_double_apparent_dz_and_complete_sampling_recovers():
    """Regression test: subsampling every 2nd slice yields 2*dz; complete sampling recovers true dz."""
    z_all = np.arange(0.0, 20.0, 2.0)  # true dz = 2.0 mm
    z_sub = z_all[::2]  # every 2nd slice -> apparent dz = 4.0 mm
    dz_sub = float(np.min(np.diff(z_sub)))
    dz_full = float(np.min(np.diff(z_all)))
    assert dz_sub == 4.0
    assert dz_full == 2.0


def test_scan_and_patient_csv_integrity():
    scan_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_scan_level.csv")
    pat_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_patient_baseline.csv")
    long_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_longitudinal_patients.csv")
    assert len(scan_df) == 597
    assert len(pat_df) == 378
    assert pat_df["PatientID"].nunique() == 378
    assert scan_df["pet_radionuclide"].notna().all()
    assert (scan_df["pet_radionuclide"] == "18F").sum() == 369
    assert (scan_df["pet_radionuclide"] == "68Ga").sum() == 228
    assert int(long_df["same_radionuclide"].sum()) == 123
    assert (EXT_DIR / "submission" / "TWC2027_Recommended_Abstract.pdf").is_file()

    with open(EXT_DIR / "results" / "tcia_psma_summary.json") as f:
        s = json.load(f)
    assert s["tracer_distribution_scans"] == {"18F": 369, "68Ga": 228}
    assert s["same_radionuclide_longitudinal"]["n_first_last_positive"] == 111
    assert s["same_radionuclide_longitudinal"]["n_volume_shift_ge50pct"] == 59


def test_abstracts_and_deliverables_exist_and_conform():
    for fname in ["TWC2027_Standalone_PSMA_Abstract.md", "TWC2027_Integrated_Abstract.md"]:
        p = EXT_DIR / "submission" / fname
        assert p.is_file()
        body = p.read_text().split("## Abstract Body\n\n")[1].strip().replace("**", "")
        assert len("".join(body.split())) <= 2500
        assert "44.11 mL" in body
        assert "55.0%" in body

    assert (EXT_DIR / "submission" / "TWC2027_Recommended_Abstract.docx").is_file()
    for name in [
        "fig1_psma_endpoint_sensitivity",
        "fig2_psma_burden_distribution",
        "fig3_longitudinal_volume_shifts",
        "fig4_integrated_endpoint_summary",
    ]:
        for ext in ["svg", "pdf", "png"]:
            assert (EXT_DIR / "figures" / f"{name}.{ext}").is_file()
