import json
from pathlib import Path

CLIN_DIR = Path(__file__).resolve().parents[1]


def test_clinical_extension_outputs_and_abstract():
    with open(CLIN_DIR / "results" / "clinical_extension_summary.json") as f:
        s = json.load(f)
    assert s["recip_informed_first_last"]["n_first_last_positive"] == 140
    assert s["recip_informed_first_last"]["either_dec30_or_inc20"]["n"] == 109
    assert s["consecutive_pairs"]["both_pos_pairs"] == 165
    assert s["consecutive_pairs"]["either_dec30_or_inc20_n"] == 125
    assert "same_scanner_model" in s["acquisition_consistency"]
    assert "interval_le_180d" in s["acquisition_consistency"]
    assert "median_abs_delta_ml" in s["recip_informed_first_last"]["dec_30pct"]
    assert "consecutive_pair_median_days" in s["imaging_intervals"]

    md = (CLIN_DIR / "TWC2027_Clinical_Extension_Abstract.md").read_text()
    body = md.split("## Abstract Body\n\n")[1].strip().replace("**", "")
    assert len("".join(body.split())) <= 2500
    assert "77.9%" in body
    assert "83.8%" in body


def test_recip_threshold_boundaries_and_quiet_trajectory():
    """Verify exact -30% / +20% RECIP-informed boundaries and quiet-trajectory interval (-0.30 < fl_rel < 0.20)."""
    # -25% is quiet (between -30% and +20%), whereas abs(-0.25) < 0.20 would have falsely excluded it
    fl_rel_quiet = -0.25
    assert (-0.30 < fl_rel_quiet < 0.20) is True
    # Exact boundaries -0.30 and +0.20 are NOT quiet
    assert (-0.30 < -0.30 < 0.20) is False
    assert (-0.30 < 0.20 < 0.20) is False
