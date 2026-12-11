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

    md = (CLIN_DIR / "TWC2027_Clinical_Extension_Abstract.md").read_text()
    body = md.split("## Abstract Body\n\n")[1].strip().replace("**", "")
    assert len("".join(body.split())) <= 2500
    assert "77.9%" in body
    assert "83.8%" in body
