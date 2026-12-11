import json
from pathlib import Path

TECH_DIR = Path(__file__).resolve().parents[1]


def test_technical_extension_outputs_and_abstract():
    with open(TECH_DIR / "results" / "technical_extension_summary.json") as f:
        s = json.load(f)
    rows = s["measurement_error_table"]
    assert len(rows) == 5
    assert all(r["Systematic_Disagree_Pct"] == 0.0 for r in rows)
    assert rows[1]["Error_Pct"] == 10 and rows[1]["Independent_MC_Disagree_Pct"] == 10.4

    md = (TECH_DIR / "TWC2027_Technical_Extension_Abstract.md").read_text()
    body = md.split("## Abstract Body\n\n")[1].strip().replace("**", "")
    assert len("".join(body.split())) <= 2500
    assert "10.4%" in body
    assert "0.639" in body
