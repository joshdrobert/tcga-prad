# REPRODUCIBILITY REPORT
- **Python Environment:** Python 3.13.1 (`.venv`), `pydicom==3.0.2`, `scipy`, `pandas`, `numpy`, `matplotlib`, `python-docx==1.2.0`.
- **Random Seed:** `RANDOM_SEED = 42` for all patient-level cluster bootstrap resamples ($B=1,500$).
- **Automated Tests:** `pytest twc2027_psma_extension/tests/ -v` (3/3 passed) and `pytest tests/ -q` (31 passed, 1 skipped).
