# CORRECTED RESULTS: ORIGINAL VS REPAIRED QUANTITATIVE FINDINGS
**Date:** 2026-12-10  

| Metric | Original (Unrepaired) | Repaired (Validated Physical Grid) | Explanation of Change |
| :--- | :---: | :---: | :--- |
| **Positive Scans ($N=597$)** | 539 (90.3%) | **539 (90.3%, 95% CI 87.2%–93.2%)** | Unchanged (binary >0 mL) |
| **Patient-Baseline Positive ($N=378$)** | Not reported | **359 (95.0%, 95% CI 92.7%–97.0%)** | Newly added patient-level analysis |
| **Median PSMA-Avid Volume (mL)** | 50.88 mL (IQR 6.69–324.80) | **44.11 mL (IQR 5.89–247.64)** | Corrected `dz` from validated IPP/SliceThickness instead of 1.0 mm fallback |
| **Median Connected Components (26-conn)** | 8.0 (IQR 2.0–46.5) | **8.0 (IQR 2.0–48.0)** | Physical z-grid reconstruction |
| **Scan-Level `>=5 mL`** | 71.2% | **69.3% (95% CI 64.1%–74.4%)** | Corrected physical volume |
| **Scan-Level `>=20 mL`** | 54.3% | **53.3% (95% CI 48.1%–58.8%)** | Corrected physical volume |
| **Longitudinal `First_Last_Positive` ($N=140$) with `>=50%` Volume Shift** | 83/140 (59.3%) | **77/140 (55.0%)** (`48` $\ge 50\%$ inc, `29` $\ge 50\%$ dec) | Corrected physical volume |
