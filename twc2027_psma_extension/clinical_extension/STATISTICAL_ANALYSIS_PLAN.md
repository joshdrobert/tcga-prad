# STATISTICAL ANALYSIS PLAN (SAP): CLINICAL EXTENSION
**Timestamp:** 2026-12-11T14:03:00-06:00 (Pre-registered prior to executing clinical extension analyses)  
**Frozen Baseline:** `twc2027_psma_extension/` @ commit `9340294`  
**Cohort:** TCIA `PSMA-PET-CT-Lesions` ($N=164$ longitudinal patients, $383$ scans; $140$ first-to-last positive; $32$ patients with $\ge 3$ scans).

## 1. Prespecified Analyses
1. **RECIP-Informed Quantitative Volume Thresholds (Descriptive, Not Clinical RECIP Classification):**
   - Among `First_Last_Positive` ($N=140$) and `All_Scans_Positive` ($N=134$), quantify proportions with $\ge 30\%$ volume reduction and $\ge 20\%$ volume increase (with 1,500 patient-level bootstrap 95% CIs).
2. **Comprehensive Threshold Sensitivity:**
   - Evaluate relative volume increases and decreases at `10%`, `20%`, `30%`, `40%`, `50%`, `75%`, and `90%` overall, in same-radionuclide ($N=111$), and in baseline $\ge 5$ mL / $\ge 10$ mL subgroups.
3. **Acquisition Consistency:**
   - Stratify longitudinal patients by `same_radionuclide`, `same_scanner` (`model_name`), and `same_radionuclide + same_scanner`.
4. **Imaging Interval Analysis:**
   - Compute elapsed days between first and last scans (`study_date_dt`), reporting median, IQR, range, and Spearman correlation with absolute/relative volume change.
5. **Consecutive-Scan & $\ge 3$-Scan Trajectory Analysis:**
   - Analyze all consecutive scan pairs ($N=219$ pairs across $164$ patients) with patient-cluster bootstrap 95% CIs.
   - Among patients with $\ge 3$ scans ($N=32$), quantify peak-to-trough variation, direction reversals, and intermediate $\ge 30\%$/$\ge 20\%$ shifts missed by first-to-last comparison.
