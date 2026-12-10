# ORIGINAL STUDY AUDIT: TCGA-PRAD ENDPOINT ASCERTAINMENT
**Audit Timestamp:** 2026-12-10T04:20:00-06:00  
**Repository Baseline:** `joshdrobert/tcga-prad` (`main` @ `172d217`)  

---

## 1. Independent Verification of Original Numbers
All original numbers reported in the TCGA-PRAD oral sprint (`ORAL_SPRINT_METRICS.json`) were independently verified against the repository's `src/run_oral_sprint_analysis.py` and `pytest tests/` (31 passed, 1 skipped):

- **Total Screened Radical Prostatectomy Cases:** $N = 314$
- **Definitive Adjudicated Cohort:** $N = 261$ ($70$ recurrence events, $191$ double-negatives)
- **Complete-Case Paired Molecular Subcohort:** $N = 187$ ($44$ harmonized recurrence events, $143$ non-events)
- **13-Transcript Panel:** `BRCA1`, `SPOP`, `FOXA1`, `MYC`, `BRCA2`, `TP53`, `KLK3`, `ATM`, `ERG`, `NKX3-1`, `AR`, `PTEN`, `CHEK2` (`FOLH1` is **not** in this panel).
- **Frozen Common 5-Fold Cross-Validation ($N=187$):**
  - **Naive BCR-Status-Only ($25$ events):** Clinical AUROC $= 0.6540$ ($95\%$ CI: $0.5266\text{--}0.7721$); Clinical+RNA AUROC $= 0.7457$ ($95\%$ CI: $0.6197\text{--}0.8536$); $\Delta\text{AUROC} = +0.0917$ ($95\%$ CI: $+0.0001\text{--}+0.1924$).
  - **Multi-Source Harmonized Recurrence ($44$ events):** Clinical AUROC $= 0.7069$ ($95\%$ CI: $0.6197\text{--}0.7856$); Clinical+RNA AUROC $= 0.6917$ ($95\%$ CI: $0.5898\text{--}0.7865$); $\Delta\text{AUROC} = -0.0153$ ($95\%$ CI: $-0.0861\text{--}+0.0509$).
  - **Between-Endpoint Difference-in-Differences ($\Delta\Delta\text{AUROC}$):** $+0.1070$ ($95\%$ CI: $+0.0111\text{--}+0.2013$, $1,500$ paired patient-level bootstrap resamples).
- **19 Discordant Cases:** $17/19$ ($89.5\%$) pT3/T4, $12/19$ ($63.2\%$) Gleason $\ge 8$ (mean $8.16$).

## 2. Rejection Reason & Extension Rationale
- **TWC2027 Committee Rejection:** *"Although the study addresses prognostic modeling in prostate cancer, it does not include PSMA imaging or radioligand therapy outcome data. Its direct relevance to the scientific scope of TWC2027 is therefore limited."*
- **Extension Strategy:** Preserve the TCGA-PRAD methodological baseline intact as a complementary cohort, and execute a primary quantitative PSMA PET/CT endpoint-sensitivity study on the open-access TCIA `PSMA-PET-CT-Lesions` cohort ($N=597$ scans, $378$ patients).
