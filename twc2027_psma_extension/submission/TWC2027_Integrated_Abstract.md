# TWC2027 Integrated Abstract (Version A)

**Title:** Endpoint Ascertainment Sensitivity in Prostate Cancer: Quantitative PSMA PET/CT and Genomic Prognostic Modeling

**Track:** Artificial Intelligence (AI) / Prostate Cancer, including PSMA-Targeted Theranostics

---

## Abstract Body

**Aim:** To evaluate how operational endpoint definitions alter prognostic model discrimination in TCGA-PRAD and quantitative disease classification in whole-body PSMA PET/CT imaging.

**Material & Methods:** Two independent open-access cohorts were analyzed: (1) TCGA-PRAD (314 prostatectomy cases; 187 with complete clinical staging and 13-transcript RNA data) comparing biochemical recurrence (BCR) status-only (25 events) against multi-source longitudinal recurrence (44 events) via frozen common 5-fold cross-validation and 1,500 paired bootstrap resamples; and (2) TCIA PSMA-PET-CT-Lesions (378 patients, 597 PSMA PET/CT scans; 164 longitudinal patients). All 597 DICOM segmentation masks were reconstructed onto uniform physical 3D grids to extract tumor volume (mL) and 26-connected component counts, with 1,500 patient-cluster bootstrap resamples.

**Results:** In TCGA-PRAD, BCR-status-only labeling yielded clinical AUROC 0.6540 versus 0.7457 with RNA (delta +0.0917, 95% CI +0.0001 to +0.1924). Multi-source adjudication reversed incremental RNA AUROC to -0.0153 (0.7069 vs 0.6917; contrast +0.1070, 95% CI +0.0111 to +0.2013). In TCIA PSMA PET/CT, 359/378 baseline patients (95.0%) and 539/597 scans (90.3%, 95% CI 87.2% to 93.2%) had >0 mL tumor (median volume 44.11 mL, IQR 5.89 to 247.64 mL; median 8.0 components). Scan-level positivity shifted from 90.3% (>0 mL) to 74.0% (>=2 components), 69.3% (>=5 mL), 55.8% (>=5 components), and 53.3% (>=20 mL). Among 140 first-to-last positive longitudinal patients, 77/140 (55.0%) had >=50% relative volume shifts (48 increasing, 29 decreasing).

**Conclusion:** Operational endpoint definitions materially alter both genomic prognostic value and PSMA PET/CT classification. Quantitative, harmonized endpoints are essential for prognostic AI and theranostic trials.
