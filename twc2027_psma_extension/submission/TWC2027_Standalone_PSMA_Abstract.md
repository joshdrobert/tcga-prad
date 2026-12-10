# TWC2027 Standalone PSMA Abstract (Version B — Recommended)

**Title:** Beyond Binary Positivity: Quantitative Endpoint Sensitivity in Whole-Body PSMA PET/CT

**Track:** Artificial Intelligence (AI) / Prostate Cancer, including PSMA-Targeted Theranostics

---

## Abstract Body

**Aim:** To quantify how operational imaging endpoint definitions and longitudinal tumor-burden thresholds alter disease classification in whole-body PSMA PET/CT examinations.

**Material & Methods:** We audited 597 whole-body PSMA PET/CT DICOM segmentation masks from 378 patients in the open-access TCIA PSMA-PET-CT-Lesions collection, including 164 longitudinal patients with 2 to 7 examinations (383 scans). Because 409 of 597 files stored sparse slices with nonuniform z-spacing, all masks were reconstructed onto a uniform physical 3D grid using validated voxel spacing. We extracted total PSMA-avid tumor volume (mL) and 3D connected-component counts (26-connectivity; sensitivity tested with 6- and 18-connectivity and >=0.1 mL filtering). Patient-baseline (N=378) and scan-level (N=597) positivity rates were estimated with 1,500 patient-cluster bootstrap resamples.

**Results:** At patient baseline, 359/378 patients (95.0%, 95% CI 92.7% to 97.0%) had any segmented tumor (>0 mL), compared with 539/597 scans (90.3%, 95% CI 87.2% to 93.2%) at scan level. Among positive scans, median PSMA-avid tumor volume was 44.11 mL (IQR 5.89 to 247.64 mL) and median connected-component count was 8.0 (IQR 2.0 to 48.0). Operational endpoint choice shifted scan-level positivity from 90.3% (>0 mL) to 74.0% (>=2 components), 69.3% (>=5 mL), 55.8% (>=5 components), and 53.3% (>=20 mL), with corresponding patient-baseline shifts from 95.0% to 76.7%, 71.2%, 55.6%, and 51.9%. Among 164 longitudinal patients, 140 (85.4%) were positive at both first and last scans (134 positive on all intervening scans); however, 77/140 (55.0%) experienced >=50% relative tumor volume shifts (48/140 [34.3%] >=50% increase; 29/140 [20.7%] >=50% decrease).

**Conclusion:** Binary PSMA positivity masks >=50% tumor volume shifts in 55.0% of first-to-last positive patients, and operational thresholds alter classification by over 37 percentage points. Quantitative, physically validated endpoints are essential for PSMA-targeted theranostic trials.
