# STATISTICAL ANALYSIS PLAN (SAP): TWC2027 PSMA PET/CT EXTENSION
**Timestamp:** 2026-12-10T04:18:30-06:00 (Pre-registered prior to outcome/burden extraction)  
**Primary Objective:** Evaluate how operational endpoint definitions alter disease classification, prognostic model discrimination, and longitudinal burden characterization across complementary prostate cancer cohorts (TCGA-PRAD $N=187$ and TCIA PSMA-PET-CT-Lesions $N=378$ patients / $597$ examinations).

---

## 1. Study Design & Cohort Separation
- **Cohort 1 (Complementary Prognostic Cohort — TCGA-PRAD):** $N=314$ radical prostatectomy, $N=187$ complete-case clinical + 13-gene RNA.
- **Cohort 2 (Primary Quantitative PSMA Imaging Cohort — TCIA PSMA-PET-CT-Lesions):** $N=378$ unique patients, $N=597$ PSMA PET/CT examinations ($214$ single-exam, $164$ longitudinal patients with $2\text{--}7$ exams).
- **Strict Non-Merging Rule:** Cohorts are analyzed independently as complementary evidence. No patient-level merging or cross-cohort prediction transfer is performed.

## 2. Prespecified Analyses

### Analysis 1: Reproduction of TCGA-PRAD Endpoint Ascertainment Sensitivity
- Reproduce the frozen common 5-fold cross-validation comparison ($N=187$) between:
  - **Naive BCR-status-only** ($25$ events)
  - **Multi-source harmonized recurrence** ($44$ events)
- Report clinical-only AUROC, clinical+RNA AUROC, $\Delta\text{AUROC}$, and $\Delta\Delta\text{AUROC}$ with 1,500 paired patient-level bootstrap 95% CIs.

### Analysis 2: Quantitative PSMA-Avid Tumor Burden & Operational Imaging Endpoint Sensitivity (TCIA, $N=597$ scans / $378$ patients)
- Extract from each DICOM SEG mask:
  - Voxel spacing ($\Delta x, \Delta y, \Delta z$ in mm) and voxel volume ($\text{mL} = \Delta x \Delta y \Delta z / 1000$).
  - **Lesion-positive status** (total segmented volume $> 0$ mL vs $0$ mL).
  - **Total PSMA-avid tumor volume (mL)**.
  - **Connected-component lesion count** (26-connectivity in 3D via `scipy.ndimage.label`).
  - **Largest connected-component volume (mL)**.
- Compare operational imaging endpoints at the **patient-level** (first/baseline scan per patient, $N=378$) and **scan-level** ($N=597$):
  1. `Any_PSMA_Lesion`: $\ge 1$ connected component (volume $> 0$ mL).
  2. `Oligometastatic_vs_Polymetastatic`: $\ge 2$ components or $\ge 5$ components (polymetastatic burden).
  3. `High_Volume_Burden`: Total PSMA-avid tumor volume $\ge 5.0$ mL and $\ge 20.0$ mL.
- Quantify classification discordance across operational definitions, tracer types (`68Ga-PSMA` vs `18F-PSMA`), and patient age.
- Use **patient-level cluster bootstrap ($B=1,500$)** for all scan-level proportions and CIs to account for repeated examinations within patients.

### Analysis 3: Longitudinal Within-Patient Imaging Endpoint Stability ($N=164$ patients, $383$ scans)
- For patients with $\ge 2$ PSMA PET/CT examinations, compute:
  - Baseline-to-last and consecutive-scan changes in lesion positivity (`Pos -> Neg`, `Neg -> Pos`, `Persistent Pos`, `Persistent Neg`).
  - Within-patient changes in total PSMA-avid tumor volume ($\Delta V$ in mL) and connected-component count ($\Delta K$).
  - Discordance between binary positivity stability and quantitative volume/count changes (e.g., patients remaining "PSMA-positive" despite $>50\%$ volume reduction or $>50\%$ volume progression).
- Explicitly label these as **descriptive imaging-burden changes**, not clinical treatment response or progression-free survival, as clinical treatment records are absent in TCIA.

## 3. Leakage & Bias Safeguards
- No lesion-mask-derived features are used to predict mask-derived lesion positivity.
- All scan-level confidence intervals use patient-level cluster bootstrapping.
- Negative and null findings are reported alongside positive findings.
