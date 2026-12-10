# Endpoint Ascertainment Sensitivity Across Prostate Cancer Prognostic Modeling and Quantitative PSMA PET/CT Burden

## Abstract
See `submission/TWC2027_Revised_Abstract.md`.

## 1. Introduction
Artificial intelligence (AI) and molecular biomarkers are increasingly proposed to stratify prostate cancer patients for salvage radiotherapy, PSMA-targeted PET/CT imaging, and radioligand therapy. However, model evaluation and clinical trial endpoints depend heavily on how disease recurrence and imaging burden are operationally defined. We investigated endpoint ascertainment sensitivity across two complementary, independent cohorts: (1) TCGA-PRAD (genomic prognostic modeling) and (2) TCIA `PSMA-PET-CT-Lesions` (quantitative PSMA PET/CT tumor burden).

## 2. Methods
### 2.1 TCGA-PRAD Prognostic Cohort (N=314 Screened, N=187 Paired Molecular)
We reproduced the frozen common 5-fold cross-validation comparison (`N=187`) between a narrower biochemical recurrence (BCR) status-only endpoint (25 events) and a multi-source longitudinal recurrence endpoint (44 events), using 1,500 paired patient-level bootstrap resamples.

### 2.2 TCIA PSMA-PET-CT-Lesions Cohort (N=378 Patients, N=597 Scans)
All 597 DICOM SEG masks were acquired via the official TCIA NBIA REST API. Total PSMA-avid tumor volume (mL) and 26-connected 3D component lesion counts were extracted using `pydicom` and `scipy.ndimage`. Scan-level operational endpoints were evaluated with 1,500 patient-level cluster bootstrap resamples. Longitudinal within-patient trajectories were evaluated across 164 patients with 2 to 7 examinations.

## 3. Results
### 3.1 TCGA-PRAD Endpoint Reversal
Under BCR-status-only labeling, incremental 13-gene RNA AUROC was +0.0917 (0.6540 vs 0.7457; 95% CI +0.0001 to +0.1924). Under multi-source longitudinal adjudication, incremental AUROC reversed to -0.0153 (0.7069 vs 0.6917; 95% CI -0.0861 to +0.0509; contrast +0.1070, 95% CI +0.0111 to +0.2013).

### 3.2 TCIA PSMA PET/CT Burden & Endpoint Sensitivity
Across 597 scans, 539 (90.3%, 95% CI 87.2% to 93.2%) were lesion-positive (median volume 50.9 mL, IQR 6.7 to 324.8 mL; median 8.0 lesions, IQR 2.0 to 46.5). Operational endpoint choice shifted positive classification from 90.3% (any lesion >0 mL) to 73.7% (>=2 lesions), 71.2% (>=5 mL), 55.3% (>=5 lesions), and 54.3% (>=20 mL). Among 164 longitudinal patients, 140 (85.4%) remained persistently lesion-positive, yet 83/140 (59.3%) experienced >=50% relative tumor volume shifts (56 increasing, 27 decreasing).

## 4. Conclusion
Operational endpoint definitions materially alter both genomic prognostic value and PSMA PET/CT disease classification. Quantitative, harmonized endpoints are essential for both prognostic AI validation and theranostic trial design.
