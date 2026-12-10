# DATA PROVENANCE & LICENSING: TWC2027 PSMA PET/CT EXTENSION
**Timestamp:** 2026-12-10T04:21:00-06:00  

## 1. TCIA PSMA-PET-CT-Lesions (`10.7937/R7EP-3X37`)
- **Official Source:** The Cancer Imaging Archive (TCIA), NBIA REST API (`https://services.cancerimagingarchive.net/nbia-api/services/v1/`).
- **License:** Creative Commons Attribution 4.0 International (CC BY 4.0).
- **Acquisition Method:**
  - `getSeries?Collection=PSMA-PET-CT-Lesions` $\rightarrow$ `data/raw/tcia_psma_series.json` (1,791 series: 597 CT, 597 PT, 597 SEG).
  - `getPatientStudy?Collection=PSMA-PET-CT-Lesions` $\rightarrow$ `data/raw/tcia_psma_patient_study.json` (597 studies, 378 unique patients).
  - `getImage?SeriesInstanceUID=<uid>` $\rightarrow$ 597 DICOM SEG files (~502 MB total) stored locally in `data/raw/seg_dicoms/` (gitignored).
- **Release Date:** `2026-02-13 00:00:00.0` (per NBIA API `DateReleased`).

## 2. TCGA-PRAD (`joshdrobert/tcga-prad`)
- **Official Source:** NCI Genomic Data Commons (GDC), TCGA-PRAD.
- **License:** Open-access TCGA data; secondary analysis.
- **Baseline:** `research/oral_sprint_20261101/artifacts/ORAL_SPRINT_METRICS.json` (commit `7175a85` / `172d217`).

## 3. RSU Clinical Cohort (`10.48510/FK2/IJO02B`)
- **Status:** Restricted (`fileAccessRequest: true`). Not downloaded; no access controls bypassed.
