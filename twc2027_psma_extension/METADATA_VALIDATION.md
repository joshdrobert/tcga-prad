# METADATA VALIDATION: TCIA PSMA-PET-CT-LESIONS
**Date:** 2026-12-11  
**Total Examinations:** 597 (378 unique patients)  
**Official Metadata TSV:** `PSMA-PET-CT-Lesions-CLINICAL_v01_20251118.tsv` (SHA-256: `737bf9666814a2f90c7201f42ae2f0a2f8e049901a3773b322fa4182b89fbb99`)

## 1. Radionuclide Completeness (100.0% Reconciled)
- **18F-PSMA:** **369 / 597 (61.8%)**
- **68Ga-PSMA:** **228 / 597 (38.2%)**
- **Unmatched / Duplicate Keys / Conflicts:** **0** (100% one-to-one join on `PatientID` + `StudyDate`).

## 2. PET Acquisition Device Distribution (From `PT` Series)
- **SIEMENS Biograph mCT Flow 20:** 251 / 597 (42.0%) — validated `dz = 2.00 mm`
- **GE MEDICAL SYSTEMS Discovery 690:** 230 / 597 (38.5%) — validated `dz = 3.27 mm`
- **SIEMENS Biograph 64-4R TruePoint:** 116 / 597 (19.4%) — validated `dz = 5.00 mm`
