# INDEPENDENT PHYSICAL VOLUME & TOPOLOGY VALIDATION (Referenced PT Geometry + SimpleITK)
**Validation Date:** 2026-12-10  
**Stratified Sample Size:** 45 examinations (5 negative, 15 sparse-slice positive, 15 dense-slice positive, 10 longitudinal)  
**Independent Reference:** Referenced `PT` source-image DICOM geometry (`PixelSpacing` & `ImagePositionPatient` inter-slice increment) + `SimpleITK==2.5.8`

## Agreement Statistics
- **Physical Tumor Volume (mL) Agreement vs Referenced PT Geometry:** **44 / 45 (97.8%)**
  - **Maximum Absolute Volume Discrepancy:** **15.696359 mL**
  - **Maximum Relative Volume Discrepancy:** **100.000000%**
- **Per-Examination CSV:** `INDEPENDENT_VOLUME_VALIDATION.csv`
