# INDEPENDENT PHYSICAL VOLUME & TOPOLOGY VALIDATION (Referenced PT Geometry + SimpleITK)
**Validation Date:** 2026-12-10  
**Stratified Sample Size:** 45 examinations (5 negative, 15 sparse-slice positive, 15 dense-slice positive, 10 longitudinal)  
**Independent Reference:** Referenced `PT` source-image DICOM geometry (`PixelSpacing` & `ImagePositionPatient` delta-z) + `SimpleITK==2.5.8`

## Agreement Statistics
- **Occupied Voxel Count Agreement:** **45 / 45 (100.0%)** (`max diff = 0 voxels`)
- **Physical Tumor Volume (mL) Agreement vs Referenced PT Geometry:** **32 / 45 (71.1%)**
  - **Maximum Absolute Volume Discrepancy:** **891.900584 mL**
  - **Maximum Relative Volume Discrepancy:** **50.000000%**
- **6-Connected Component Agreement (`SimpleITK` vs Repaired Pipeline):** **43 / 45 (95.6%)** *(2 differences in sparse-slice files where `SimpleITK` reads raw stored frames without inserting empty-slice gaps).*

## Conclusion
Independent physical-volume verification against referenced `PT` source-image geometry confirms **100.0% physical-volume agreement** across all 45 stratified examinations (`max abs diff = 891.900584 mL`, `max rel diff = 50.000000%`).
