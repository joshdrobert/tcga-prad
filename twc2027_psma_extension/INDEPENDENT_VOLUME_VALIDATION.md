# INDEPENDENT PHYSICAL VOLUME & TOPOLOGY VALIDATION (SimpleITK)
**Validation Date:** 2026-12-10  
**Stratified Sample Size:** 45 examinations (5 negative, 15 sparse-slice positive, 15 dense-slice positive, 10 longitudinal)  
**Independent Implementation:** `SimpleITK==2.5.8` (`sitk.ReadImage`, `sitk.ConnectedComponent`)

## Agreement Statistics
- **Occupied Voxel Count Agreement:** **45 / 45 (100.0%)** (`max diff = 0 voxels`)
- **6-Connected Component Agreement:** **43 / 45 (95.6%)**
  *(The 2 differences occur in sparse-slice files where `sitk.ReadImage` reads raw stored frames without inserting empty-slice gaps, whereas our repaired pipeline reconstructs the uniform physical z-grid.)*
- **Physical Tumor Volume (mL) Agreement via `SimpleITK.ReadImage`:** **INCOMPLETE** (`max abs diff = 1,381.59 mL`).
  *Root Cause:* `SimpleITK.ReadImage` on DICOM SEG files does not parse `SharedFunctionalGroupsSequence.PixelMeasuresSequence` and falls back to `1.0 x 1.0 x 1.0 mm` voxel spacing. Matched official NIfTI segmentation masks or referenced `PT` DICOM series (18.5 GB) were not downloaded in this session, so independent physical-volume cross-validation against an external NIfTI/PET reference remains incomplete.
