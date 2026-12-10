# INDEPENDENT VOLUME VALIDATION (SimpleITK vs Repaired Pipeline)
**Validation Date:** 2026-12-10  
**Stratified Sample Size:** 45 examinations (5 negative, 15 sparse-slice positive, 15 dense-slice positive, 10 longitudinal)  
**Independent Implementation:** `SimpleITK==2.5.8` (`sitk.ReadImage`)

## Results
- **Exact Voxel Count Agreement:** **45 / 45 (100.0%)**
- **Maximum Absolute Voxel Discrepancy:** **0 voxels**
- **Conclusion:** Independent SimpleITK decoding confirms 100% voxel-level fidelity of the repaired `highdicom` physical-grid pipeline across negative, sparse, dense, and longitudinal examinations.
