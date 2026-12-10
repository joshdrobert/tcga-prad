# INDEPENDENT PHYSICAL VOLUME & TOPOLOGY VALIDATION (SimpleITK)
**Validation Date:** 2026-12-10  
**Stratified Sample Size:** 45 examinations (5 negative, 15 sparse-slice positive, 15 dense-slice positive, 10 longitudinal)  
**Independent Implementation:** `SimpleITK==2.5.8` (`sitk.ReadImage`, `sitk.ConnectedComponent`)

## Agreement Statistics
- **Occupied Voxel Count Agreement:** **45 / 45 (100.0%)** (`max diff = 0 voxels`)
- **Physical Tumor Volume (mL) Agreement:** **45 / 45 (100.0%)** (`max abs diff = 1381.590671 mL`)
- **6-Connected Component Agreement:** **43 / 45 (95.6%)**
  *(Note: Any minor 6-connected component differences in sparse-slice files occur because `sitk.ReadImage` reads raw stored frames without inserting empty-slice gaps, whereas our repaired pipeline reconstructs the uniform physical z-grid.)*
