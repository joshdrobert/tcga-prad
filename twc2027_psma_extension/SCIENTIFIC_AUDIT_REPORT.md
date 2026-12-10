# SCIENTIFIC AUDIT REPORT & CORRECTIONS LOG
**Audit Date:** 2026-12-10  
**Branch:** `feat/twc2027-psma-extension`  

## Critical Repairs Implemented
1. **Eliminated Silent 1.0 mm Slice-Spacing Fallback:** Previous `extract_seg_metrics()` fell back to `dz = 1.0 mm` when `SpacingBetweenSlices` was absent. Replaced with `highdicom.seg.segread` + validated `dz_from_ipp_mm` / `SliceThickness` (`SEGMENTATION_QC.csv`: 597/597 `PASS`).
2. **Physical 3D Z-Grid Reconstruction:** 409/597 DICOM SEG files had nonuniform z-spacing due to sparse-slice storage. Reconstructed all 597 masks onto a uniform physical z-grid before 3D connected-component labeling.
3. **Connectivity & Minimum-Volume Sensitivity:** Computed 6-, 18-, and 26-connectivity plus `>=0.1 mL` and `>=0.5 mL` component filtering; replaced "lesion counts" with **connected-component counts**.
4. **Patient-Baseline ($N=378$) vs Scan-Level ($N=597$):** Added patient-baseline estimates alongside cluster-bootstrapped scan-level estimates.
5. **Longitudinal Rigor ($N=164$):** Distinguished `First_Last_Positive` ($140/164$) from `all_scans_positive` ($134/140$).
6. **Removed Hardcoded Figure Values:** All figures and tables now read dynamically from `results/tcia_psma_summary.json`.
