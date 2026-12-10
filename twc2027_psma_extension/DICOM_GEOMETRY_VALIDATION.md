# DICOM SEG GEOMETRY VALIDATION REPORT
**Audit Timestamp:** 2026-12-10T04:31:00-06:00  
**Collection:** TCIA `PSMA-PET-CT-Lesions` (`10.7937/R7EP-3X37`)  
**Total Audited Examinations:** 597 DICOM SEG files across 378 unique patients  

---

## 1. File & Metadata Integrity
- **Readability (`pydicom` & `highdicom`):** 597 / 597 (100%) readable and valid.
- **UID & Patient Matching:** 597 / 597 (100%) match `SeriesInstanceUID`, `StudyInstanceUID`, and `PatientID` in `tcia_psma_series.json`.
- **SegmentationType:** 597 / 597 (100%) `BINARY`.
- **Segments per File:** 597 / 597 (100%) single-segment (`SegmentNumber = 1`, `SegmentLabel = "Tumor lesions"`).

## 2. Physical Geometry & Slice-Gap Findings
- **Monotonic Slice Ordering:** 597 / 597 (100%) monotonically ordered along the slice normal vector $\vec{n} = \vec{r} \times \vec{c}$.
- **Nonuniform Slice Spacing (`nonuniform_z = True`):** **409 / 597 (68.5%)** examinations store only non-empty (or subset) slices, creating z-axis gaps between stored frames.
- **Impact on 3D Connected Components:** Applying `scipy.ndimage.label` directly to the raw frame stack without reconstructing onto a uniform physical z-grid falsely bridges lesions separated by empty-slice gaps.
- **Remediation Implemented:** Every examination is now reconstructed onto a uniform physical 3D grid (`z_idx = round((z - z_min) / dz_validated_mm)`) using validated `PixelSpacing` and `dz_validated_mm` (never falling back to 1.0 mm).

## 3. Summary Table
See `SEGMENTATION_QC.csv` for the complete 597-row per-examination geometry audit.
