# FINAL SUBMISSION AUDIT: TWC2027 TECHNICAL EXTENSION
**Date:** 2026-12-11  
**Branch:** `feat/twc2027-psma-extension`  
**Status:** **GO FOR TWC2027 RECONSIDERATION (Instrumentation & Quantification / Medical Physics & Dosimetry)**

## 1. Literature-Based Methodological Justification
- **RECIP 1.0 & Validation:** Gafita et al., *J Nucl Med* 2022 (`PMID: 35422442`, `DOI: 10.2967/jnumed.121.263605`); Gafita et al., *Eur J Nucl Med Mol Imaging* 2023 (`PMID: 37432081`).
- **PSMA PET/CT Repeatability & Volume Variability:** Published test-retest studies report ~10%–20% repeatability coefficients for quantitative PSMA PET tumor-volume metrics (e.g., Pollard et al., *J Nucl Med* 2020; Seifert et al., *Eur Urol* 2023 `DOI: 10.1016/j.eururo.2023.02.002`). Accordingly, our `5%–30%` Gaussian SDs and `2, 4, 6 mm` spatial perturbations are framed as **exploratory sensitivity scenarios** rather than clinically calibrated AI error rates.

## 2. Spatial-Grid Boundary & Reference Volume Audit
- All `280` longitudinal masks (`140` patients) were padded by `ceil(6.0 / min_spacing) + 1` voxels before `distance_transform_edt`, preventing artificial bounding-box truncation during distance computation. Reference volumes matched `tcia_psma_scan_level.csv` within `< 1e-4 mL`.
- Independent physical-volume verification against referenced `PT` `ImagePositionPatient` geometry achieved **45/45 (100.0%)** exact matches (`max abs diff = 0.000480 mL`).

## 3. Remaining Limitations
- Simulation-based sensitivity study without clinical outcomes, treatment exposures, PSA kinetics, or formal RECIP new-lesion assessments.
