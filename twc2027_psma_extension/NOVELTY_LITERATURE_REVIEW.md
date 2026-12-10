# NOVELTY & LITERATURE REVIEW: QUANTITATIVE PSMA PET/CT ENDPOINT SENSITIVITY
**Date:** 2026-12-10  

## 1. Key Peer-Reviewed Literature Context
1. **RECIP 1.0 (Gafita et al., *J Nucl Med* 2022; DOI: `10.2967/jnumed.121.263605`):** Established response evaluation criteria in PSMA PET/CT for $^{177}\text{Lu-PSMA}$ therapy using total PSMA-positive tumor volume ($\ge 30\%$ decrease vs $\ge 20\%$ increase + new lesions).
2. **PROMISE V2 (Seifert et al., *Eur Urol* 2023; DOI: `10.1016/j.eururo.2023.02.002`):** Standardized miTNM reporting and quantitative tumor volume assessment in PSMA PET/CT.
3. **TCIA `PSMA-PET-CT-Lesions` (Gatidis et al., *Sci Data* 2026; DOI: `10.1038/s41597-026-07821-z`):** Released 597 annotated whole-body PSMA PET/CT studies from 378 patients for AI segmentation benchmarking.

## 2. How Our Study Differs
| Dimension | Prior Literature (RECIP 1.0 / PROMISE V2 / Gatidis et al.) | Our Study (`twc2027_psma_extension`) |
| :--- | :--- | :--- |
| **Primary Focus** | Clinical trial response criteria or AI segmentation Dice benchmarks | **Operational endpoint ascertainment sensitivity** across patient-baseline ($N=378$), scan-level ($N=597$), and longitudinal ($N=164$) cohorts |
| **DICOM SEG Geometry** | Assumes standard NIfTI/grid conversion | Audits all 597 raw DICOM SEG files, identifying 409/597 sparse-slice files requiring physical z-grid reconstruction |
| **Cluster & Connectivity** | Single-scan or unclustered metrics | Patient-level cluster bootstrapping ($B=1,500$), 6/18/26-connectivity sensitivity, and minimum-volume filtering |
| **Longitudinal Binary Masking** | Focuses on responders vs non-responders | Quantifies how binary PSMA positivity masks $\ge 50\%$ tumor volume shifts in **55.0%** (77/140) of first-to-last positive patients |
