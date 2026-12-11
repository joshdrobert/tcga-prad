# AUTOPET / PSMA SEGMENTATION MODEL AVAILABILITY & OVERLAP AUDIT
**Date:** 2026-12-11  

- **Finding:** The official TCIA `PSMA-PET-CT-Lesions` collection (`10.7937/R7EP-3X37`) was explicitly used as the training/benchmarking dataset for the **autoPET III and IV Grand Challenges** (as documented on the TCIA collection page).
- **Methodological Consequence:** Evaluating public autoPET-trained PSMA segmentation weights on this TCIA cohort would constitute **training-set overlap / circular evaluation**, not independent external validation. Furthermore, raw 18.5 GB `PT` and 98.1 GB `CT` DICOM volumes are not downloaded locally.
- **Decision:** Retain the **simulation-based technical measurement-error and physical spatial-perturbation study** rather than claiming invalid external AI model validation.
