# RADIOTRACER SENSITIVITY ANALYSIS (Official TCIA v2 Metadata)
**Date:** 2026-12-11  
**Source TSV:** `PSMA-PET-CT-Lesions-CLINICAL_v01_20251118.tsv` (SHA-256: `737bf9666814a2f90c7201f42ae2f0a2f8e049901a3773b322fa4182b89fbb99`)  

## 1. Radionuclide Completeness & Reconciliation
- **Total Reconciled Examinations:** **597 / 597 (100.0%)** (0 unmatched, 0 duplicate keys).
- **18F-PSMA:** **369** examinations
- **68Ga-PSMA:** **228** examinations

## 2. Scan-Level Tumor Burden & Endpoints by Radionuclide (Patient-Cluster Bootstrap 95% CI)
- **18F (N=369 scans):** Any lesion `90.8%` (95% CI `86.5%–94.5%`); `>=20 mL` `60.4%` (95% CI `54.1%–67.3%`); Positive-scan median volume `79.58 mL` (IQR `9.32–291.04 mL`).
- **68Ga (N=228 scans):** Any lesion `89.5%` (95% CI `84.8%–93.6%`); `>=20 mL` `41.7%` (95% CI `33.9%–48.9%`); Positive-scan median volume `15.24 mL` (IQR `4.39–160.04 mL`).

## 3. Longitudinal Same-Radionuclide Sensitivity ($N=164$ Longitudinal Patients)
- **Same Radionuclide (First & Last Scan):** **123 / 164** patients
- **Different Radionuclide (First vs Last Scan):** **41 / 164** patients
- **Same-Radionuclide, First-to-Last Positive ($N=111$):**
  - **$\ge 50\%$ Relative Volume Shift:** **59 / 111 (53.2%, 95% CI 44.1%–63.1%)**
  - **Baseline $\ge 5$ mL ($N=110$):** **52.7% (95% CI 43.6%–61.8%)**
  - **Baseline $\ge 10$ mL ($N=102$):** **51.0% (95% CI 41.2%–60.3%)**

*Note: Between-radionuclide differences are descriptive and may reflect confounding by scanner model, acquisition protocol, and patient case-mix rather than causal tracer effects.*
