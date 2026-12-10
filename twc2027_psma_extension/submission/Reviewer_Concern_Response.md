# Point-by-Point Response to TWC2027 Committee Rejection

**Original Committee Comment:**
> *"Although the study addresses prognostic modeling in prostate cancer, it does not include PSMA imaging or radioligand therapy outcome data. Its direct relevance to the scientific scope of TWC2027 is therefore limited."*

**Response & Concrete Actions Taken:**
1. **Added Direct Quantitative PSMA PET/CT Cohort ($N=597$ Scans, $378$ Patients):** Acquired and processed all 597 3D DICOM segmentation masks from TCIA `PSMA-PET-CT-Lesions` (`10.7937/R7EP-3X37`), extracting total PSMA-avid tumor volume (mL) and 3D connected-component lesion counts.
2. **Quantified Operational Imaging Endpoint Sensitivity:** Demonstrated that changing the imaging endpoint definition shifts positivity from 90.3% (any lesion >0 mL) to 73.7% (>=2 lesions), 71.2% (>=5 mL), 55.3% (>=5 lesions), and 54.3% (>=20 mL), using patient-level cluster bootstrapping (1,500 resamples).
3. **Quantified Longitudinal Imaging Burden Shifts ($N=164$ Patients):** Showed that 140/164 (85.4%) patients remained persistently PSMA-positive on binary status, yet 83/140 (59.3%) experienced >=50% relative PSMA-avid tumor volume shifts (56 increasing, 27 decreasing) masked by binary classification.
4. **Preserved Methodological Rigor:** Maintained strict cohort separation (no synthetic merging of TCGA-PRAD and TCIA patients) and transparently disclosed that radioligand therapy response data remain absent.
