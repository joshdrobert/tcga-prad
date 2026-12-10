# DATASET INVENTORY: TWC2027 PSMA PET/CT EXTENSION
**Audit Timestamp:** 2026-12-10T04:18:00-06:00  

| Dataset | Source / Repository | DOI / Persistent ID | Access Status | Sample Size | Key Variables & Endpoints | Licensing | Suitability |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Dataset A: RSU Clinical PSMA Cohort** (*Recurrent prostate cancer diagnostic with 68Ga-PSMA-11 PET/CT*) | Rīga Stradiņš University Dataverse (`dataverse.rsu.lv`) | `10.48510/FK2/IJO02B` | **RESTRICTED** (`fileAccessRequest: true`; requires email collaboration proposal to `dataverse@rsu.lv`) | Reported: 32 patients | Previous treatment, Gleason, PSA, PSAdt, PET/CT, MRI, scintigraphy, follow-up | CC0 1.0 (metadata); files restricted | **NOT ACCESSIBLE** without formal data request; documented and excluded per access-control policy |
| **Dataset B: TCIA PSMA-PET-CT-Lesions** | The Cancer Imaging Archive (TCIA) NBIA API | `10.7937/R7EP-3X37` | **OPENLY ACCESSIBLE** (Downloaded 597 SEG DICOMs + full metadata) | **378 patients, 597 PSMA PET/CT studies** (214 single-scan, 164 longitudinal patients with 2–7 scans) | PatientID, StudyInstanceUID, StudyDate, PatientAge, Radiotracer (`68Ga-PSMA`, `18F-PSMA`), Scanner, 3D DICOM SEG lesion masks | CC BY 4.0 | **PRIMARY IMAGING COHORT** — ideal for quantitative PSMA-avid tumor burden, lesion count, and longitudinal imaging endpoint sensitivity |
| **Dataset C: TCGA-PRAD (Existing Baseline)** | NCI GDC / `joshdrobert/tcga-prad` (`7175a85` / `172d217`) | GDC TCGA-PRAD | **LOCAL & VERIFIED** | 314 prostatectomy, 261 definitive, 187 paired clinical + 13-gene RNA | Age, pT, pN, Gleason, 13-gene RNA, Naive BCR-only vs Harmonized recurrence | Open-access TCGA | **COMPLEMENTARY PROGNOSTIC COHORT** — reproduced baseline + exploratory `FOLH1` check (if available) |
| **Dataset D: DEEP-PSMA** | Zenodo | `10.5281/zenodo.15281784` | Open (100 mCRPC cases pre-177Lu-PSMA) | 100 cases | Paired PSMA + FDG PET/CT | CC BY 4.0 | Deferred (large imaging download not needed given TCIA N=597) |

---

## Notes on Access Controls & Ethics
- **Dataset A** (`10.48510/FK2/IJO02B`) was queried via the official RSU Dataverse API (`https://dataverse.rsu.lv/api/datasets/:persistentId/?persistentId=doi:10.48510/FK2/IJO02B`), which returned `"fileAccessRequest": true` and `"termsOfAccess": "For access please contact RSU Dataverse team dataverse@rsu.lv with collaboration proposal that will be forwarded to the authors"`. No access controls were bypassed.
- **Dataset B** (`10.7937/R7EP-3X37`) was accessed via the official TCIA NBIA REST API (`getSeries`, `getPatientStudy`, `getImage`), selectively downloading all 597 DICOM SEG series (~502 MB total) rather than the 116.5 GB raw CT/PT volumes.
