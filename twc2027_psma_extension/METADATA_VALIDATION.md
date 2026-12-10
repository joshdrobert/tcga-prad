# METADATA VALIDATION: TCIA PSMA-PET-CT-LESIONS
**Date:** 2026-12-10  
**Total Examinations:** 597 (378 unique patients)  

## 1. PET Acquisition Device Distribution (From `PT` Series)
- **SIEMENS Biograph mCT Flow 20:** 251 / 597 (42.0%) — validated `dz = 2.00 mm`
- **GE MEDICAL SYSTEMS Discovery 690:** 230 / 597 (38.5%) — validated `dz = 3.27 mm`
- **SIEMENS Biograph 64-4R TruePoint:** 116 / 597 (19.4%) — validated `dz = 5.00 mm`
*(Note: 251 + 230 + 116 = 597; 100% device completeness).*

## 2. Radiotracer Metadata (`ProtocolName` from `PT` Series)
- **68Ga-PSMA-11:** 193 / 597 (32.3%)
- **18F-PSMA:** 127 / 597 (21.3%)
- **Unknown / Unspecified (`NaN` or non-PSMA protocol string):** 277 / 597 (46.4%, including 276 `NaN`). Missing tracer identities are preserved as `Unknown/Unspecified` rather than guessed.
