# TWC2027 PSMA PET/CT Study Extension

This directory extends the `tcga-prad` endpoint ascertainment study (Abstract A-325) with quantitative 3D PSMA PET/CT lesion-burden analysis across **597 examinations from 378 patients** in the TCIA `PSMA-PET-CT-Lesions` collection (`10.7937/R7EP-3X37`).

## Single Reproducible Command
```bash
cd /Users/josh/Research/March2027/tcga-prad
.venv/bin/python twc2027_psma_extension/src/download_tcia_seg.py && \
.venv/bin/python twc2027_psma_extension/src/analyze_tcia_psma_seg.py && \
.venv/bin/python twc2027_psma_extension/src/generate_figures_and_tables.py && \
.venv/bin/pytest twc2027_psma_extension/tests/ -v
```
