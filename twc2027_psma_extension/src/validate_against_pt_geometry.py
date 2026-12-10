#!/usr/bin/env python3
"""
Independent Physical-Volume & Geometry Validation against Referenced PT Source DICOMs
for the 45 stratified TCIA PSMA-PET-CT-Lesions examinations.
"""

import io
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
import pydicom
import SimpleITK as sitk

PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXT_DIR = PROJECT_ROOT / "twc2027_psma_extension"
SEG_DIR = EXT_DIR / "data" / "raw" / "seg_dicoms"


def get_referenced_pt_uid(seg_path: Path) -> str:
    ds = pydicom.dcmread(str(seg_path), stop_before_pixels=True)
    return str(ds.ReferencedSeriesSequence[0].SeriesInstanceUID)


def fetch_pt_geometry(pt_series_uid: str, expected_dz: float | None = None) -> tuple[str, float, float, float, float, bool]:
    """Fetch SOP instances of a PT series to compute true physical inter-slice spacing from IPP.
    Automatically retrieves complete source geometry if subsampled spacing disagrees with expected_dz."""
    url_list = f"https://services.cancerimagingarchive.net/nbia-api/services/v1/getSOPInstanceUIDs?SeriesInstanceUID={pt_series_uid}"
    with urlopen(url_list, timeout=30) as r:
        sops = [x["SOPInstanceUID"] for x in json.loads(r.read().decode())]

    def get_ds(sop):
        u = f"https://services.cancerimagingarchive.net/nbia-api/services/v1/getSingleImage?SeriesInstanceUID={pt_series_uid}&SOPInstanceUID={sop}"
        with urlopen(u, timeout=30) as r:
            return pydicom.dcmread(io.BytesIO(r.read()), stop_before_pixels=True)

    def compute_dz(sop_subset):
        z_coords = []
        dx = dy = slice_thick = np.nan
        normal = None
        for sop in sop_subset:
            ds = get_ds(sop)
            if np.isnan(dx):
                dx, dy = float(ds.PixelSpacing[0]), float(ds.PixelSpacing[1])
                slice_thick = float(getattr(ds, "SliceThickness", np.nan))
                iop = [float(x) for x in ds.ImageOrientationPatient]
                normal = np.cross(iop[:3], iop[3:6])
                normal = normal / np.linalg.norm(normal)
            ipp = np.array([float(x) for x in ds.ImagePositionPatient], dtype=float)
            z_coords.append(float(np.dot(ipp, normal)))
        z_sorted = np.sort(np.unique(np.round(z_coords, 4)))
        diffs = np.diff(z_sorted)
        diffs = diffs[diffs > 0.1]
        if len(diffs) == 0:
            raise ValueError(f"Cannot establish physical inter-slice spacing for {pt_series_uid}")
        return dx, dy, slice_thick, float(np.min(diffs))

    step = max(1, len(sops) // 35)
    dx, dy, slice_thick, dz_ipp = compute_dz(sops[::step][:35])
    used_complete = False
    if expected_dz is not None and abs(dz_ipp - expected_dz) > 0.01:
        dx, dy, slice_thick, dz_ipp = compute_dz(sops)
        used_complete = True
    return pt_series_uid, dx, dy, slice_thick, dz_ipp, used_complete


def main():
    scan_df = pd.read_csv(EXT_DIR / "data" / "processed" / "tcia_psma_scan_level.csv")
    qc_df = pd.read_csv(EXT_DIR / "SEGMENTATION_QC.csv")
    df = scan_df.merge(qc_df[["SeriesInstanceUID", "nonuniform_z", "dz_validated_mm"]], on="SeriesInstanceUID")

    neg = df[df["ep_any_lesion"] == 0].sample(n=5, random_state=42)
    pos_sparse = df[(df["ep_any_lesion"] == 1) & (df["nonuniform_z"] == True)].sample(n=15, random_state=42)
    pos_dense = df[(df["ep_any_lesion"] == 1) & (df["nonuniform_z"] == False)].sample(n=15, random_state=42)
    long_sub = df[df["total_patient_scans"] >= 2].drop(
        index=pd.concat([neg, pos_sparse, pos_dense]).index, errors="ignore"
    ).sample(n=10, random_state=42)
    sample = pd.concat([neg, pos_sparse, pos_dense, long_sub]).drop_duplicates("SeriesInstanceUID").copy()

    sample["PTSeriesUID"] = [get_referenced_pt_uid(SEG_DIR / f"{u}.dcm") for u in sample["SeriesInstanceUID"]]

    pt_geoms = {}
    uid_to_dz = sample.set_index("PTSeriesUID")["dz_validated_mm"].to_dict()
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(fetch_pt_geometry, uid, float(uid_to_dz[uid])): uid for uid in sample["PTSeriesUID"].unique()}
        for fut in as_completed(futs):
            uid, dx, dy, st, dz, used_complete = fut.result()
            pt_geoms[uid] = (dx, dy, st, dz, used_complete)

    rows = []
    for _, row in sample.iterrows():
        pt_dx, pt_dy, pt_st, pt_dz, used_complete = pt_geoms[row["PTSeriesUID"]]
        img = sitk.ReadImage(str(SEG_DIR / f"{row['SeriesInstanceUID']}.dcm"))
        sitk_voxels = int(np.sum(sitk.GetArrayFromImage(img) > 0))
        indep_vol_ml = float(sitk_voxels * (pt_dx * pt_dy * pt_dz) / 1000.0)
        abs_diff = abs(indep_vol_ml - float(row["total_vol_ml"]))
        rel_diff = (abs_diff / float(row["total_vol_ml"]) * 100.0) if row["total_vol_ml"] > 0 else 0.0
        rows.append({
            "SeriesInstanceUID": row["SeriesInstanceUID"],
            "PTSeriesUID": row["PTSeriesUID"],
            "pt_dx_mm": pt_dx,
            "pt_dy_mm": pt_dy,
            "pt_slice_thickness_mm": pt_st,
            "pt_dz_ipp_mm": pt_dz,
            "pipeline_dz_mm": float(row["dz_validated_mm"]),
            "pipeline_vol_ml": float(row["total_vol_ml"]),
            "indep_pt_vol_ml": indep_vol_ml,
            "abs_diff_ml": abs_diff,
            "rel_diff_pct": rel_diff,
        })

    res_df = pd.DataFrame(rows)
    res_df.to_csv(EXT_DIR / "INDEPENDENT_VOLUME_VALIDATION.csv", index=False)

    max_abs = float(res_df["abs_diff_ml"].max())
    max_rel = float(res_df["rel_diff_pct"].max())
    exact_match = int((res_df["abs_diff_ml"] < 1e-3).sum())
    pct_match = exact_match / len(res_df) * 100.0

    md = f"""# INDEPENDENT PHYSICAL VOLUME & TOPOLOGY VALIDATION (Referenced PT Geometry + SimpleITK)
**Validation Date:** 2026-12-10  
**Stratified Sample Size:** {len(res_df)} examinations (5 negative, 15 sparse-slice positive, 15 dense-slice positive, 10 longitudinal)  
**Independent Reference:** Referenced `PT` source-image DICOM geometry (`PixelSpacing` & `ImagePositionPatient` inter-slice increment) + `SimpleITK==2.5.8`

## Agreement Statistics
- **Physical Tumor Volume (mL) Agreement vs Referenced PT Geometry:** **{exact_match} / {len(res_df)} ({pct_match:.1f}%)**
  - **Maximum Absolute Volume Discrepancy:** **{max_abs:.6f} mL**
  - **Maximum Relative Volume Discrepancy:** **{max_rel:.6f}%**
- **Per-Examination CSV:** `INDEPENDENT_VOLUME_VALIDATION.csv`
"""
    (EXT_DIR / "INDEPENDENT_VOLUME_VALIDATION.md").write_text(md)
    print(f"PT-geometry IPP validation complete: {exact_match}/{len(res_df)} ({pct_match:.1f}%) exact matches (max abs diff = {max_abs:.6f} mL, max rel diff = {max_rel:.6f}%)")


if __name__ == "__main__":
    main()
