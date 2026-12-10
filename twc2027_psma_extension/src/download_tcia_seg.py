#!/usr/bin/env python3
"""
Download all 597 DICOM SEG series from TCIA PSMA-PET-CT-Lesions collection
via the official NBIA REST API (getImage).
"""

import io
import json
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.request import urlopen

PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXT_DIR = PROJECT_ROOT / "twc2027_psma_extension"
SERIES_JSON = EXT_DIR / "data" / "raw" / "tcia_psma_series.json"
OUT_DIR = EXT_DIR / "data" / "raw" / "seg_dicoms"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def download_seg(series_uid: str) -> tuple[str, bool, str]:
    out_path = OUT_DIR / f"{series_uid}.dcm"
    if out_path.exists() and out_path.stat().st_size > 0:
        return series_uid, True, "cached"

    url = f"https://services.cancerimagingarchive.net/nbia-api/services/v1/getImage?SeriesInstanceUID={series_uid}"
    try:
        with urlopen(url, timeout=60) as resp:
            data = resp.read()
        with zipfile.ZipFile(io.BytesIO(data)) as zf:
            dcm_names = [n for n in zf.namelist() if n.lower().endswith(".dcm")]
            if not dcm_names:
                return series_uid, False, "no_dcm_in_zip"
            # Write first (and only) SEG dicom
            with open(out_path, "wb") as f:
                f.write(zf.read(dcm_names[0]))
        return series_uid, True, "downloaded"
    except Exception as e:
        return series_uid, False, str(e)


def main():
    with open(SERIES_JSON) as f:
        series_list = json.load(f)

    seg_uids = [s["SeriesInstanceUID"] for s in series_list if s.get("Modality") == "SEG"]
    print(f"Found {len(seg_uids)} SEG series to download.")

    ok_count = 0
    err_count = 0
    with ThreadPoolExecutor(max_workers=8) as ex:
        futures = {ex.submit(download_seg, uid): uid for uid in seg_uids}
        for i, fut in enumerate(as_completed(futures), 1):
            uid, ok, msg = fut.result()
            if ok:
                ok_count += 1
            else:
                err_count += 1
                print(f"ERROR {uid}: {msg}")
            if i % 100 == 0 or i == len(seg_uids):
                print(f"Progress: {i}/{len(seg_uids)} (OK={ok_count}, ERR={err_count})")

    print(f"Completed: {ok_count}/{len(seg_uids)} SEG files ready in {OUT_DIR}")


if __name__ == "__main__":
    main()
