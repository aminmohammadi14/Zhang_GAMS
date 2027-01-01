"""
tools/make_package_v2.py
Creates Zhang_GAMS_V2_Scientific_Correction.zip excluding licenses, temp dirs, and backups/.
"""

import os
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_ZIP = os.path.join(ROOT, "Zhang_GAMS_V2_Scientific_Correction.zip")

EXCLUDE_DIRS = {"225a", "225b", "225c", "__pycache__", ".git", "backups"}
EXCLUDE_EXTS = {".lxi", ".log", ".pyc", ".pyo"}
EXCLUDE_NAMES = {"gamslice.txt", "gamslice.dat", "Zhang_GAMS_V2_Scientific_Correction.zip", "Zhang_GAMS_Complete.zip"}

count = 0
with zipfile.ZipFile(OUT_ZIP, "w", zipfile.ZIP_DEFLATED) as zf:
    for dp, dns, fns in os.walk(ROOT):
        dns[:] = [d for d in dns if d not in EXCLUDE_DIRS and not d.startswith("225")]
        for fn in sorted(fns):
            if fn in EXCLUDE_NAMES or fn.startswith("gamslice"):
                continue
            ext = os.path.splitext(fn)[1].lower()
            if ext in EXCLUDE_EXTS:
                continue
            full = os.path.join(dp, fn)
            if fn.endswith(".lst") and os.path.getsize(full) > 10 * 1024 * 1024:
                continue
            rel = os.path.relpath(full, ROOT)
            zf.write(full, arcname=os.path.join("Zhang_GAMS_V2", rel))
            count += 1

print(f"Created {OUT_ZIP}: {count} files, {os.path.getsize(OUT_ZIP):,} bytes")
