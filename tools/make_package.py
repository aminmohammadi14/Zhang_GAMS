"""
tools/make_package.py
Creates Zhang_GAMS_Complete.zip containing all permitted reproducible files.
Strictly excludes solver licenses, temporary scratch folders (225*/), and __pycache__.
"""

import os
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_ZIP = os.path.join(ROOT, "Zhang_GAMS_Complete.zip")

EXCLUDE_DIRS = {"225a", "225b", "225c", "__pycache__", ".git"}
EXCLUDE_EXTS = {".lxi", ".log", ".pyc", ".pyo"}
EXCLUDE_NAMES = {"gamslice.txt", "gamslice.dat", "Zhang_GAMS_Complete.zip"}

count = 0
with zipfile.ZipFile(OUT_ZIP, "w", zipfile.ZIP_DEFLATED) as zf:
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in EXCLUDE_DIRS and not d.startswith("225")]
        for fn in sorted(filenames):
            if fn in EXCLUDE_NAMES or fn.startswith("gamslice"):
                continue
            ext = os.path.splitext(fn)[1].lower()
            if ext in EXCLUDE_EXTS:
                continue
            if fn.endswith(".lst") and os.path.getsize(os.path.join(dirpath, fn)) > 5 * 1024 * 1024:
                continue
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, ROOT)
            zf.write(full, arcname=os.path.join("Zhang_GAMS", rel))
            count += 1

print(f"Created {OUT_ZIP}: {count} files, {os.path.getsize(OUT_ZIP):,} bytes")
