"""
tools/push_to_github_v2.py
Safe incremental GitHub push using Git Data API with `base_tree`!
NEVER deletes existing remote files. NEVER uses force push.
Strictly excludes solver licenses, temp scratch dirs (225*), backups/, .zip, .lst, >5MB GDX.
"""

import base64
import json
import os
import subprocess
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GH = r"C:\Users\BamRayan\.gemini\config\plugins\github\skills\github\scripts\gh.cmd"
REPO = "aminmohammadi14/Zhang_GAMS"
BRANCH = "main"

EXCLUDE_DIRS = {"225a", "225b", "225c", "__pycache__", ".git", "backups"}
EXCLUDE_EXTS = {".lxi", ".log", ".pyc", ".pyo", ".lst", ".zip"}
EXCLUDE_NAMES = {"gamslice.txt", "gamslice.dat", "gams1.gdx"}


def gh_api(endpoint, method="GET", body=None):
    cmd = [GH, "api", "-X", method, endpoint]
    if body is not None:
        fd, path = tempfile.mkstemp(suffix=".json")
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as f:
                json.dump(body, f)
            cmd.extend(["--input", path])
            out = subprocess.check_output(cmd, text=True)
        finally:
            if os.path.exists(path):
                os.remove(path)
    else:
        out = subprocess.check_output(cmd, text=True)
    return json.loads(out) if out.strip() else {}


def main():
    # Fetch current remote HEAD and its base tree (PRESERVES all existing remote files!)
    ref = gh_api(f"repos/{REPO}/git/ref/heads/{BRANCH}")
    parent_sha = ref["object"]["sha"]
    parent_commit = gh_api(f"repos/{REPO}/git/commits/{parent_sha}")
    base_tree_sha = parent_commit["tree"]["sha"]
    print(f"Remote HEAD={parent_sha}, base_tree={base_tree_sha} (preserving all existing remote files!)")

    # Collect local V2 files to add/update
    include_prefixes = (
        "main.gms", "Zhang_Complete_V2.gms", "README_FA.md", "PROGRESS.md", "CHANGELOG.md",
        "model/", "algorithms/", "scenarios/", "tests/", "tools/",
        "documentation_v2/", "validation_v2/", "excel_v2/",
        "results_v2/convergence_history",
    )
    files_to_push = []
    for dp, dns, fns in os.walk(ROOT):
        dns[:] = [d for d in dns if d not in EXCLUDE_DIRS and not d.startswith("225")]
        for fn in sorted(fns):
            if fn in EXCLUDE_NAMES or fn.startswith("gamslice"):
                continue
            ext = os.path.splitext(fn)[1].lower()
            if ext in EXCLUDE_EXTS:
                continue
            full = os.path.join(dp, fn)
            rel = os.path.relpath(full, ROOT).replace("\\", "/")
            if not any(rel == p or rel.startswith(p) for p in include_prefixes):
                continue
            if os.path.getsize(full) > 5 * 1024 * 1024:
                print(f"Skipping large file (>5MB): {rel}")
                continue
            files_to_push.append((rel, full))

    print(f"Uploading {len(files_to_push)} V2 files on top of base_tree (no remote deletions)...")
    tree_entries = []
    for idx, (rel, full) in enumerate(files_to_push, 1):
        b64 = base64.b64encode(open(full, "rb").read()).decode("ascii")
        blob = gh_api(f"repos/{REPO}/git/blobs", method="POST", body={"content": b64, "encoding": "base64"})
        tree_entries.append({"path": rel, "mode": "100644", "type": "blob", "sha": blob["sha"]})
        if idx % 10 == 0 or idx == len(files_to_push):
            print(f"  Uploaded {idx}/{len(files_to_push)} blobs...")

    new_tree = gh_api(f"repos/{REPO}/git/trees", method="POST", body={"base_tree": base_tree_sha, "tree": tree_entries})
    new_commit = gh_api(
        f"repos/{REPO}/git/commits",
        method="POST",
        body={
            "message": "V2_SCIENTIFIC_CORRECTION: fix Eq(48), Eq(7)/(53), Eq(36) ESS binary, DistFlow export, ADM-CCP gating, 15 Excel audit workbooks",
            "tree": new_tree["sha"],
            "parents": [parent_sha],
        },
    )
    gh_api(
        f"repos/{REPO}/git/refs/heads/{BRANCH}",
        method="PATCH",
        body={"sha": new_commit["sha"], "force": False},
    )
    print(f"SUCCESS! Pushed V2 commit {new_commit['sha']} to https://github.com/{REPO}/tree/{BRANCH} (parent {parent_sha})")


if __name__ == "__main__":
    main()
