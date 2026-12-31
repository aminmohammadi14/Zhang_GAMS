"""
tools/push_to_github.py
Publishes Zhang_GAMS to https://github.com/aminmohammadi14/Zhang_GAMS
using the authenticated GitHub CLI (`gh api` Git Data API), since git.exe
is not installed on PATH on this Windows host.

Strictly skips solver licenses, temp directories (225*), >20MB files, and zip archives.
Never touches the original authors' repo or Modeling-change.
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

EXCLUDE_DIRS = {"225a", "225b", "225c", "__pycache__", ".git"}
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
    files_to_push = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in EXCLUDE_DIRS and not d.startswith("225")]
        for fn in sorted(filenames):
            if fn in EXCLUDE_NAMES or fn.startswith("gamslice"):
                continue
            ext = os.path.splitext(fn)[1].lower()
            if ext in EXCLUDE_EXTS:
                continue
            full = os.path.join(dirpath, fn)
            sz = os.path.getsize(full)
            if sz > 15 * 1024 * 1024:
                print(f"Skipping large file ({sz} bytes): {fn}")
                continue
            # Also skip large res_*.gdx > 5 MB? Keep GDX <= 5.5 MB or skip raw res_* > 5 MB to keep repo crisp
            rel = os.path.relpath(full, ROOT).replace("\\", "/")
            if rel.startswith("results/res_") and sz > 5 * 1024 * 1024:
                print(f"Skipping heavy binary GDX ({sz:,} bytes): {rel}")
                continue
            files_to_push.append((rel, full))

    print(f"Preparing to upload {len(files_to_push)} files to {REPO}...")

    # Check if repo is empty
    repo_info = gh_api(f"repos/{REPO}")
    parent_sha = None
    if not repo_info.get("size", 0) == 0:
        try:
            ref = gh_api(f"repos/{REPO}/git/ref/heads/{BRANCH}")
            parent_sha = ref["object"]["sha"]
        except subprocess.CalledProcessError:
            parent_sha = None

    # If repo is completely empty, bootstrap with README.md via Contents API first!
    if parent_sha is None:
        readme_path = os.path.join(ROOT, "README.md")
        content_b64 = base64.b64encode(open(readme_path, "rb").read()).decode("ascii")
        res = gh_api(
            f"repos/{REPO}/contents/README.md",
            method="PUT",
            body={
                "message": "Initialize Zhang_GAMS repository with README",
                "content": content_b64,
                "branch": BRANCH,
            },
        )
        parent_sha = res["commit"]["sha"]
        print(f"Bootstrapped empty repo with commit {parent_sha}")

    # Upload blobs and build tree
    tree_entries = []
    for idx, (rel, full) in enumerate(files_to_push, 1):
        data = open(full, "rb").read()
        b64 = base64.b64encode(data).decode("ascii")
        blob = gh_api(f"repos/{REPO}/git/blobs", method="POST", body={"content": b64, "encoding": "base64"})
        tree_entries.append({
            "path": rel,
            "mode": "100644",
            "type": "blob",
            "sha": blob["sha"],
        })
        if idx % 10 == 0 or idx == len(files_to_push):
            print(f"  Uploaded {idx}/{len(files_to_push)} blobs...")

    tree = gh_api(f"repos/{REPO}/git/trees", method="POST", body={"tree": tree_entries})
    commit = gh_api(
        f"repos/{REPO}/git/commits",
        method="POST",
        body={
            "message": "Complete GAMS reproduction of Zhang et al. (IEEE TTE 2026): models, ADM-CCP, data, validation, and deliverables",
            "tree": tree["sha"],
            "parents": [parent_sha],
        },
    )
    gh_api(
        f"repos/{REPO}/git/refs/heads/{BRANCH}",
        method="PATCH",
        body={"sha": commit["sha"], "force": False},
    )
    print(f"SUCCESS! Pushed commit {commit['sha']} to https://github.com/{REPO}/tree/{BRANCH}")


if __name__ == "__main__":
    main()
