"""Commit and cleanliness of the running code, also on compute nodes without git.

1. git itself, when it runs and this folder is a checkout of its own. An exported copy inside another
   repository is not: git would answer with the commit of that repository.
2. The JSON file named by SNAP_CODE_PROVENANCE. It is written where git exists, before the jobs are
   submitted: {"commit": "<40 hex digits>", "uncommitted_changes": false}. It is only as true as
   the promise that the code did not change afterwards.
3. Otherwise both values are None. None is not False: confirmatory runs still refuse it.
"""
import json
import os
from pathlib import Path
import re
import subprocess
import sys

REPO = Path(__file__).resolve().parents[1]
VARIABLE = "SNAP_CODE_PROVENANCE"


def _from_git(repo):
    if not (Path(repo) / ".git").exists():        # a folder, or the file of a worktree
        return None

    def git(*command):
        return subprocess.run(["git", "-C", str(repo), *command], check=True, capture_output=True, text=True).stdout.strip()
    try:
        return {"commit": git("rev-parse", "HEAD"),
                "uncommitted_changes": bool(git("status", "--porcelain", "--untracked-files=no"))}
    except (OSError, subprocess.CalledProcessError):
        return None


def _from_file(path):
    try:
        record = json.loads(Path(path).read_text())
        commit, changes = record["commit"], record["uncommitted_changes"]
        if not re.fullmatch(r"[0-9a-f]{40}", commit) or type(changes) is not bool:
            raise ValueError("needs a full commit id and a boolean uncommitted_changes")
    except (OSError, ValueError, KeyError, TypeError) as error:
        print(f"[WARN] {VARIABLE}={path} is ignored: {error!r}", file=sys.stderr)
        return None
    return {"commit": commit, "uncommitted_changes": changes}


def git_state(repo=REPO):
    path = os.environ.get(VARIABLE)
    return _from_git(repo) or (_from_file(path) if path else None) or {"commit": None, "uncommitted_changes": None}
