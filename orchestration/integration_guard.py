"""Run on a compute node: exercise real dsub/CLI retries and idle recovery."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import time
import guard


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    guard.initialize(root, {"active_limit": 4, "max_attempts": 3, "minimum_run_seconds": 2,
                            "idle_seconds": 2, "wall_timeout_seconds": 300,
                            "excluded_nodes": ["agent-ARM-26"]})
    identities = {}
    for name, first in [("retry", "exit 17"), ("idle", "sleep 120")]:
        output, flag = root / f"{name}.outcome", root / f"{name}.first"
        props = {"rule": name, "input": [], "params": {}, "output": [str(output)], "log": []}
        script = root / f"{name}.sh"
        script.write_text("#!/bin/bash\n# properties = " + json.dumps(props) + "\nset -eu\n"
                          + f"if [ ! -e '{flag}' ]; then touch '{flag}'; {first}; fi\n"
                          + f"printf 'recovered\\n' > '{output}'\n")
        cmd = [sys.executable, str(Path(guard.__file__)), "--root", str(root), "submit", "1", name, str(script)]
        identities[name] = subprocess.check_output(cmd, text=True).strip()
    deadline = time.time() + 600
    while time.time() < deadline:
        guard.watch_once(root)
        states = {name: guard.status(root, job) for name, job in identities.items()}
        print(json.dumps({"time": time.time(), "states": states}), flush=True)
        if all(state == "success" for state in states.values()):
            break
        if "failed" in states.values():
            raise AssertionError(states)
        time.sleep(3)
    else:
        raise TimeoutError("integration recovery exceeded 600 seconds")
    with guard.transaction(root) as db:
        jobs = [dict(row) for row in db.execute("SELECT * FROM jobs")]
        events = [dict(row) for row in db.execute("SELECT * FROM events")]
    for row in jobs:
        assert row["attempt"] == 2, row
        assert row["id"] != row["current_id"], row
        assert guard.scheduler_rows([row["id"]])[0]["state"] in guard.TERMINAL_FAILURE
    for name in identities:
        assert (root / f"{name}.outcome").read_text() == "recovered\n"
    assert any(row["event"] == "idle-termination-requested" for row in events)
    (root / "validation.json").write_text(json.dumps({"jobs": jobs, "events": events}, indent=2))
    print("TEST PASSED: real failed and stalled jobs recovered; stable identities and outputs verified", flush=True)


if __name__ == "__main__":
    main()
