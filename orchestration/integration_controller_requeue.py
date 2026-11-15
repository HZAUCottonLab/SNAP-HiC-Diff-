"""Real scheduler test: SIGBUS the controller once, preserve its remote worker."""
import json
import os
from pathlib import Path
import signal
import sys
import time

import guard


root = Path(sys.argv[1]).resolve()
receipt = root / "controller_receipt.json"
if not receipt.exists():
    guard.initialize(root, {"active_limit": 4, "max_attempts": 3,
                           "minimum_run_seconds": 600, "idle_seconds": 600,
                           "wall_timeout_seconds": 300,
                           "excluded_nodes": ["agent-ARM-04", "agent-ARM-26"]})
    script = root / "worker.sh"
    props = {"rule": "controller_requeue_worker", "input": [], "params": {},
             "output": [str(root / "worker_result.txt")], "log": []}
    script.write_text("#!/bin/bash\n# properties = " + json.dumps(props) + "\nset -eu\n"
                      + f"sleep 30\nprintf 'preserved\\n' > '{root / 'worker_result.txt'}'\n")
    job = guard.submit(root, 1, props["rule"], script)
    receipt.write_text(json.dumps({"worker": job, "first_controller_pid": os.getpid(),
                                   "first_attempt": time.time()}) + "\n")
    print("INJECTING SIGBUS ONCE; remote worker identity persisted", flush=True)
    os.kill(os.getpid(), signal.SIGBUS)

record = json.loads(receipt.read_text())
assert record["first_controller_pid"] != os.getpid()
deadline = time.time() + 300
while time.time() < deadline:
    guard.watch_once(root)
    state = guard.status(root, record["worker"])
    print(json.dumps({"resumed": True, "worker": record["worker"], "state": state}), flush=True)
    if state == "success":
        break
    assert state != "failed"
    time.sleep(3)
else:
    raise TimeoutError("preserved worker did not complete")
with guard.transaction(root) as db:
    jobs = [dict(r) for r in db.execute("SELECT id,current_id,state,attempt FROM jobs")]
assert len(jobs) == 1 and jobs[0]["attempt"] == 1, jobs
assert (root / "worker_result.txt").read_text() == "preserved\n"
(root / "validation.json").write_text(json.dumps({"passed": True, "jobs": jobs, "receipt": record}, indent=2))
print("TEST PASSED: scheduler recovered SIGBUS controller; one original worker, no duplicate submission", flush=True)
