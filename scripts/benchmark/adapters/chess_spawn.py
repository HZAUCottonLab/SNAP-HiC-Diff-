"""Run the unmodified ``chess`` program with worker processes started by ``spawn``.

``chess sim`` forks its workers while threads of its C libraries are alive. The child can
inherit a locked mutex and then waits for ever: about 1 in 10 runs hung on the login node,
always at "Launching workers", and would have used the full 24 h limit. A spawned worker
starts from a clean process, so it cannot inherit a lock. The computation is unchanged.

Workers and the resource tracker of ``multiprocessing`` stay behind when this process is killed.
They share its process group, which ``runner.run_command`` always ends.
"""
import multiprocessing
import runpy
import shutil
import sys

if __name__ == "__main__":
    multiprocessing.set_start_method("spawn")
    program = shutil.which("chess")
    if program is None:
        sys.exit("chess is not on PATH")
    sys.argv[0] = program
    runpy.run_path(program, run_name="__main__")
