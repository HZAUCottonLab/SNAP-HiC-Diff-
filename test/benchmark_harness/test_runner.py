import sys

import pytest

from benchmark.runner import Limits, ToolFailure, run_command

FAST = Limits(20, 4, 1)


def python(code):
    return [sys.executable, "-c", code]


def test_success_records_resources_and_keeps_the_log(tmp_path):
    record = run_command(python("print('hello'); x = bytearray(80_000_000); import time; time.sleep(.6)"),
                         tmp_path / "log", FAST)
    assert record["peak_rss_gb"] > 0.07 and record["wall_seconds"] >= 0.6
    assert "hello" in (tmp_path / "log").read_text()


@pytest.mark.parametrize("code, limits, outcome", [
    ("raise SystemExit('broken input')", FAST, "error"),
    ("import time; time.sleep(30)", Limits(0.5, 4, 1), "timeout"),
    ("x = bytearray(200_000_000); import time; time.sleep(30)", Limits(20, 0.1, 1), "oom"),
    ("import os; os.kill(os.getpid(), 9)", FAST, "oom"),
])
def test_failures_are_classified(tmp_path, code, limits, outcome):
    with pytest.raises(ToolFailure) as failure:
        run_command(python(code), tmp_path / "log", limits)
    assert failure.value.outcome == outcome and failure.value.reason
    assert failure.value.record["command"]


def test_a_missing_program_is_an_error_not_a_crash(tmp_path):
    with pytest.raises(ToolFailure) as failure:
        run_command(["no-such-tool"], tmp_path / "log", FAST)
    assert (failure.value.outcome, failure.value.exit_code) == ("error", 127)
