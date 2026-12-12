"""Durable exactness checks for the consensus score cache."""

import subprocess
import sys
import warnings

import numpy as np
import pytest

from test_3dnetmod_exactness import REPO, assert_exact, reference
import get_similarity_consensus as consensus_module


def _observe(function, communities):
    """Read intermediates from the complete function without replacing its arithmetic."""
    state = {}

    def trace(frame, event, arg):
        if frame.f_code is function.__code__:
            if event == "return" and "avg_simm" in frame.f_locals:
                state.update({name: frame.f_locals[name].copy()
                              for name in ("pairwise_simm", "avg_pairwise_simm")})
                state["idx"] = int(frame.f_locals["idx"])
            return trace
        return None

    previous = sys.gettrace()
    try:
        sys.settrace(trace)
        result = function(communities)
    finally:
        sys.settrace(previous)
    return result, state


def _cases():
    rows = np.array([[0, 0, 1, 1], [0, 1, 0, 1], [2, 2, 3, 3],
                     [0, 0, 0, 0], [0, 1, 2, 3]], dtype=np.float64)
    base = np.tile(rows, (4, 1))
    signed = base.copy()
    signed[0, signed[0] == 0] = -0.0
    yield "duplicates", base, 15
    yield "reversed", base[::-1], 15
    yield "all_unique", np.array([[(i >> k) & 1 for k in range(5)]
                                  for i in range(20)], dtype=np.float64), 210
    yield "all_repeated", np.tile(rows[0], (20, 1)), 1
    yield "signed_zero", signed, 21
    yield "fortran", np.asfortranarray(base), 15
    yield "strided", np.repeat(base, 2, axis=1)[:, ::2], 15
    yield "first_tie", rows[[0, 1, 0, 1]], 3


@pytest.mark.parametrize("name,communities,expected_calls", list(_cases()))
def test_cached_scores_match_complete_reference(name, communities, expected_calls, monkeypatch):
    original = reference("get_similarity_consensus")["get_similarity_consensus"]
    before = communities.tobytes()
    expected, old_state = _observe(original, communities)
    calls = []
    scorer = consensus_module.adjusted_rand_score

    def counted(left, right):
        calls.append((left.tobytes(), right.tobytes()))
        return scorer(left, right)

    monkeypatch.setattr(consensus_module, "adjusted_rand_score", counted)
    observed, new_state = _observe(consensus_module.get_similarity_consensus, communities)
    assert_exact(expected, observed)
    assert old_state.keys() == new_state.keys()
    for key in old_state:
        assert_exact(old_state[key], new_state[key])
    raw_rows = [row.tobytes() for row in communities]
    raw_pairs = {tuple(sorted((raw_rows[i], raw_rows[j])))
                 for i in range(len(raw_rows)) for j in range(i, len(raw_rows))}
    assert len(calls) == expected_calls == len(raw_pairs), name
    assert {tuple(sorted(pair)) for pair in calls} == raw_pairs
    assert communities.tobytes() == before
    selected = communities[new_state["idx"], :]
    assert observed[0].__array_interface__["data"] == selected.__array_interface__["data"]
    assert observed[0].strides == selected.strides
    assert np.shares_memory(observed[0], communities)
    if name == "first_tie":
        assert new_state["pairwise_simm"][0, 1] < 0
        assert new_state["idx"] == 0


@pytest.mark.parametrize("value", [np.nan, np.inf, 0.5])
def test_unsupported_values_keep_reference_behavior(value):
    communities = np.tile(np.array([[0., 0., 1., 1.], [0., 1., 0., 1.]]), (10, 1))
    communities[0, 0] = value
    path = "scripts/python3_3dnetmod/get_similarity_consensus.py"
    source = subprocess.check_output(
        ["git", "show", f"b77291a4c0399ac65ddefb93b3090356912d7be0:{path}"],
        cwd=REPO, text=True)
    namespace = {"__name__": "pre_cache_consensus", "__file__": str(REPO / path)}
    exec(compile(source, path, "exec"), namespace)
    original = namespace["get_similarity_consensus"]

    def outcome(function):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                result = function(communities)
            except Exception as error:
                result = (type(error), str(error))
        return result, [(item.category, str(item.message)) for item in caught]

    expected, old_warnings = outcome(original)
    observed, new_warnings = outcome(consensus_module.get_similarity_consensus)
    if isinstance(expected[0], type) and issubclass(expected[0], Exception):
        assert expected == observed
    else:
        assert_exact(expected, observed)
    assert old_warnings == new_warnings
