"""Exact comparison of consensus selection with the frozen implementation."""

import warnings

import numpy as np
import pytest

from test_3dnetmod_exactness import assert_exact, reference
import get_similarity_consensus as consensus_module
import get_variance as variance_module


def _cases():
    base = np.array([[1, 1, 2, 2], [8, 8, 9, 9], [1, 2, 1, 2]])
    return [
        pytest.param(base[:1].copy(), id="one-partition"),
        pytest.param(np.tile(base[0], (4, 1)), id="repeated-partition"),
        pytest.param(np.array([[1, 1, 2, 2], [30, 30, 40, 40], [2, 1, 2, 1]]),
                     id="relabeled-partitions"),
        pytest.param(np.ones((4, 7), dtype=int), id="all-same-label"),
        pytest.param(np.tile(np.arange(7), (4, 1)), id="singleton-clusters"),
        # Rows 0 and 1 tie at the maximal mean; np.argmax must keep row 0.
        pytest.param(np.array([[1, 1, 2, 2], [1, 2, 1, 2],
                               [1, 1, 2, 2], [1, 2, 1, 2]]), id="mean-tie"),
    ]


def test_ari_triangle_exact_and_count(monkeypatch):
    rows = np.array([[1, 1, 2, 2], [8, 8, 9, 9],
                     [1, 2, 1, 2], [1, 1, 1, 1], [1, 2, 3, 4]])
    communities = np.tile(rows, (4, 1))
    original = reference("get_similarity_consensus")["get_similarity_consensus"]
    expected = original(communities)
    actual_ari = consensus_module.adjusted_rand_score
    calls = []

    def counted(left, right):
        calls.append((left.copy(), right.copy()))
        return actual_ari(left, right)

    monkeypatch.setattr(consensus_module, "adjusted_rand_score", counted)
    observed = consensus_module.get_similarity_consensus(communities)
    assert_exact(expected, observed)
    assert np.shares_memory(observed[0], communities)
    assert len(calls) == 210


@pytest.mark.parametrize("communities", _cases())
def test_special_partitions_match_frozen(communities):
    original = reference("get_similarity_consensus")["get_similarity_consensus"]
    expected = original(communities)
    observed = consensus_module.get_similarity_consensus(communities)
    assert_exact(expected, observed)
    assert np.shares_memory(observed[0], communities)


def test_unsupported_empty_partition_input_preserves_exception():
    communities = np.empty((0, 4), dtype=int)
    original = reference("get_similarity_consensus")["get_similarity_consensus"]
    with warnings.catch_warnings(record=True) as old_warnings:
        warnings.simplefilter("always", RuntimeWarning)
        with pytest.raises(Exception) as old_error:
            original(communities)
    with warnings.catch_warnings(record=True) as new_warnings:
        warnings.simplefilter("always", RuntimeWarning)
        with pytest.raises(type(old_error.value)):
            consensus_module.get_similarity_consensus(communities)
    assert old_warnings
    assert [(w.category, str(w.message)) for w in old_warnings] == [
        (w.category, str(w.message)) for w in new_warnings]


def test_nearest_boundary_filters_each_side():
    from get_variance import _nearest_boundary

    boundaries = np.array([9, 12], dtype=np.intp)
    assert _nearest_boundary(boundaries, np.intp(10), np.intp(2), np.intp(10)) == boundaries[1]
    tied = np.array([8, 12], dtype=np.intp)
    assert _nearest_boundary(tied, np.intp(10), np.intp(10), np.intp(10)) == tied[0]
    assert _nearest_boundary(tied, np.intp(10), np.intp(4), np.intp(4)) is None
    assert _nearest_boundary(np.array([10], dtype=np.intp), np.intp(10),
                             np.intp(1), np.intp(1)) == np.intp(10)


@pytest.mark.parametrize("thresholded", [False, True])
@pytest.mark.parametrize("edges", [False, True])
@pytest.mark.parametrize("kind", ["regular", "mean"])
def test_boundary_wrappers_exact(thresholded, edges, kind, capsys):
    ci = np.array([[1, 1, 2, 2, 3, 3], [1, 2, 2, 3, 3, 3],
                   [1, 1, 1, 1, 1, 1], [1, 1, 2, 2, 3, 3]])
    name = "get_variance_about_boundaries" + ("_size_thresholded" if thresholded else "")
    old = reference("get_variance")[name]
    for values in ([], [2, 4], [4, 2], [2, 2, 4], [1, 5], [0, 6], [7]):
        original_markers = np.array(values, dtype=np.intp)
        current_markers = original_markers.copy()
        args = (0,) if thresholded else ()
        expected = old(ci.copy(), original_markers, *args, return_edges=edges, type=kind)
        old_stdout = capsys.readouterr().out
        observed = getattr(variance_module, name)(ci.copy(), current_markers,
                                                  *args, return_edges=edges, type=kind)
        new_stdout = capsys.readouterr().out
        assert_exact(expected, observed)
        assert_exact(original_markers, current_markers)
        assert old_stdout == new_stdout


@pytest.mark.parametrize("thresholded", [False, True])
@pytest.mark.parametrize("values", [[2, 4], [4, 2], [2, 2, 4], [0, 6], [7]])
def test_boundary_wrapper_fallback_inputs(thresholded, values, capsys):
    ci = np.array([[1, 1, 2, 2, 3, 3], [1, 2, 2, 3, 3, 3]])
    name = "get_variance_about_boundaries" + ("_size_thresholded" if thresholded else "")
    args = (0,) if thresholded else ()
    old = reference("get_variance")[name]
    for markers in (list(values), np.array(values, dtype=float),
                    np.array(values, dtype=np.int32) if np.dtype(np.intp) != np.dtype(np.int32) else list(values)):
        old_markers = markers.copy()
        new_markers = markers.copy()
        try:
            expected = old(ci.copy(), old_markers, *args)
        except Exception as old_error:
            old_stdout = capsys.readouterr().out
            with pytest.raises(type(old_error)):
                getattr(variance_module, name)(ci.copy(), new_markers, *args)
            new_stdout = capsys.readouterr().out
            assert_exact(old_markers, new_markers)
            assert old_stdout == new_stdout
        else:
            old_stdout = capsys.readouterr().out
            observed = getattr(variance_module, name)(ci.copy(), new_markers, *args)
            new_stdout = capsys.readouterr().out
            assert_exact(expected, observed)
            assert_exact(old_markers, new_markers)
            assert old_stdout == new_stdout


@pytest.mark.parametrize("thresholded", [False, True])
def test_boundary_mode_matches_frozen_exception(thresholded, capsys):
    ci = np.array([[1, 1, 2, 2, 3, 3], [1, 1, 2, 2, 3, 3]])
    name = "get_variance_about_boundaries" + ("_size_thresholded" if thresholded else "")
    args = (0,) if thresholded else ()
    old = reference("get_variance")[name]
    markers = np.array([2, 4], dtype=np.intp)
    try:
        expected = old(ci.copy(), markers.copy(), *args, type="mode")
    except Exception as error:
        old_stdout = capsys.readouterr().out
        with pytest.raises(type(error)):
            getattr(variance_module, name)(ci.copy(), markers.copy(), *args, type="mode")
        assert old_stdout == capsys.readouterr().out
    else:
        old_stdout = capsys.readouterr().out
        observed = getattr(variance_module, name)(ci.copy(), markers.copy(), *args, type="mode")
        assert_exact(expected, observed)
        assert old_stdout == capsys.readouterr().out


def test_trash_caller_matches_frozen_with_old_variance_imports(tmp_path, monkeypatch, capsys):
    import trash_community_removal_avg_num_comm as current

    old = reference("trash_community_removal_avg_num_comm")
    old_variance = reference("get_variance")
    old["get_variance_about_boundaries_size_thresholded"] = old_variance[
        "get_variance_about_boundaries_size_thresholded"]
    old["get_variance_about_boundaries"] = old_variance[
        "get_variance_about_boundaries"]
    ci = np.array([[1, 1, 2, 2, 3, 3], [1, 1, 1, 1, 2, 2],
                   [1, 1, 1, 1, 1, 1]])
    consensus = np.array([1, 1, 2, 2, 3, 3])
    blocks = {"chr1": {3: ci}}
    levels = {"chr1": {3: consensus}}
    captured = []

    def capture(level_consensus, level_variances_presizethreshold, *args):
        captured.append(level_variances_presizethreshold["chr1"][3].copy())

    def configure(target, output):
        dependencies = {
            "create_bin_location_dict": lambda bed_file: {},
            "get_colormap": lambda: None,
            "consensus_filtered_filename": lambda *args: "result.txt",
            "create_results_output_genomewide_remove_trash": capture,
            "OUTDIR": str(output),
        }
        if isinstance(target, dict):
            target.update(dependencies)
        else:
            for name, value in dependencies.items():
                monkeypatch.setattr(target, name, value)

    old_output = tmp_path / "old"
    new_output = tmp_path / "new"
    configure(old, old_output)
    old["trash_community_removal"]({"plots": "False"}, blocks, levels, {},
                                    "cell", "bed", "tag")
    old_stdout = capsys.readouterr().out
    old_variances = captured.pop()
    configure(current, new_output)
    current.trash_community_removal({"plots": "False"}, blocks, levels, {},
                                    "cell", "bed", "tag")
    assert capsys.readouterr().out == old_stdout
    assert_exact(old_variances, captured.pop())
    old_file = next(old_output.rglob("result.txt"))
    new_file = next(new_output.rglob("result.txt"))
    assert old_file.read_bytes() == new_file.read_bytes()


def test_consensus_tie_returns_first_row_view():
    communities = np.array([[1, 1, 2, 2], [1, 2, 1, 2],
                            [1, 1, 2, 2], [1, 2, 1, 2]])
    original = reference("get_similarity_consensus")["get_similarity_consensus"]
    expected = original(communities)
    observed = consensus_module.get_similarity_consensus(communities)
    assert_exact(expected, observed)
    assert np.shares_memory(expected[0], communities[0])
    assert np.shares_memory(observed[0], communities[0])


@pytest.mark.parametrize("edges", [False, True])
@pytest.mark.parametrize("kind", ["regular", "mean"])
def test_positive_size_threshold_keeps_and_drops_markers(edges, kind, capsys):
    ci = np.array([[1, 1, 2, 3, 3, 3, 3, 3, 4, 4, 4, 4],
                   [1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3],
                   [1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3]])
    old_markers = np.array([8, 2, 3], dtype=np.intp)
    new_markers = old_markers.copy()
    name = "get_variance_about_boundaries_size_thresholded"
    original = reference("get_variance")[name]
    expected = original(ci.copy(), old_markers, 2, return_edges=edges, type=kind)
    old_stdout = capsys.readouterr().out
    observed = getattr(variance_module, name)(
        ci.copy(), new_markers, 2, return_edges=edges, type=kind)
    assert capsys.readouterr().out == old_stdout
    assert list(expected[3]) == [3, 8]
    assert_exact(expected, observed)
    assert_exact(old_markers, new_markers)
