"""Bitwise comparison of the current 3DNetMod cores with their frozen source."""

from pathlib import Path
import ast
import random
import subprocess
import sys

import numpy as np
import pytest


REPO = Path(__file__).resolve().parents[2]
CODE = REPO / "scripts/python3_3dnetmod"
FIXTURE = Path(__file__).parent / "fixtures/3dnetmod_real_windows.npz"
REF = "7c4dd8a5f785b75bd7844c12c0eeaa2f2b146dcc"
sys.path.insert(0, str(CODE))


def reference(name):
    path = f"scripts/python3_3dnetmod/{name}.py"
    source = subprocess.check_output(["git", "show", f"{REF}:{path}"], cwd=REPO, text=True)
    namespace = {"__name__": f"reference_{name}", "__file__": str(CODE / f"{name}.py")}
    exec(compile(source, path, "exec"), namespace)
    return namespace


def implementations():
    import assign_communities_gen_louvain
    import genlouvain
    import null_model_und_sign

    # null_model_und_sign imports this sole algorithm dependency from the worktree.
    path = "scripts/python3_3dnetmod/randmio_und_signed.py"
    frozen_dependency = subprocess.check_output(
        ["git", "show", f"{REF}:{path}"], cwd=REPO
    )
    # File-header comments may change; the algorithm dependency must stay identical.
    assert ast.dump(ast.parse((REPO / path).read_bytes()), include_attributes=False) == ast.dump(
        ast.parse(frozen_dependency), include_attributes=False
    )
    old_g = reference("genlouvain")["genlouvain"]
    old_n = reference("null_model_und_sign")["null_model_und_sign"]
    old_a = reference("assign_communities_gen_louvain")
    old_a["genlouvain"] = old_g
    return (
        (old_g, old_n, old_a["assign_sorted_communities_gen_louvain"]),
        (
            genlouvain.genlouvain,
            null_model_und_sign.null_model_und_sign,
            assign_communities_gen_louvain.assign_sorted_communities_gen_louvain,
        ),
    )


def assert_exact(left, right):
    """Compare shape, dtype and non-NaN bytes, including signed zero and infinity."""
    if isinstance(left, np.ndarray) or isinstance(right, np.ndarray):
        a, b = np.asarray(left), np.asarray(right)
        assert a.dtype == b.dtype and a.shape == b.shape
        if np.issubdtype(a.dtype, np.inexact):
            assert np.array_equal(np.isnan(a), np.isnan(b))
            mask = ~np.isnan(a)
            assert a[mask].tobytes() == b[mask].tobytes()
        else:
            assert a.tobytes() == b.tobytes()
    elif isinstance(left, (list, tuple)):
        assert type(left) is type(right) and len(left) == len(right)
        for a, b in zip(left, right):
            assert_exact(a, b)
    elif isinstance(left, (float, np.floating)):
        assert_exact(np.asarray(left), np.asarray(right))
    else:
        assert type(left) is type(right) and left == right


def exercise(impl, matrix, seeds):
    from construct_nulls import construct_NG_null

    g, n, assign = impl
    np.random.seed(123)
    random.seed(123)
    a = matrix.copy()
    np.fill_diagonal(a, 0)
    null = construct_NG_null(a)
    results = []
    for gamma in (0.0, 1.5, 3.1999999999999758):
        for seed in (int(seeds[0]), int(seeds[-1])):
            b = (a - gamma * null) / np.sum(a)
            results.append((g(b, seed), b.copy(), random.getstate(), np.random.get_state()))
    # Start on the final real seed to cover sequence wraparound.
    seed_list = [int(s) for s in seeds]
    assigned = assign(a, null, len(seeds), 1.5, seed_list, len(seeds) - 1)
    results.append((assigned, a.copy(), null.copy(), seed_list.copy(),
                    random.getstate(), np.random.get_state()))
    source = matrix.copy()
    results.append((n(source, "True", 1, wei_freq=0.1), source,
                    random.getstate(), np.random.get_state()))
    results.append((a, null))
    return results


@pytest.mark.parametrize("layout", ["C", "F", "reverse", "stride"])
def test_aggregation_index_views(layout):
    base = np.arange(64, dtype=np.float64).reshape(8, 8)
    base[0, :4] = [0.0, -0.0, np.inf, np.nan]
    matrix = {"C": base, "F": np.asfortranarray(base),
              "reverse": base[::-1, ::-1], "stride": base[::2, ::2]}[layout]
    members = [np.array([], dtype=np.intp), np.array([0], dtype=np.intp),
               np.array([1], dtype=np.intp),
               np.arange(0, len(matrix), 2, dtype=np.intp),
               np.arange(len(matrix), dtype=np.intp)]
    for left in members:
        for right in members:
            old = matrix[np.ix_(left, right)]
            new = matrix[left.reshape(-1, 1), right.reshape(1, -1)]
            assert old.strides == new.strides
            assert old.flags.c_contiguous == new.flags.c_contiguous
            assert old.flags.f_contiguous == new.flags.f_contiguous
            assert old.tobytes() == new.tobytes()
            assert_exact(old, new)
            assert_exact(np.sum(old), np.sum(new))
            assert_exact(np.sum(old), old.sum())

def test_comparator_rejects_one_bit_change():
    a = np.array([1.0])
    b = np.nextafter(a, np.inf)
    with pytest.raises(AssertionError):
        assert_exact(a, b)
    with pytest.raises(AssertionError):
        assert_exact(np.array([0.0]), np.array([-0.0]))


@pytest.mark.parametrize("signal", ["raw", "balanced"])
@pytest.mark.parametrize("resolution", [4, 8, 20])
@pytest.mark.parametrize("category", ["sparse", "dense"])
def test_existing_windows_exact(signal, resolution, category, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with np.load(FIXTURE, allow_pickle=False) as fixture:
        a = fixture[f"matrix_{signal}_{resolution}_{category}"]
        seeds = fixture["seeds"]
    old, new = implementations()
    assert_exact(exercise(old, a, seeds), exercise(new, a, seeds))


def test_louvain_threshold_inputs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    old, new = implementations()
    for weight in (np.nextafter(1e-10, 0.0), 1e-10, np.nextafter(1e-10, np.inf)):
        b = np.array([[0., weight], [weight, 0.]])
        assert_exact(old[0](b.copy(), 1), new[0](b.copy(), 1))
