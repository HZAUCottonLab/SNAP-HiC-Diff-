"""Exact aggregation regression for the production genlouvain source."""

import ast
import itertools

import numpy as np
import pytest

from test_3dnetmod_exactness import CODE, assert_exact


def extracted_aggregation(path):
    """Execute the actual source aggregation AST, with a branch coverage flag only."""
    tree = ast.parse(path.read_text())
    function = next(node for node in tree.body if isinstance(node, ast.FunctionDef))
    loop = next(node for node in function.body if isinstance(node, ast.While))
    start = next(i for i, node in enumerate(loop.body)
                 if isinstance(node, ast.Assign)
                 and any(isinstance(t, ast.Name) and t.id == "b1" for t in node.targets))
    end = next(i for i in range(start, len(loop.body))
               if isinstance(loop.body[i], ast.Assign)
               and any(isinstance(t, ast.Name) and t.id == "B" for t in loop.body[i].targets))
    body = loop.body[start:end + 1]
    for node in body:
        if isinstance(node, ast.If):
            node.body.insert(0, ast.parse("took_fast = True").body[0])
    wrapper = ast.parse("def aggregate(B, Mb):\n    n = np.max(Mb)\n    took_fast = False\n")
    wrapper.body[0].body.extend(body + ast.parse("return B, took_fast").body)
    ast.fix_missing_locations(wrapper)
    namespace = {"np": np}
    exec(compile(wrapper, str(path), "exec"), namespace)
    return namespace["aggregate"]


def literal_original(B, Mb):
    """Original sum-loop oracle, including block and assignment order."""
    n = np.max(Mb)
    b1 = np.zeros((n, n))
    members = [np.flatnonzero(Mb == k) for k in range(1, n + 1)]
    rows = [index.reshape(-1, 1) for index in members]
    cols = [index.reshape(1, -1) for index in members]
    for i in range(1, n + 1):
        for j in range(i, n + 1):
            bm = B[rows[i - 1], cols[j - 1]].sum()
            b1[i - 1, j - 1] = bm
            b1[j - 1, i - 1] = bm
    B = b1.copy()
    return B


def layout_of(matrix, layout):
    if layout == "C":
        return np.array(matrix, order="C", copy=True)
    if layout == "F":
        return np.array(matrix, order="F", copy=True)
    if layout == "reverse":
        return matrix[::-1, ::-1]
    larger = np.empty((len(matrix) * 2, len(matrix) * 2), dtype=matrix.dtype)
    larger[::2, ::2] = matrix
    return larger[::2, ::2]


@pytest.mark.parametrize("layout", ["C", "F", "reverse", "stride"])
def test_literal_block_oracle(layout):
    new = extracted_aggregation(CODE / "genlouvain.py")
    # Raw IEEE encodings include both zero signs, subnormals, extremes, and both NaN kinds.
    bits = np.array([0, 1 << 63, 1, (1 << 63) + 1, 0x0010000000000000,
                     0x8010000000000000, 0x7fefffffffffffff, 0xffefffffffffffff,
                     0x7ff0000000000000, 0xfff0000000000000,
                     0x7ff8000000000001, 0x7ff0000000000001], dtype=np.uint64)
    values = bits.view(np.float64)
    # Asymmetric on purpose: mirroring must use label-upper blocks, not source symmetry.
    matrix = np.resize(values, (12, 12)).copy()
    matrix[1::2] = np.roll(matrix[1::2], 3, axis=1)
    rng = np.random.RandomState(719)
    raw = rng.bytes(64 * 64 * 8)
    random_bits = np.frombuffer(raw, dtype=np.float64).reshape(64, 64)
    finite_matrix = np.resize(values[:8], (12, 12)).copy()
    random_finite = random_bits.copy()
    random_finite[~np.isfinite(random_finite)] = -0.0
    for source in (matrix, random_bits, finite_matrix, random_finite):
        B = layout_of(source, layout)
        original_bytes = B.tobytes()
        m = len(B)
        labels = [np.arange(1, m + 1), np.arange(m, 0, -1), rng.permutation(m) + 1,
                  np.ones(m, dtype=int), np.arange(m) // 2 + 1,
                  np.r_[1, 1, np.arange(2, m)]]
        for Mb in labels:
            before_labels = Mb.tobytes()
            with np.errstate(all="ignore"):
                expected = literal_original(B, Mb)
                actual, fast = new(B, Mb)
            assert fast == (np.max(Mb) == len(Mb) and np.isfinite(B).all())
            assert_exact(expected, actual)
            assert expected.strides == actual.strides
            assert expected.flags.c_contiguous == actual.flags.c_contiguous
            assert B.tobytes() == original_bytes and Mb.tobytes() == before_labels


def test_every_small_permutation_and_signed_zero():
    new = extracted_aggregation(CODE / "genlouvain.py")
    for m in (1, 2, 3, 4):
        B = -np.zeros((m, m))
        B.flat[::2] = 0.0
        for order in itertools.permutations(range(1, m + 1)):
            Mb = np.array(order)
            actual, fast = new(B, Mb)
            assert fast
            assert_exact(literal_original(B, Mb), actual)
            assert not np.signbit(actual).any()


def test_finite_extremes_with_errors_raised():
    bits = np.array([0, 1 << 63, 1, (1 << 63) + 1, 0x7fefffffffffffff,
                     0xffefffffffffffff, 0x0010000000000000,
                     0x8010000000000000], dtype=np.uint64)
    B = np.resize(bits.view(np.float64), (8, 8))
    Mb = np.arange(8, 0, -1)
    with np.errstate(all="raise"):
        actual, fast = extracted_aggregation(CODE / "genlouvain.py")(B, Mb)
        expected = literal_original(B, Mb)
    assert fast
    assert_exact(expected, actual)


@pytest.mark.parametrize("mode", ["ignore", "warn", "raise"])
def test_nonfinite_fallback_error_behavior(mode):
    import warnings
    new = extracted_aggregation(CODE / "genlouvain.py")
    snan = np.array([0x7ff0000000000001], dtype=np.uint64).view(np.float64)[0]
    for B, Mb in ((np.array([[snan]]), np.array([1])),
                  (np.array([[np.inf, -np.inf], [np.nan, -0.0]]), np.array([2, 1])),
                  (np.array([[np.inf, -np.inf], [0.0, -0.0]]), np.array([1, 1]))):
        outputs = []
        for function in (literal_original, lambda B, Mb: new(B, Mb)[0]):
            with warnings.catch_warnings(record=True) as caught, np.errstate(all=mode):
                warnings.simplefilter("always")
                try:
                    value = function(B, Mb)
                    outcome = ("value", value)
                except FloatingPointError as error:
                    outcome = ("error", type(error).__name__, str(error))
            outputs.append((outcome, [(w.category.__name__, str(w.message)) for w in caught]))
        assert_exact(outputs[0], outputs[1])


@pytest.mark.parametrize("dtype", [np.float16, np.float32, np.longdouble, np.int32,
                                    np.int64, np.uint64, np.bool_, np.complex64,
                                    np.complex128, np.dtype("f8").newbyteorder("S")])
@pytest.mark.parametrize("layout", ["C", "F", "reverse", "stride"])
def test_other_dtype_fallback(dtype, layout):
    B = layout_of(np.arange(16).reshape(4, 4).astype(dtype), layout)
    Mb = np.array([3, 1, 4, 2])
    actual, fast = extracted_aggregation(CODE / "genlouvain.py")(B, Mb)
    assert not fast
    assert_exact(literal_original(B, Mb), actual)
