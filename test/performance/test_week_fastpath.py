"""Scientific parity and bounded-I/O contracts for the week fast path."""
import importlib.util
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import h5py
import numpy as np
import pandas as pd
import cooler

ROOT = Path(os.environ.get('FASTPATH_CODE_ROOT', Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(ROOT / 'scripts'))
import compute_knn_empirical_pvalue as knn
import compare_gaussian_smoothed_windows as gaussian
import compare_iced_windows_tw as tw

REFERENCE = Path('/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.worktrees/cohort301-parallel-is/scripts/compute_knn_empirical_pvalue.py')
spec = importlib.util.spec_from_file_location('_frozen_knn_reference', REFERENCE)
reference = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reference)


class FastpathTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def tearDown(self):
        cache = sys.modules.get('window_io_cache')
        if cache is not None:
            cache.close_all()

    def h5(self, path, value=1):
        with h5py.File(path, 'w') as handle:
            for i in range(4):
                handle.create_group(f'w{i:06d}').create_dataset('matrix', data=np.full((5, 5), value + i, dtype=float))

    def fixture(self, seed=1):
        rng = np.random.default_rng(seed)
        bg = pd.DataFrame(rng.normal(size=(128, 5)), columns=['EC', 'IB', 'SP', 'score_a', 'score_b'])
        bg.loc[10:20, ['EC', 'IB', 'SP']] = bg.loc[0, ['EC', 'IB', 'SP']].values
        bg.loc[4, 'score_a'] = np.nan
        query = pd.DataFrame(rng.normal(size=(37, 5)), columns=bg.columns)
        query.loc[0, ['EC', 'IB', 'SP']] = bg.loc[0, ['EC', 'IB', 'SP']].values
        return query, bg

    def test_gaussian_opens_one_file_once_for_multiple_windows(self):
        path = self.root / 'windows.h5'
        self.h5(path)
        real_open = h5py.File
        with patch.object(h5py, 'File', side_effect=real_open) as opened:
            matrices = [gaussian.load_window_matrix(str(path), i) for i in range(4)]
        self.assertEqual(opened.call_count, 1)
        for i, matrix in enumerate(matrices):
            np.testing.assert_array_equal(matrix, np.full((5, 5), 1 + i))

    def test_replaced_and_deleted_inputs_are_not_served_from_stale_handles(self):
        path = self.root / 'windows.h5'
        replacement = self.root / 'new.h5'
        self.h5(path, 1)
        gaussian.load_window_matrix(str(path), 0)
        self.h5(replacement, 7)
        replacement.replace(path)
        np.testing.assert_array_equal(gaussian.load_window_matrix(str(path), 0), np.full((5, 5), 7.))
        path.unlink()
        with self.assertRaises(OSError):
            gaussian.load_window_matrix(str(path), 0)

    def test_cached_cooler_returns_identical_balanced_terminal_windows(self):
        folder = self.root / 'balanced/A'
        folder.mkdir(parents=True)
        path = folder / 'A__chr1_iced.cool'
        bins = pd.DataFrame({'chrom': ['chr1'] * 10, 'start': np.arange(10) * 4000,
                             'end': np.minimum((np.arange(10) + 1) * 4000, 39001)})
        i, j = np.triu_indices(10)
        pixels = pd.DataFrame({'bin1_id': i, 'bin2_id': j, 'count': (i + j + 1).astype(float)})
        cooler.create_cooler(str(path), bins, pixels, ordered=True)
        with h5py.File(path, 'r+') as handle:
            handle['bins'].create_dataset('weight', data=np.array([1, .5, np.nan, 0, 2, 1, 1, 1, 1, .5]))
        for start, end in [(0, 20000), (4000, 39001), (36000, 39001), (0, 20000)]:
            expected = cooler.Cooler(str(path)).matrix(balance=True, sparse=False).fetch(f'chr1:{start}-{end}')
            expected = np.asarray(expected, dtype=np.float64)
            expected = (expected + expected.T) / 2.
            actual = tw.fetch_ice_matrix('A', 'chr1', start, end, 4000, str(self.root))
            np.testing.assert_array_equal(actual, expected)

    def test_ice_offset_reader_is_loaded_once_for_repeated_windows(self):
        folder = self.root / 'balanced/A'
        folder.mkdir(parents=True)
        path = folder / 'A__chr1_iced.cool'
        n = 169
        bins = pd.DataFrame({'chrom': 'chr1', 'start': np.arange(n)*4000,
                             'end': (np.arange(n)+1)*4000,
                             'weight': np.where(np.arange(n)%31 == 0, np.nan, 0.5)})
        i, j = np.triu_indices(n)
        cooler.create_cooler(str(path), bins, pd.DataFrame({
            'bin1_id': i, 'bin2_id': j, 'count': (i+j+1).astype(float)}), ordered=True)
        real_get = h5py.Dataset.__getitem__
        reads = []

        def counted(dataset, key):
            if dataset.name == '/indexes/bin1_offset':
                reads.append(dataset.name)
            return real_get(dataset, key)

        with patch.object(h5py.Dataset, '__getitem__', counted):
            matrices = [tw.fetch_ice_matrix('A', 'chr1', 4000, (bins+1)*4000, 4000,
                                           str(self.root)) for bins in [25, 50, 75, 100, 125]]
        self.assertEqual(len(reads), 1, 'Do not reload all CSR offsets for each window')
        for size, actual in zip([25, 50, 75, 100, 125], matrices):
            expected = cooler.Cooler(str(path)).matrix(balance=True).fetch(f'chr1:4000-{(size+1)*4000}')
            np.testing.assert_array_equal(actual, (expected+expected.T)/2.)

    def test_knn_does_not_materialize_and_return_whole_neighbor_matrices(self):
        query, bg = self.fixture()
        expected = reference.compute_knn_pvalues(query, bg, 16, 1, ['score_a', 'score_b'], None)
        with patch.object(knn, '_knn_query_chunk', side_effect=AssertionError('Whole-matrix return must not be used')):
            actual = knn.compute_knn_pvalues(query, bg, 16, 1, ['score_a', 'score_b'], None)
        pd.testing.assert_frame_equal(actual, expected, check_exact=True)

    def test_knn_parallel_ties_and_background_changes_match_frozen_results(self):
        for seed in (1, 5):
            query, bg = self.fixture(seed)
            expected = reference.compute_knn_pvalues(query, bg, 16, 1, ['score_a', 'score_b'], None)
            actual = knn.compute_knn_pvalues(query, bg, 16, 2, ['score_a', 'score_b'], None)
            pd.testing.assert_frame_equal(actual, expected, check_exact=True)


if __name__ == '__main__':
    unittest.main()
