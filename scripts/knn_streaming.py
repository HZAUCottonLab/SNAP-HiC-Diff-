"""Score bounded KNN batches in workers without returning neighbor matrices."""
from pathlib import Path
import tempfile

from joblib import Parallel, delayed, dump, load
from sklearn.neighbors import BallTree

_background = None


def _initialize(background_path):
    global _background
    _background = load(background_path, mmap_mode='r')


def _score_chunk(features, query_scores, columns, k, score_window, background=None):
    background = _background if background is None else background
    if background is None:
        raise RuntimeError('KNN worker background was not initialized')
    distances, indices = background['tree'].query(features, k=k)
    return [score_window(i, indices, distances, background['scores'], query_scores, columns)
            for i in range(len(features))]


def score_chunks(query_features, background_features, background_scores,
                 query_scores, columns, k, n_jobs, score_window, chunk_windows=256):
    if n_jobs < 1 or chunk_windows < 1:
        raise ValueError('Worker count and window batch size must be positive')
    size = min(chunk_windows, max(1, len(query_features) // n_jobs))
    background = {'tree': BallTree(background_features, metric='euclidean'),
                  'scores': background_scores}

    def arguments():
        for start in range(0, len(query_features), size):
            yield (query_features[start:start+size],
                   {name: values[start:start+size] for name, values in query_scores.items()},
                   columns, k, score_window)

    if n_jobs == 1:
        chunks = [_score_chunk(*args, background=background) for args in arguments()]
    else:
        # The one immutable tree and score arrays are mapped by each worker.
        # String initializer arguments also make reusable-pool comparisons safe
        # when another comparison/background runs in the same Python process.
        with tempfile.TemporaryDirectory(prefix='snap-knn-') as directory:
            path = str(Path(directory) / 'background.joblib')
            dump(background, path, compress=0)
            chunks = Parallel(n_jobs=n_jobs, batch_size=1,
                              initializer=_initialize, initargs=(path,))(
                delayed(_score_chunk)(*args) for args in arguments())
    return [row for chunk in chunks for row in chunk]
