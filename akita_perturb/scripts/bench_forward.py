"""Time one Akita forward pass and sanity-check the output field."""
import os, sys, time
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "vendor", "basenji"))
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import tensorflow as tf
import akita_compat

W = os.path.join(os.path.dirname(__file__), "..", "weights", "model_best_v1.h5")
m = tf.keras.models.load_model(W, custom_objects=akita_compat.custom_objects(), compile=False)

rng = np.random.default_rng(0)
# one-hot sequence, 1 Mb
seq = np.zeros((1, 1048576, 4), dtype=np.float32)
idx = rng.integers(0, 4, size=1048576)
seq[0, np.arange(1048576), idx] = 1.0

for rep in range(3):
    t0 = time.time()
    y = m(seq, training=False)
    dt = time.time() - t0
    y = y.numpy() if hasattr(y, "numpy") else np.asarray(y)
    print(f"rep{rep}: {dt:.2f}s  shape={y.shape}  "
          f"min={y.min():.3f} max={y.max():.3f} mean={y.mean():.3f}", flush=True)
