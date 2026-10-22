import os, sys, time
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "vendor", "basenji"))
import numpy as np
import tensorflow as tf
from basenji import layers as L

import keras; print("TF", tf.__version__, "Keras", keras.__version__, flush=True)

custom = {
    "ConcatDist2D": L.ConcatDist2D,
    "Symmetrize2D": L.Symmetrize2D,
    "UpperTri": L.UpperTri,
    "OneToTwo": L.OneToTwo,
    "Cropping2D": tf.keras.layers.Cropping2D,
    "AverageTo2D": L.AverageTo2D,
    "MaxTo2D": L.MaxTo2D,
}

t0 = time.time()
model = tf.keras.models.load_model(
    os.path.join(os.path.dirname(__file__), "..", "weights", "model_best_v1.h5"),
    custom_objects=custom, compile=False)
print(f"loaded in {time.time()-t0:.1f}s", flush=True)
model.summary(line_length=100)
