"""Compatibility shims so the 2019 Akita checkpoint loads on Keras 2.15.

Two independent mismatches between the 2019 serialisation and current basenji:

  1. Names.  The 2019 checkpoint stores ``UpperTriu``; current basenji calls the
     same layer ``UpperTri``.

  2. Constructor signatures.  The 2019 layers call ``super().__init__()`` with
     no keyword arguments, so restoring a saved config that carries ``name``,
     ``trainable`` and ``dtype`` raises ``unexpected keyword argument``.

The shims below keep the REAL implementations -- output geometry must not be
faked -- and only absorb the extra serialisation kwargs.

Augmentation layers (``StochasticReverseComplement``, ``StochasticShift``) are
training-only. At inference they are the identity map, so a passthrough is
semantically exact rather than an approximation.
"""
import tensorflow as tf
from basenji import layers as L


def _tolerant(base):
    """Wrap a layer class so it accepts and ignores serialisation kwargs."""

    class _T(base):
        def __init__(self, **kwargs):
            name = kwargs.pop("name", None)
            dtype = kwargs.pop("dtype", None)
            trainable = kwargs.pop("trainable", True)
            kwargs.pop("batch_input_shape", None)
            super().__init__(**kwargs)
            if name is not None:
                self._name = name
            self._trainable = trainable
            if dtype is not None:
                self._dtype_policy = tf.keras.mixed_precision.Policy(dtype)

        def get_config(self):
            cfg = super().get_config()
            return cfg

    _T.__name__ = base.__name__
    return _T


class _Passthrough(tf.keras.layers.Layer):
    """Identity map for training-time augmentation layers.

    ``StochasticReverseComplement`` returns a ``(sequence, reverse_flag)`` pair
    even at inference -- ``SwitchReverse`` consumes that second tensor -- so the
    inference form must preserve the arity, not just the values.
    """

    def __init__(self, **kwargs):
        kwargs.pop("rate", None)
        kwargs.pop("shift_max", None)
        kwargs.pop("shift_left", None)
        kwargs.pop("symmetric", None)
        kwargs.pop("pad", None)
        super().__init__(**kwargs)

    def call(self, inputs, training=None):
        return inputs, tf.constant(False)


def custom_objects():
    return {
        # structural -- real implementations, tolerant constructors
        "OneToTwo": _tolerant(L.OneToTwo),
        "ConcatDist2D": _tolerant(L.ConcatDist2D),
        "Symmetrize2D": _tolerant(L.Symmetrize2D),
        "UpperTriu": _tolerant(L.UpperTri),   # 2019 name
        "UpperTri": _tolerant(L.UpperTri),
        "AverageTo2D": _tolerant(L.AverageTo2D),
        "MaxTo2D": _tolerant(L.MaxTo2D),
        "SwitchReverse": _tolerant(L.SwitchReverse),
        "SwitchReverseTriu": _tolerant(L.SwitchReverseTriu),
        "Cropping2D": tf.keras.layers.Cropping2D,
        # augmentation -- identity at inference
        "StochasticReverseComplement": _Passthrough,
        "StochasticShift": _Passthrough,
        "EnsembleReverseComplement": _Passthrough,
        "EnsembleShift": _Passthrough,
    }
