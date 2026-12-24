"""External-map functions for FITS one-based centroids."""

import numpy as np


def amp(x, y):
    return np.floor((np.asarray(x) - 0.5) / 1152).astype(int).clip(0, 7) + 8 * (
        np.asarray(y) > 4616.5
    )


def basis(x, y, steps=False):
    X = (np.asarray(x) - 4608.5) / 4608
    Y = (np.asarray(y) - 4616.5) / 4616
    cols = [X**j * Y ** (k - j) for k in range(1, 4) for j in range(k + 1)]
    Z = np.stack(cols, axis=-1)
    if steps:
        Z = np.column_stack([Z, np.eye(16)[amp(x, y)][:, 1:]])
    return Z


def predict(x, y, model, name):
    return basis(x, y, name.startswith("steps")) @ np.asarray(model[name])
