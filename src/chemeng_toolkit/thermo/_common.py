"""Input checks shared by the property functions."""
import numpy as np


def as_positive_array(value, name):
    """Return value as a float array, or raise ValueError if any entry is not above zero."""
    array = np.asarray(value, dtype=float)
    if not np.all(np.isfinite(array) & (array > 0)):
        raise ValueError(f"{name} must be a finite number above zero, got {value}")
    return array


def match_input(array):
    """Return a plain float for a single input and an array otherwise."""
    return float(array) if array.ndim == 0 else array


def range_offset(value, low, high):
    """Distance from value to the range: 0 inside it, positive outside it."""
    return max(low - value, value - high, 0.0)
