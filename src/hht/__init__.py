"""Hilbert-Huang Transform from scratch."""

from .emd import EMDResult, emd, find_extrema
from .spline import natural_cubic_spline

__all__ = ["EMDResult", "emd", "find_extrema", "natural_cubic_spline"]
