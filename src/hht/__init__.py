"""Hilbert-Huang Transform from scratch."""

from .emd import EMDResult, emd, find_extrema
from .hilbert import (
    InstantaneousFrequency,
    analytic_signal,
    hilbert,
    instantaneous_frequency,
)
from .spline import natural_cubic_spline

__all__ = [
    "EMDResult",
    "InstantaneousFrequency",
    "analytic_signal",
    "emd",
    "find_extrema",
    "hilbert",
    "instantaneous_frequency",
    "natural_cubic_spline",
]
