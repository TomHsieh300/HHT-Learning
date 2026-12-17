"""Hilbert-Huang Transform from scratch."""

from .emd import EMDResult, emd, find_extrema
from .hilbert import (
    InstantaneousFrequency,
    analytic_signal,
    hilbert,
    instantaneous_frequency,
)
from .spectrum import HilbertSpectrum, hilbert_spectrum, marginal_spectrum
from .spline import natural_cubic_spline

__all__ = [
    "EMDResult",
    "HilbertSpectrum",
    "InstantaneousFrequency",
    "analytic_signal",
    "emd",
    "find_extrema",
    "hilbert",
    "hilbert_spectrum",
    "instantaneous_frequency",
    "marginal_spectrum",
    "natural_cubic_spline",
]
