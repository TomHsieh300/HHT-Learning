"""Hilbert-Huang Transform from scratch."""

from .decomposition import EMDResult, emd, find_extrema
from .ensemble import EnsembleResult, ceemdan, eemd
from .analytic import (
    InstantaneousFrequency,
    analytic_signal,
    hilbert,
    instantaneous_frequency,
)
from .options import EMDOptions
from .spectrum import HilbertSpectrum, hilbert_spectrum, marginal_spectrum
from .spline import natural_cubic_spline

__all__ = [
    "EnsembleResult",
    "ceemdan",
    "eemd",
    "EMDOptions",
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
