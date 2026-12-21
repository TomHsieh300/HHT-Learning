"""Hilbert-Huang Transform from scratch."""

from importlib.metadata import PackageNotFoundError, version

from .analytic import (
    InstantaneousFrequency,
    analytic_signal,
    hilbert,
    instantaneous_frequency,
)
from ._kernels import backend
from .decomposition import EMDResult, emd, find_extrema
from .ensemble import EnsembleResult, ceemdan, eemd
from .methods import decompose
from .options import EMDOptions
from .spectrum import HilbertSpectrum, hilbert_spectrum, marginal_spectrum
from .spline import natural_cubic_spline
from .tracking import FOLLOW_RULES, RepeatResult, phase_rate, postprocess, repeat_ceemd

try:
    __version__ = version("hht")
except PackageNotFoundError:  # running from a source tree that is not installed
    __version__ = "0+unknown"

__all__ = [
    "__version__",
    "EnsembleResult",
    "ceemdan",
    "eemd",
    "EMDOptions",
    "EMDResult",
    "HilbertSpectrum",
    "InstantaneousFrequency",
    "analytic_signal",
    "backend",
    "decompose",
    "emd",
    "find_extrema",
    "hilbert",
    "hilbert_spectrum",
    "instantaneous_frequency",
    "marginal_spectrum",
    "natural_cubic_spline",
    "FOLLOW_RULES",
    "phase_rate",
    "postprocess",
    "repeat_ceemd",
    "RepeatResult",
]
