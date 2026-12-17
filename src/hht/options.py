"""The sifting options of EMD, as one validated value.

``emd`` takes these as keyword arguments, ``eemd`` and ``ceemdan`` as the
``emd_options`` mapping. All three build an :class:`EMDOptions`, so the
defaults, the allowed values and the error messages live here and nowhere else.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Literal

DEFAULT_SD_THRESHOLD = 0.05
DEFAULT_MAX_SIFTS = 100

Stopping = Literal["sd", "rilling"]
Boundary = Literal["mirror", "none"]
Interpolation = Literal["cubic", "linear"]


@dataclass(frozen=True)
class EMDOptions:
    """How one IMF is sifted (see :func:`hht.emd` for the meaning of each field).

    ``sd_threshold`` and ``max_sifts`` are not fields: the ensemble methods
    manage them themselves, so they stay separate arguments.
    """

    stopping: Stopping = "sd"
    theta1: float = 0.05
    theta2: float = 0.5
    alpha: float = 0.05
    boundary: Boundary = "mirror"
    interpolation: Interpolation = "cubic"

    def __post_init__(self) -> None:
        if self.stopping not in ("sd", "rilling"):
            raise ValueError("stopping must be 'sd' or 'rilling'")
        if self.boundary not in ("mirror", "none"):
            raise ValueError("boundary must be 'mirror' or 'none'")
        if self.interpolation not in ("cubic", "linear"):
            raise ValueError("interpolation must be 'cubic' or 'linear'")
        if self.stopping == "rilling":  # the thresholds are unused otherwise
            if not (self.theta1 > 0.0 and self.theta2 > 0.0):
                raise ValueError("theta1 and theta2 must be positive")
            if not (0.0 <= self.alpha <= 1.0):
                raise ValueError("alpha must be in [0, 1]")

    @classmethod
    def coerce(cls, value: EMDOptions | Mapping | None) -> EMDOptions:
        """Turn None, a mapping of option names, or an instance into an instance."""
        if value is None:
            return cls()
        if isinstance(value, cls):
            return value
        if not isinstance(value, Mapping):
            raise TypeError(f"emd_options must be a mapping or EMDOptions, not {type(value).__name__}")
        names = [f.name for f in dataclasses.fields(cls)]
        unknown = sorted(set(value) - set(names))
        if unknown:
            raise ValueError(f"unknown emd_options {unknown}; allowed: {names}")
        return cls(**value)
