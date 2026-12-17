"""One entry point for the four decomposition methods."""

from __future__ import annotations

from .decomposition import EMDResult, emd
from .ensemble import EnsembleResult, ceemdan, eemd

METHODS = ("emd", "eemd", "ceemd", "ceemdan")


def decompose(x, t=None, *, method: str = "emd", **options) -> EMDResult | EnsembleResult:
    """Decompose x with the chosen method.

    A thin dispatcher: it calls the function of that name and returns its
    result unchanged, so the result type depends on the method.

    Parameters
    ----------
    x, t : the signal and its sample times, as in :func:`hht.emd`.
    method : "emd" (default, returns EMDResult), "eemd", "ceemd" (eemd with
        complementary noise) or "ceemdan" (the last three return EnsembleResult).
    **options : keyword arguments of that method (see :func:`hht.emd`,
        :func:`hht.eemd`, :func:`hht.ceemdan`). One the method does not take
        (for example n_ensemble with "emd") raises TypeError, as calling the
        method directly would.
    """
    if method == "emd":
        return emd(x, t, **options)
    if method == "eemd":
        return eemd(x, t, **options)
    if method == "ceemd":
        if "complementary" in options:
            raise ValueError("method 'ceemd' already means complementary=True; do not pass it")
        return eemd(x, t, complementary=True, **options)
    if method == "ceemdan":
        return ceemdan(x, t, **options)
    raise ValueError(f"unknown method {method!r}; choose one of {list(METHODS)}")
