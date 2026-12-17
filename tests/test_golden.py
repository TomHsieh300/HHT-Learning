"""The public API must keep returning exactly what it returned when pinned.

Set HHT_GOLDEN_EXACT=1 to demand bit-for-bit equality (same machine and NumPy
as the one that wrote the file); the default tolerance only absorbs
FFT/BLAS differences between platforms.
"""

import os

import numpy as np
import pytest

from golden_cases import GOLDEN, cases

EXACT = os.environ.get("HHT_GOLDEN_EXACT") == "1"
PINNED = np.load(GOLDEN)
CURRENT = cases()


def test_same_set_of_cases():
    assert sorted(CURRENT) == sorted(PINNED.files)


@pytest.mark.parametrize("name", sorted(PINNED.files))
def test_output_is_unchanged(name):
    want, got = PINNED[name], CURRENT[name]
    assert got.shape == want.shape
    if EXACT:
        assert np.array_equal(got, want)
    else:
        np.testing.assert_allclose(got, want, rtol=1e-10, atol=1e-12)
