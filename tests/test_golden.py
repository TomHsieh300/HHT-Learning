"""The public API must keep returning exactly what it returned when pinned.

Set HHT_GOLDEN_EXACT=1 to demand bit-for-bit equality (same machine and NumPy
as the one that wrote the file); the default tolerance only absorbs
FFT/BLAS differences between platforms.

The pinned values were written on Windows. The `emd` and `ensemble` groups include
decompositions that go on until the residue is at rounding level (22 or 25 IMFs of a
256-sample signal, depending on the platform), where a last-bit difference in a
libm function changes how many IMFs come out, so they are compared only where the
values were written; HHT_GOLDEN_ALL=1 compares them anywhere.
"""

import os
import sys

import numpy as np
import pytest

from golden_cases import GOLDEN, GROUPS

EXACT = os.environ.get("HHT_GOLDEN_EXACT") == "1"
ALL = os.environ.get("HHT_GOLDEN_ALL") == "1"
PINNED = np.load(GOLDEN)
PINNED_ON = "win32"
ROUNDING_SENSITIVE = {"emd", "ensemble"}


@pytest.mark.parametrize("group", sorted(GROUPS))
def test_outputs_are_unchanged(group):
    if group in ROUNDING_SENSITIVE and sys.platform != PINNED_ON and not (ALL or EXACT):
        pytest.skip(f"{group}: pinned on {PINNED_ON}, where rounding-level IMFs are reproducible")
    got = dict(GROUPS[group]())
    assert got, group
    for name, arr in got.items():
        want = PINNED[name]
        assert arr.shape == want.shape, name
        if EXACT:
            assert np.array_equal(arr, want), name
        else:
            np.testing.assert_allclose(arr, want, rtol=1e-10, atol=1e-12, err_msg=name)


def test_every_pinned_array_is_checked_by_some_group():
    names = {name for gen in GROUPS.values() for name, _ in gen()}
    assert names == set(PINNED.files)
