"""Numerical fixtures calculated with R 4.4.2, MASS 7.3-61, default glm.nb.

Each expected vector is c(unname(coef(fit)), fit$theta) for the corresponding
fit <- MASS::glm.nb(response ~ log(total), link = log). No R runtime is needed.
"""

import numpy as np
import pytest

from demultiplex2._nb import FitError, fit_nb

TOTAL = np.array(
    [
        10,
        12,
        15,
        20,
        24,
        31,
        35,
        42,
        50,
        66,
        77,
        85,
        94,
        110,
        114,
        160,
        220,
        260,
        310,
        400,
    ]
)
COUNT = np.array([0, 1, 0, 8, 2, 5, 3, 4, 12, 18, 6, 3, 11, 1, 4, 23, 39, 13, 88, 44])
SPARSE = np.array([0, 2, 0, 0, 0, 0, 7, 0, 0, 0, 0, 4, 0, 0, 0, 0, 1, 0, 0, 23])


@pytest.mark.parametrize(
    "response,expected",
    [
        (COUNT, [-2.2867432719961895, 1.0485900027681683, 2.0248407809731104]),
        (TOTAL - COUNT, [-0.06607116570173245, 0.9851300125088718, 327.71128959573593]),
        (SPARSE, [-2.3085189107017414, 0.6257847168283042, 0.11892658398296409]),
    ],
    ids=["negative-component", "positive-component", "sparse-counts"],
)
def test_matches_mass(response, expected):
    actual = fit_nb(response, np.log(TOTAL))
    assert actual.dtype == np.float64
    np.testing.assert_allclose(actual, expected, rtol=1e-8, atol=1e-10)


def test_constant_total_omits_unidentifiable_slope():
    actual = fit_nb(COUNT, np.full(COUNT.shape, np.log(400.0)))
    np.testing.assert_allclose(
        actual, [2.656756906714659, np.nan, 0.622520163240468], rtol=1e-10, equal_nan=True
    )


def test_finite_fit_retained_at_dispersion_limit():
    # Nearly Poisson fits have flat likelihoods and numerically sensitive sizes.
    with pytest.warns(RuntimeWarning, match="Dispersion iteration limit reached"):
        actual = fit_nb(np.tile([1, 2], 10), np.log(TOTAL))
    np.testing.assert_allclose(actual[:2], [0.27143712765993083, 0.03214515958496934], rtol=1e-6)
    assert actual[2] == pytest.approx(160568.175171633, rel=1e-3)


@pytest.mark.parametrize(
    "y,log_total",
    [
        ([], []),
        ([0, 0, 0], [1.0, 2.0, 3.0]),
        ([1, -1], [2.0, 3.0]),
        ([1, 3], [np.inf, 3.0]),
        ([2, np.nan], [1.0, 3.0]),
        ([2, 1], [3.0]),
        ([[1, 2]], [[3.0, 4.0]]),
    ],
)
def test_unusable_inputs_raise_fit_error(y, log_total):
    with pytest.raises(FitError):
        fit_nb(y, log_total)
