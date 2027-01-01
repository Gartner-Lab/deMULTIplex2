"""Log-link negative-binomial regression for the two deMULTIplex2 components.

This two-column, unit-weight implementation uses weighted centering for the
alternating likelihood fit described in MASS::glm.nb and theta.ml (Venables
and Ripley). The dispersion parameter is the NB size, with variance
mu + mu**2 / theta. Near the Poisson limit the dispersion score loses precision
and different math libraries can give different large theta estimates. Finite
estimates at iteration limits are kept with a RuntimeWarning. Standard errors
and their associated warnings are outside the EM fit. An unusable fit raises
FitError for the caller's EM fallback.
"""

import warnings

import numpy as np
from scipy.special import digamma, gammaln, polygamma


class FitError(RuntimeError):
    """The component model could not be estimated."""


_LIMIT = 25
_TOL = 1e-8
_EPS = np.finfo(np.float64).eps
_SIZE_TOL = _EPS**0.25


def _deviance(y, mu, theta):
    # The count-dependent term is zero for y=0, with no log(0) evaluation.
    first = y * np.log(np.maximum(y, 1.0) / mu)
    if theta is None:
        return 2.0 * np.sum(first - (y - mu))
    return 2.0 * np.sum(first - (y + theta) * np.log((y + theta) / (mu + theta)))


def _irls(y, x, start, theta=None):
    """Fisher scoring at fixed size, or Poisson scoring for initialization."""
    eta = np.log(start)
    mu = np.maximum(np.exp(eta), _EPS)
    old_dev = _deviance(y, mu, theta)
    previous = None
    for _ in range(_LIMIT):
        # The inverse-link derivative equals mu. These are the squared
        # least-squares weights and working response for the log link.
        w = mu if theta is None else mu / (1.0 + mu / theta)
        z = eta + (y - mu) / mu
        mass = np.sum(w)
        x_bar = np.sum(w * x) / mass
        z_bar = np.sum(w * z) / mass
        dx = x - x_bar
        sxx = np.sum(w * dx * dx)
        # Match glm.fit's relative column tolerance after removing the intercept.
        aliased = sxx <= (_TOL / 1000.0) ** 2 * np.sum(w * x * x)
        slope = 0.0 if aliased else np.sum(w * dx * (z - z_bar)) / sxx
        beta = np.array([z_bar - slope * x_bar, slope])

        # Back off a diverging step only if a prior valid update exists.
        for _ in range(_LIMIT + 1):
            eta = beta[0] + beta[1] * x
            mu = np.maximum(np.exp(eta), _EPS)
            dev = _deviance(y, mu, theta)
            if np.isfinite(dev) and np.all(np.isfinite(beta)):
                break
            if previous is None:
                raise FitError("Invalid initial GLM update")
            beta = 0.5 * (previous + beta)
        else:
            raise FitError("GLM step halving failed")

        if abs(dev - old_dev) < _TOL * (0.1 + abs(dev)):
            break
        old_dev, previous = dev, beta
    else:
        warnings.warn("GLM iteration limit reached", RuntimeWarning, stacklevel=3)

    if aliased:
        # Prediction omits this coefficient, as for a rank-deficient R fit.
        beta[1] = np.nan
    return beta, mu


def _size(y, mu, distinct, index):
    """Newton updates using the NB score and observed information for size."""
    theta = y.size / np.sum(np.square(y / mu - 1.0))
    for _ in range(_LIMIT - 1):
        theta = abs(theta)
        if not np.isfinite(theta) or theta == 0.0:
            raise FitError("Undefined negative-binomial size")
        # Evaluate the special functions once per distinct count. Retain cell
        # order for the score, including all terms that depend on fitted means.
        points = np.r_[theta, theta + distinct]
        psi = digamma(points)
        tri = polygamma(1, points)
        denom = theta + mu
        score = np.sum(
            (psi[1:] - psi[0])[index] + np.log(theta) + 1.0 - np.log(denom) - (theta + y) / denom
        )
        information = np.sum(
            (tri[0] - tri[1:])[index] - 1.0 / theta + 2.0 / denom - (theta + y) / np.square(denom)
        )
        step = score / information
        theta += step
        if abs(step) <= _SIZE_TOL:
            break
    else:
        warnings.warn("Dispersion iteration limit reached", RuntimeWarning, stacklevel=3)

    if not np.isfinite(theta) or theta <= 0.0:
        raise FitError("No positive finite negative-binomial size")
    return theta


def _log_likelihood(y, mu, theta, log_factorial):
    return np.sum(
        gammaln(y + theta)
        - gammaln(theta)
        - log_factorial
        + theta * np.log(theta)
        + y * np.log(mu)
        - (theta + y) * np.log(theta + mu)
    )


def fit_nb(y: np.ndarray, log_total: np.ndarray) -> np.ndarray:
    """Return [intercept, log-total slope, theta] for a single count response.

    Inputs are one-dimensional arrays in the original fitting order. A redundant
    slope is reported as NaN and is omitted when predicting from the intercept.
    """
    y = np.asarray(y, dtype=np.float64)
    x = np.asarray(log_total, dtype=np.float64)
    if y.ndim != 1 or x.shape != y.shape or not y.size:
        raise FitError("Expected nonempty, equally sized count and log-total vectors")
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y))) or np.any(y < 0):
        raise FitError("Counts must be nonnegative and both arrays must be finite")
    if not np.any(y):
        raise FitError("Cannot estimate dispersion with all-zero counts")

    distinct, index = np.unique(y, return_inverse=True)
    log_factorial = gammaln(y + 1.0)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
        beta, mu = _irls(y, x, y + 0.1)
        rank = 1 if np.isnan(beta[1]) else 2
        scale = np.sqrt(2.0 * max(1, y.size - rank))
        theta = _size(y, mu, distinct, index)
        likelihood = _log_likelihood(y, mu, theta, log_factorial)
        for iteration in range(_LIMIT):
            # Both updates use the preceding mean. In particular, the first
            # size update is identical to the one from the Poisson start.
            beta, new_mu = _irls(y, x, mu, theta)
            new_theta = theta if iteration == 0 else _size(y, mu, distinct, index)
            new_likelihood = _log_likelihood(y, new_mu, new_theta, log_factorial)
            change = abs(new_likelihood - likelihood) / scale + abs(new_theta - theta)
            if not np.isfinite(change):
                raise FitError("Non-finite negative-binomial likelihood")
            mu, theta, likelihood = new_mu, new_theta, new_likelihood
            if change <= _TOL:
                break
        else:
            warnings.warn(
                "GLM and dispersion alternation limit reached", RuntimeWarning, stacklevel=2
            )

    return np.array([beta[0], beta[1], theta])
