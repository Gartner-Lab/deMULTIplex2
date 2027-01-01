"""Fit and score one tag at a time, preserving the order of all random draws."""

import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.special import betainc, betaincc, betaln, ndtri

from ._nb import FitError, fit_nb


class FitWarning(UserWarning):
    """A tag failed to fit or reverted to a previous iteration."""


@dataclass(frozen=True)
class Options:
    max_iter: int
    converge_threshold: float
    prob_cut: float
    min_cell_fit: int
    max_cell_fit: float
    min_quantile_fit: float
    max_quantile_fit: float
    residual_type: str

    def fit_rows(self, totals):
        low, high = np.quantile(totals, [self.min_quantile_fit, self.max_quantile_fit])
        return np.flatnonzero((totals >= low) & (totals <= high))


@dataclass
class TagFit:
    frame: pd.DataFrame
    negative: np.ndarray
    positive: np.ndarray
    iterations: int
    change: float
    status: str


def _predict(coef, log_total):
    # R drops a non-estimable slope for a rank-deficient design.
    slope = 0.0 if np.isnan(coef[1]) else coef[1]
    with np.errstate(over="ignore"):
        return np.maximum(np.exp(coef[0] + slope * log_total), np.finfo(float).eps)


def _mass(y, mu, size):
    # Beta-function form of the NB mass avoids cancellation at large size.
    return np.exp(
        -betaln(y + 1, size)
        - np.log(y + size)
        - size * np.log1p(mu / size)
        - y * np.log1p(size / mu)
    )


def _cdf(size, shape, p):
    # Form the complement in two half-unit steps, as in the R beta CDF.
    # One ulp in the upper tail can change whether a draw is consumed.
    cdf = betainc(size, shape, p)
    upper = cdf > 0.5
    cdf[upper] = (0.5 - betaincc(size, shape[upper], p[upper])) + 0.5
    return cdf


def _rqr(y, mu, size, rng):
    p = size / (size + mu)
    lo = _cdf(size, np.maximum(y, 1), p)
    lo[y == 0] = 0.0
    hi = _cdf(size, y + 1, p)
    # R runif returns a point interval without advancing the generator.
    moving = hi > lo
    u = lo.copy()
    u[moving] += (hi[moving] - lo[moving]) * rng.uniform(int(moving.sum()))
    u[hi < lo] = np.nan
    return ndtri(u)


def _groups(member, rows, opt, rng):
    n = np.count_nonzero(member)
    if min(n, member.size - n) < opt.min_cell_fit:
        label = "positive" if n < opt.min_cell_fit else "negative"
        raise FitError(f"fewer than {opt.min_cell_fit} {label} cells")
    subset = member[rows]
    groups = [rows[~subset], rows[subset]]
    for i, group in enumerate(groups):
        if len(group) > opt.max_cell_fit:
            groups[i] = group[rng.sample_indices(len(group), int(opt.max_cell_fit))]
    if any(len(group) == 0 for group in groups):
        raise FitError("empty fitting group after quantile filtering")
    return groups


def fit_tag(tag, cells, y, cosine, totals, rows, cutoff, opt, rng):
    diff = totals - y
    log_total = np.log(totals)
    member = cosine > cutoff
    prior0, prior1 = np.mean(~member), np.mean(member)
    previous = 0.0
    change = np.nan
    completed = 0
    status = "max_iter"

    for iteration in range(1, opt.max_iter + 1):
        context = f"Tag {tag}, iteration {iteration}"
        try:
            i0, i1 = _groups(member, rows, opt, rng)
            neg = fit_nb(y[i0], log_total[i0])
            pos = fit_nb(diff[i1], log_total[i1])
        except FitError as error:
            status = "fallback" if completed else "failed"
            action = (
                "Using the last successful fit."
                if completed
                else "No fit available. Returning zero positive probabilities."
            )
            warnings.warn(f"{context} failed ({error}). {action}", FitWarning, stacklevel=3)
            break

        pred0, pred1 = _predict(neg, log_total), _predict(pos, log_total)
        if not np.all(np.isfinite(pred0)) or not np.all(np.isfinite(pred1)):
            raise FitError(f"{context} produced non-finite predictions.")
        # These are the two asymmetric likelihood adjustments in the R E-step.
        prob0 = _mass(y, pred0, neg[2])
        prob0[y < pred0] = 1.0
        prob1 = _mass(np.maximum(diff, np.ceil(pred1)), pred1, pos[2])
        c0, c1 = prior0 * prob0, prior1 * prob1
        mixture = c0 + c1
        with np.errstate(divide="ignore", invalid="ignore"):
            score = np.sum(np.log(mixture))
        if not np.isfinite(score):
            if not completed or np.isnan(score):
                raise FitError(f"{context} produced a non-finite mixture likelihood.")
            warnings.warn(
                f"{context} returned a non-finite likelihood. "
                "Returning zero positive probabilities.",
                FitWarning,
                stacklevel=3,
            )
            completed, status = 0, "failed"
            break

        post0, post1 = c0 / mixture, c1 / mixture
        fit0, fit1 = neg, pos
        completed = iteration
        change = abs(score - previous)
        if change < opt.converge_threshold:
            status = "converged"
            break
        previous = score
        # The fitting split stays fixed at 0.5, independently of the call cutoff.
        member = post1 > 0.5
        prior0, prior1 = post0.mean(), post1.mean()

    if completed:
        pearson = (y - pred0) / np.sqrt(pred0 + pred0**2 / fit0[2])
        # Both draws are required even in Pearson mode, before the next tag.
        rqr = _rqr(y, pred0, fit0[2], rng)
        rqr_p = _rqr(diff, pred1, fit1[2], rng)
    else:
        fit0 = fit1 = np.full(3, np.nan)
        prob0 = post0 = 1.0
        prob1 = post1 = 0.0
        pred0 = pred1 = pearson = rqr = rqr_p = change = np.nan
    frame = pd.DataFrame(
        {
            "bc.umi": y,
            "cos.umi": cosine,
            "tt.umi": totals,
            "pred0": pred0,
            "prob0": prob0,
            "pred1": pred1,
            "prob1": prob1,
            "post0": post0,
            "post1": post1,
            "pearson_residual": pearson,
            "rqr": rqr,
            "diff": diff,
            "rqr_p": rqr_p,
        },
        index=cells,
    )
    return TagFit(frame, fit0, fit1, completed, change, status)
