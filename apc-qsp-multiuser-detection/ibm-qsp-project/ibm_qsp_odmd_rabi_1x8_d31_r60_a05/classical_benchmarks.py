"""Exact scalar-AWGN decision-region integrals; unordered multiset error."""
from __future__ import annotations

import math


def gaussian_interval(low, high, mean, sigma):
    """Normal probability with stable tail subtraction."""
    lo, hi = (low - mean) / sigma, (high - mean) / sigma
    root2 = math.sqrt(2.0)
    if lo >= 0:
        return 0.5 * (math.erfc(lo / root2) - math.erfc(hi / root2))
    return 0.5 * (math.erfc(-hi / root2) - math.erfc(-lo / root2))


def optimal_regions(means, prior, variance, use_prior=True):
    """Upper envelope of affine Gaussian log scores in increasing mean order."""
    if variance <= 0 or len(means) != len(prior) or any(p <= 0 for p in prior):
        raise ValueError("Require positive variance/prior and matching arrays.")
    hull, starts = [], []
    for i in sorted(range(len(means)), key=lambda i: means[i]):
        crossing = -math.inf
        while hull:
            j = hull[-1]
            delta = means[i] - means[j]
            if delta <= 0:
                raise ValueError("Means must be distinct.")
            crossing = 0.5 * (means[i] + means[j])
            if use_prior:
                crossing -= variance * (math.log(prior[i]) - math.log(prior[j])) / delta
            if crossing > starts[-1]:
                break
            hull.pop()
            starts.pop()
        if not hull:
            crossing = -math.inf
        hull.append(i)
        starts.append(crossing)
    return [(i, starts[t], starts[t + 1] if t + 1 < len(starts) else math.inf)
            for t, i in enumerate(hull)]


def region_error(regions, means, prior, variance):
    sigma = math.sqrt(variance)
    correct = sum(prior[i] * gaussian_interval(lo, hi, means[i], sigma)
                  for i, lo, hi in regions)
    return max(0.0, min(1.0, 1.0 - correct))


def sic_regions(symbols, candidates, k_users):
    """Greedy nearest-symbol SIC, then sort decisions into an unordered multiset."""
    ordered = sorted(enumerate(symbols), key=lambda item: item[1])
    bounds = [-math.inf] + [0.5 * (ordered[j][1] + ordered[j + 1][1])
                           for j in range(len(ordered) - 1)] + [math.inf]
    states = [(-math.inf, math.inf, 0.0, ())]
    for _ in range(k_users):
        children = []
        for low, high, removed, prefix in states:
            for j, (index, symbol) in enumerate(ordered):
                lo, hi = max(low, removed + bounds[j]), min(high, removed + bounds[j + 1])
                if hi > lo:
                    children.append((lo, hi, removed + symbol, prefix + (index,)))
        states = children
    lookup = {tuple(candidate): i for i, candidate in enumerate(candidates)}
    return [(lookup[tuple(sorted(prefix))], lo, hi) for lo, hi, _, prefix in states]


def classical_errors(means, prior, variance, sic):
    return {
        "Classical MAP": region_error(optimal_regions(means, prior, variance), means, prior, variance),
        "Classical JMLD": region_error(optimal_regions(means, prior, variance, False), means, prior, variance),
        "Classical SIC": region_error(sic, means, prior, variance),
    }
