"""Exact dyadic lower distributions for the probe code."""
from fractions import Fraction
from functools import lru_cache
from collections import defaultdict

PREC = 170
ONE = 1 << PREC
BITS = 3


def grid(x):
    """Downward round x/ONE to at most BITS+1 significant bits."""
    shift = max(0, x.bit_length() - BITS - 1)
    return (x >> shift) << shift


def lower(masses, den):
    """Trim probability mass down, sending the missing mass to zero."""
    ans = {x:n//den for x,n in masses.items() if x and n >= den}
    ans[0] = ONE-sum(ans.values())
    assert ans[0] >= 0
    return ans


@lru_cache(None)
def child(h):
    """A stochastic lower bound on a height-h subtree's density."""
    if h == 0:
        return {ONE//2:ONE}
    items = list(child(h-1).items())
    out = defaultdict(int)
    for i,(a,m) in enumerate(items):
        for b,n in items[:i+1]:
            w = m*n*(1 if a==b else 2)
            out[grid(a*b//ONE)] += w
            out[grid(a+b-(a*b+ONE-1)//ONE)] += w
    return lower(out, 2*ONE)


def difference(h):
    """Lower distribution for the probability of two different outputs."""
    needed = ONE
    out = defaultdict(int)
    for x,m in sorted(child(h).items()):
        t = min(2*m,needed)
        assert x <= ONE//2
        out[grid(2*x*(ONE-x)//ONE)] += t
        needed -= t
        if not needed:
            break
    assert not needed
    return dict(out)


def product(first, second):
    out = defaultdict(int)
    for x,m in first.items():
        for y,n in second.items():
            out[grid(x*y//ONE)] += m*n
    return lower(out,ONE)


def failures(dist, trials_bits):
    # Probability mass denominator ONE. Cantelli upper bound, rounded up.
    total = 0
    for x,m in dist.items():
        den = ONE-x+(x<<trials_bits)
        total += (m*(ONE-x)+den-1)//den
    return total


def loss(depth,trial_sizes):
    reach = {ONE:ONE}
    miss = [0]*len(trial_sizes)
    for h in reversed(range(depth)):
        reach = product(reach,child(h))
        successful = product(reach,difference(h))
        for i,t in enumerate(trial_sizes):
            miss[i] += (1 << (depth-h))*failures(successful,t)
    return [Fraction(total,ONE*((2<<depth)-2)) for total in miss]
