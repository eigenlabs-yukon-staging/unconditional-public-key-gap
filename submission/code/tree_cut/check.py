"""Verifies the cut probability and bias bounds for the local rule (Section 10).

Usage: python3 -B check.py ./sums [rounds]

Only integers and exact Fractions are used. A real number is enclosed in a pair
(lower bound, upper bound). The grid sums are evaluated sequentially by the C
program sums (one process at a time, ~32 MB static arrays, ~46 MB peak RSS).
"""
import subprocess
import sys
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import ceil, floor, isqrt

from rule import LABELS, M, MESSAGES, is_plus, psi

DELTA = Fraction(1, 24)
TAU = Fraction(1, 16)
SIGMA = Fraction(1, 12)
# Exact rational thresholds t_1 < t_2 < ... < t_6 (symmetric around 0):
THRESHOLDS = (
    Fraction(3, 4),       # 0.75
    Fraction(59, 50),     # 1.18
    Fraction(77, 50),     # 1.54
    Fraction(187, 100),   # 1.87
    Fraction(217, 100),   # 2.17
    Fraction(49, 20),     # 2.45
)
SHIFT = Fraction(664, 100000)  # 0.00664, centered so Pr[col(u)=1] ~= 0.500000
KAPPA = 1 - Fraction(6, 10**8)
ROUNDS = 700
# After adding the truncation error < 2^-28 < 10^-8 for k < 262400:
#   cut probability <= 0.0796814 + 2^-28 < 0.0796815 = nu
#   |Pr[col(u)=1] - 1/2| <= 0.0000438 + 2^-28 < 0.0000440 => |mu| <= 0.0000880
TRUNC_ERR = Fraction(1, 2**28)
CLAIMED_CUT = Fraction(7968150, 10**8)
CLAIMED_BIAS = Fraction(4400, 10**8)
MAX_X = 120  # as in tables.h
BAND = 17
ONE = 2**100


def series(first_term, ratio):
    """Encloses a series whose k-th term is ratio(k) = (numerator, denominator) times
    the previous one. The ratios must be non-negative and non-increasing."""
    low_term, high_term = floor(first_term * ONE), ceil(first_term * ONE)
    low = high = k = 0
    while True:
        low += low_term
        high += high_term
        k += 1
        numerator, denominator = ratio(k)
        low_term = low_term * numerator // denominator
        high_term = -(-high_term * numerator // denominator)
        if high_term <= 2 and 2 * numerator <= denominator:
            return Fraction(low, ONE), Fraction(high + 2 * high_term, ONE)


def exp_minus(x):
    numerator, denominator = x.numerator, x.denominator
    low, high = series(1, lambda k: (numerator, denominator * k))
    return 1 / high, 1 / low


def square_root(x):
    low = isqrt(floor(x * ONE**2))
    return Fraction(low, ONE), Fraction(low + 1, ONE)


def arctan_of_inverse(n):
    low = sum(Fraction((-1)**k, (2 * k + 1) * n**(2 * k + 1)) for k in range(20))
    return low, low + Fraction(1, 41 * n**41)


PI = tuple(16 * arctan_of_inverse(5)[i] - 4 * arctan_of_inverse(239)[1 - i] for i in (0, 1))
PHI_AT_ZERO = tuple(square_root(1 / (2 * PI[1 - i]))[i] for i in (0, 1))
BETA = square_root((1 - TAU**2) / 2)


def phi(x):
    """The standard Gaussian density."""
    low, high = exp_minus(x * x / 2)
    return low * PHI_AT_ZERO[0], high * PHI_AT_ZERO[1]


@lru_cache(None)
def cdf(x):
    """Phi(x) = 1/2 + phi(x) (x + x^3/3 + x^5/(3 * 5) + ...)."""
    if x < 0:
        low, high = cdf(-x)
        return 1 - high, 1 - low
    if x > 8:
        return cdf(Fraction(8))[0], 1
    square = x * x
    sums = series(x, lambda k: (square.numerator, square.denominator * (2 * k + 1)))
    return tuple(Fraction(1, 2) + s * f for s, f in zip(sums, phi(x)))


def density_table():
    return [floor(DELTA * phi(x * DELTA)[0] * 2**34) for x in range(-MAX_X, MAX_X + 1)]


def label_table(eta):
    assert len(THRESHOLDS) == M - 1
    assert all(0 < THRESHOLDS[i] for i in range(M - 1))
    assert all(THRESHOLDS[i] < THRESHOLDS[i + 1] for i in range(M - 2))
    ends = tuple(-t for t in reversed(THRESHOLDS)) + (Fraction(0),) + THRESHOLDS
    shifted = [end - eta * SHIFT for end in ends]
    nlab = len(LABELS)
    table = []
    for s in range(-3 * MAX_X, 3 * MAX_X + 1):
        below = [cdf((end - s * DELTA) / SIGMA) for end in shifted]
        below = [(0, 0)] + below + [(1, 1)]
        table += [max(0, floor((below[i + 1][0] - below[i][1]) * 2**63)) for i in range(nlab)]
    return table


@lru_cache(None)
def noise_table():
    table = []
    factor = KAPPA**2 * DELTA / TAU * 2**63
    for z in range(-2 * MAX_X, 2 * MAX_X + 1):
        first = round(BETA[0] * z) - BAND // 2
        table.append(first)
        for x in range(first, first + BAND):
            distance = max(abs(x - beta * z) for beta in BETA) * DELTA / TAU
            table.append(floor(factor * phi(distance)[0]))
    return table


def run(command, eta, numbers):
    """Runs the C program sums sequentially, and returns its edge-pair sums times KAPPA^2."""
    numbers = [MAX_X, BAND, M] + label_table(eta) + noise_table() + numbers
    assert all(type(n) is int and abs(n) < 2**63 for n in numbers)
    output = subprocess.run(command, input=' '.join(map(str, numbers)),
                            stdout=subprocess.PIPE, text=True, check=True).stdout.split()
    return [KAPPA**2 * Fraction(int(value), 2**62) for value in output]


def lower_bounds(eta, command, rounds):
    """Lower bounds for Pr[col_eta(u) = 1] and Pr[col_eta(u) = col_eta(v) = 1], to seven places."""
    triples = list(product(LABELS, MESSAGES, MESSAGES))
    type_of = {triple: (psi(*triple), tuple(c for c in MESSAGES if is_plus(eta, *triple, c)))
               for triple in triples}
    assert all(type_of[l, a, b] == type_of[l, b, a] for l, a, b in triples)
    types = sorted(set(type_of.values()))

    numbers = [rounds]
    numbers += [len(MESSAGES)] + [psi(*triple) + M for triple in triples]
    numbers += [len(types)] + [types.index(type_of[triple]) for triple in triples]
    output = run(command, eta, numbers + density_table())
    assert len(output) == len(types)**2

    one = both = 0
    for ((from_u, plus_u), (from_v, plus_v)), mass in zip(product(types, types), output):
        if from_v in plus_u:
            one += mass
            if from_u in plus_v:
                both += mass
    return [Fraction(floor(bound * 10**7), 10**7) for bound in (one, both)]


def decimal(x):
    return '%d.%07d' % divmod(int(x * 10**7), 10**7)


def main():
    sums = sys.argv[1]
    rounds = int(sys.argv[2]) if len(sys.argv) > 2 else ROUNDS
    assert 1 <= rounds <= ROUNDS

    # Verify symmetry, monotonicity, and oddness of psi and is_plus explicitly:
    for l in LABELS:
        for a in MESSAGES:
            for b in MESSAGES:
                assert psi(l, a, b) == psi(l, b, a)
                assert psi(-l, -a, -b) == -psi(l, a, b)
                if a < M:
                    assert psi(l, a, b) <= psi(l, a + 1, b)
                for c in MESSAGES:
                    assert is_plus(1, -l, -a, -b, -c) == (not is_plus(-1, l, a, b, c))
                    assert is_plus(1, l, a, b, c) == is_plus(1, l, b, a, c) == is_plus(1, l, a, c, b)
                    if c < M:
                        assert is_plus(1, l, a, b, c) <= is_plus(1, l, a, b, c + 1)
                        assert is_plus(-1, l, a, b, c) <= is_plus(-1, l, a, b, c + 1)

    # An integral is at least KAPPA times its sum over the grid.
    inverse_variance = (2 - TAU**2) / TAU**2 + 1 / SIGMA**2
    theta = exp_minus(2 * PI[0]**2 / (inverse_variance * DELTA**2))[1]
    assert KAPPA * (1 + 2 * theta / (1 - theta)) <= 1

    cut, bias = 1, 0
    for eta in (1, -1):
        one, both = lower_bounds(eta, [sums], rounds)
        print('eta = %+d: Pr[col(u) = 1] >= %s, Pr[col(u) = col(v) = 1] >= %s'
              % (eta, decimal(one), decimal(both)), flush=True)
        cut -= both
        bias = max(bias, Fraction(1, 2) - one)
    print('cut probability <= %s, bias <= %s' % (decimal(cut), decimal(bias)))
    good = (cut + TRUNC_ERR) < CLAIMED_CUT and (bias + TRUNC_ERR) < CLAIMED_BIAS
    print('PASS' if good else 'FAIL')
    sys.exit(0 if good else 1)


if __name__ == '__main__':
    main()
