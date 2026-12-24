"""Extended message calculation based on Anthropic note 000216, Section 7.
See ../cut.md and ../stars.md for the proof and input conventions. Use python3 -B check.py ./sums ./clusters.
"""
import subprocess
import sys, tempfile

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import ceil, floor, isqrt


# Integer labels. Extreme fields pin the color.
M = 6
LABELS = list(range(-M, 0)) + list(range(1, M+1))
MESSAGES = range(-M, M+1)
DELTA = Fraction(1, 35)
TAU = Fraction("3/64")
SIGMA = Fraction("1/16")
THRESHOLDS = tuple(Fraction(i,64) for i in (57, 90, 118, 143, 166))
SHIFTS = (".01684", ".01703", ".01720", ".01736", ".01754", ".01770", ".01786")
SHIFT = Fraction(SHIFTS[0])
KAPPA = 1 - Fraction("1/100000000")
ROUNDS = 350
MAX_X = 193
BAND = 23
ONE = 2**100


def psi(l, a, b):
    if abs(l) == M:
        return l
    return (min(max(l, 0) + max(a, 0) + max(b, 0), M)
            - min(max(-l, 0) + max(-a, 0) + max(-b, 0), M))


def is_plus(eta, label, a, b, c):
    if abs(label) == M:
        return label > 0
    sums = (a + psi(label, b, c), b + psi(label, a, c), c + psi(label, a, b))
    return sum(2 * s > eta for s in sums) >= 2


def series(first_term, ratio):
    """Encloses a series whose k-th term is ratio(k) = (numerator, denominator) times
    the previous one.  The ratios must be non-negative and non-increasing."""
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
    return [floor(DELTA * phi(x * DELTA)[0] * 2**35) for x in range(-MAX_X, MAX_X + 1)]


def endpoints(eta):
    return [v - eta * SHIFT for v in ([-x for x in reversed(THRESHOLDS)] + [0] + list(THRESHOLDS))]


def label_table(eta):
    table = []
    for s in range(-3 * MAX_X, 3 * MAX_X + 1):
        below = [cdf((end - s * DELTA) / SIGMA) for end in endpoints(eta)]
        below = [(0, 0)] + below + [(1, 1)]
        table += [max(0, floor((below[i + 1][0] - below[i][1]) * 2**63)) for i in range(len(LABELS))]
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
    """Runs a C program, and returns its sums for an edge multiplied by KAPPA^2."""
    numbers = [MAX_X, BAND] + label_table(eta) + noise_table() + numbers
    assert all(type(n) is int and abs(n) < 2**63 for n in numbers)
    output = subprocess.run(command, input=' '.join(map(str, numbers)),
                            stdout=subprocess.PIPE, text=True, check=True).stdout.split()
    return [KAPPA**2 * Fraction(int(value), 2**62) for value in output]


def lower_bounds(eta, command, rounds):
    """Lower bounds for Pr[col(u) = 1] and Pr[col(u) = col(v) = 1], to seven places."""
    triples = list(product(LABELS, MESSAGES, MESSAGES))
    # In the last round the type of (l, a, b) consists of the outgoing message and
    # the list of incoming messages for which the color is +1.
    type_of = {triple: (psi(*triple), tuple(c for c in MESSAGES if is_plus(eta, *triple, c)))
               for triple in triples}
    assert all(type_of[l, a, b] == type_of[l, b, a] for l, a, b in triples)
    types = sorted(set(type_of.values()))

    numbers = [rounds, rounds - 10]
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


def check_stars_and_pairs(command):
    from patterns import free_stars_and_pairs
    instructions, claims = free_stars_and_pairs()
    upper_density = [ceil(DELTA * phi(x * DELTA)[1] * 2**35) for x in range(-MAX_X, MAX_X + 1)]
    good = True
    for (name, claim), bound in zip(claims, run(command, 1, upper_density + instructions), strict=True):
        print('Pr[free %s] >= %s' % (name, decimal(bound)))
        good &= bound >= claim + Fraction(1, 10**7)
    return good


def certify(shift):
    import io
    from contextlib import redirect_stdout
    global SHIFT
    SHIFT = Fraction(shift)
    captured = io.StringIO()
    with tempfile.TemporaryDirectory() as directory, redirect_stdout(captured):
        files = {1:directory+"/plus", -1:directory+"/minus"}
        print("Field shift",shift)
        cut = 1
        marginal = {}
        for eta in (1,-1):
            one,both = lower_bounds(eta,[sys.argv[1],files[eta]],ROUNDS)
            print('eta = %+d: Pr[col(u) = 1] >= %s, Pr[col(u) = col(v) = 1] >= %s'
                  % (eta, decimal(one), decimal(both)))
            cut -= both
            marginal[eta]=one
        print('cut probability <= %s' % decimal(cut))
        assert cut <= Fraction(".0797545")
        assert check_stars_and_pairs([sys.argv[2],files[1],files[-1]])
    return captured.getvalue(),marginal[1],1-marginal[-1]


def main():
    from concurrent.futures import ProcessPoolExecutor
    assert DELTA <= Fraction(1,32) and max(density_table()) < 2**30
    inverse_variance = (2 - TAU**2) / TAU**2 + 1 / SIGMA**2
    theta = exp_minus(2 * PI[0]**2 / (inverse_variance * DELTA**2))[1]
    assert KAPPA * (1 + 2 * theta / (1 - theta)) <= 1

    delta = Fraction(".000480")
    epsilon = Fraction(".000125")
    right = Fraction(1,2)-2*delta
    with ProcessPoolExecutor(max_workers=4) as pool:
        for shift,(report,lo,hi) in zip(SHIFTS,pool.map(certify,SHIFTS),strict=True):
            print(report,end='',flush=True)
            assert lo<=hi and hi-epsilon<=right
            right=max(right,lo+epsilon)
            if shift==".01754":
                assert Fraction(".4999956")<=lo<=hi<=Fraction(".5000044")
    assert right>=Fraction(1,2)+delta*Fraction("1.00002")
    print("All seven shifts and interval coverage passed.")


if __name__ == '__main__':
    main()
