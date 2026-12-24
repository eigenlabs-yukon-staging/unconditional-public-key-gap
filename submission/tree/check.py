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
M = 7
LABELS = list(range(-M, 0)) + list(range(1, M+1))
MESSAGES = range(-M, M+1)
DELTA = Fraction(1, 60)
TAU = Fraction("1/17")
SIGMA = Fraction("47/1000")
THRESHOLDS = tuple(Fraction(i,1030) for i in (874, 1380, 1763, 1784, 1804, 2659))
SHIFT = Fraction(".00529510")
KAPPA = 1 - Fraction("1/100000000")
ROUNDS = 500
MAX_X = 600
BAND = 59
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


A2 = (1 - TAU**2)/2
S2 = 3 * (1 - A2)**2/(1 + A2)
S = square_root(S2)

@lru_cache(None)
def exp_digit(i, digit):
    x = Fraction(digit * 256**i, 2**40)
    lo, hi = exp_minus(x)
    return floor(lo*ONE), ceil(hi*ONE)

@lru_cache(None)
def density_table(upper=False):
    # Bound delta phi_s(x−a y) by decomposing its exponent into base-256 digits.
    result = []
    A = floor(BETA[0]*ONE)
    unit = (2**40 * DELTA**2)/(2*S2*ONE**2)
    u, v = unit.numerator, unit.denominator
    fac = DELTA * PHI_AT_ZERO[int(upper)] * 2**35 / S[int(not upper)]
    num, den = fac.numerator, fac.denominator*ONE**6
    for x in range(-MAX_X,MAX_X+1):
        for y in range(-MAX_X,MAX_X+1):
            d = abs(x*ONE - A*y)
            if upper:
                q = (max(0,d-abs(y))**2*u)//v
            else:
                q = ((d+abs(y))**2*u+v-1)//v
            if q >= 32 * 2**40:
                result.append(int(upper))
                continue
            p = num
            for i in range(6):
                p *= exp_digit(i,q%256)[int(upper)]
                q //= 256
            result.append((p+den-1)//den if upper else p//den)
    return result


def endpoints(eta):
    return [v - eta * SHIFT for v in ([-x for x in reversed(THRESHOLDS)] + [0] + list(THRESHOLDS))]


def label_table(eta):
    table = []
    for s in range(-MAX_X, MAX_X + 1):
        below = [cdf((end - s * DELTA) / SIGMA) for end in endpoints(eta)]
        below = [(0, 0)] + below + [(1, 1)]
        table += [min(2**63-1, max(0, floor((below[i + 1][0] - below[i][1]) * 2**63))) for i in range(len(LABELS))]
    return table


@lru_cache(None)
def noise_table():
    table = []
    factor = KAPPA**2 * DELTA / (TAU*S[1]) * 2**63
    for x in range(-MAX_X, MAX_X + 1):
        first = round((1+2*A2) * x / BETA[0]) - BAND // 2
        table.append(first+3*MAX_X)
        for z in range(first, first+BAND):
            distance = max(abs((1+2*A2)*x - beta*z) for beta in BETA) * DELTA / (TAU*S[0])
            table.append(floor(factor * phi(distance)[0]))
    return table

def run(command, eta, numbers):
    """Runs a C program, and returns its sums for an edge multiplied by KAPPA^2."""
    numbers = [MAX_X, BAND] + label_table(eta) + noise_table() + numbers
    assert all(type(n) is int and abs(n) < 2**63 for n in numbers)
    output = subprocess.run(command, input=' '.join(map(str, numbers)),
                            stdout=subprocess.PIPE, text=True, check=True).stdout.split()
    return [(1-A2) * KAPPA**2 * Fraction(int(value), 2**62) for value in output]


def lower_bounds(eta, command, rounds):
    """Lower bounds for Pr[col(u) = 1] and Pr[col(u) = col(v) = 1], to seven places."""
    triples = list(product(LABELS, MESSAGES, MESSAGES))
    # In the last round the type of (l, a, b) consists of the outgoing message and
    # the list of incoming messages for which the color is +1.
    type_of = {triple: (psi(*triple), tuple(c for c in MESSAGES if is_plus(eta, *triple, c)))
               for triple in triples}
    assert all(type_of[l, a, b] == type_of[l, b, a] for l, a, b in triples)
    types = sorted(set(type_of.values()))

    numbers = [rounds + 1, rounds - 10, 0] if eta==1 else [rounds + 1, rounds + 1, 2*M]
    numbers += [len(MESSAGES)] + [psi(*triple) + M for triple in triples]
    numbers += [len(types)] + [types.index(type_of[triple]) for triple in triples]
    output = run(command, eta, numbers + density_table())
    assert len(output) == 2*len(types)**2
    size = len(types)**2

    one = both = 0
    for ((from_u, plus_u), (from_v, plus_v)), mass_single, mass_joint in zip(product(types, types), output[:size], output[size:], strict=True):
        if from_v in plus_u:
            one += mass_single
            if from_u in plus_v:
                both += mass_joint
    return [Fraction(floor(bound * 10**7), 10**7) for bound in (one, both)]


def decimal(x):
    return '%d.%07d' % divmod(int(x * 10**7), 10**7)


def check_stars_and_pairs(command):
    from patterns import free_stars_and_pairs
    instructions, claims = free_stars_and_pairs()
    upper_density = density_table(True) + density_table()
    good = True
    for (name, claim), bound in zip(claims, run(command, 1, upper_density + instructions), strict=True):
        print('Pr[free %s] >= %s' % (name, decimal(bound)))
        good &= bound >= claim + Fraction(1, 10**7)
    return good


def main(directory):
    files = {1:directory+"/plus", -1:directory+"/minus"}
    sums = sys.argv[1]
    rounds = ROUNDS
    assert 1 <= rounds and DELTA <= Fraction(1, 60)
    assert max(density_table()) < 2**30


    # An integral is at least KAPPA times its sum over the grid.
    inverse_variance = ((1+2*A2)**2 + 3*A2)/(TAU**2*S2) + 1 / SIGMA**2
    theta = exp_minus(2 * PI[0]**2 / (inverse_variance * DELTA**2))[1]
    assert KAPPA * (1 + 2 * theta / (1 - theta)) <= 1

    cut, bias = 1, 0
    from concurrent.futures import ThreadPoolExecutor
    noise_table()
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = {eta:pool.submit(lower_bounds,eta,[sums,files[eta]],rounds) for eta in (1,-1)}
    for eta in (1,-1):
        one, both = jobs[eta].result()
        print('eta = %+d: Pr[col(u) = 1] >= %s, Pr[col(u) = col(v) = 1] >= %s'
              % (eta, decimal(one), decimal(both)), flush=True)
        cut -= both
        bias = max(bias, Fraction(1, 2) - one)
    print('cut probability <= %s, bias <= %s' % (decimal(cut), decimal(bias)))

    assert cut <= Fraction("0.0795429") and bias <= Fraction("0.0000030")
    assert check_stars_and_pairs([sys.argv[2], files[1], files[-1]])
    print("All probability checks passed.")


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as directory:
        main(directory)
