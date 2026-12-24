"""Extended message calculation based on Anthropic note 000216, Section 7.
See ../cut.md and ../stars.md for the proof and input conventions. Use python3 -B check.py ./sums ./clusters.
"""
import subprocess
import sys, tempfile
from concurrent.futures import ThreadPoolExecutor

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import ceil, floor, isqrt


# One positive field interval per entry, including the outer one.
from pathlib import Path
M = 10
D = 13
LABELS = list(range(-D, 0)) + list(range(1, D+1))
MESSAGES = range(-M, M+1)
DELTA = Fraction(1, 64)
TAU = Fraction(".027")
SIGMA = Fraction(".047")
SHIFT = Fraction(".00270")
KAPPA = 1 - Fraction("1/40000000000")
ROUNDS = 2310
MAX_X = 379
BAND = 27
ONE = 2**100

pars, maps, tests = Path(__file__).with_name("rule.txt").read_text().splitlines()
t, s, *THRESHOLDS = map(Fraction,pars.split())
assert (t,s)==(TAU,SIGMA) and len(THRESHOLDS)==D-1
assert list(sorted(set(THRESHOLDS)))==THRESHOLDS and min(THRESHOLDS)>0
pmap = list(map(int,maps.split()))
cmap = list(map(int,tests.split()))
assert len(pmap)==len(cmap)==2*D*len(MESSAGES)**2
assert min(pmap)>=0 and max(pmap)<=2*M and min(cmap)>=0 and max(cmap)<=2*M+1

def ix(l,a,b):
    return ((l+D-(l>0))*(2*M+1)+a+M)*(2*M+1)+b+M

def psi(l, a, b):
    return pmap[ix(l,a,b)]-M

def is_plus(eta, label, a, b, c):
    if eta==1:
        return c+M>=cmap[ix(label,a,b)]
    return M-c<cmap[ix(-label,-a,-b)]

def validate():
    for l,a,b in product(LABELS,MESSAGES,MESSAGES):
        m=psi(l,a,b)
        assert m==psi(l,b,a)==-psi(-l,-a,-b)
        if a<M: assert m<=psi(l,a+1,b)
        if abs(l)==D:
            assert m==(M if l>0 else -M)
            assert cmap[ix(l,a,b)]==(0 if l>0 else 2*M+1)
        for c in MESSAGES:
            v=is_plus(1,l,a,b,c)
            assert v==is_plus(1,l,c,a,b)==is_plus(1,l,b,a,c)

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
    return [floor(DELTA * phi(x * DELTA)[0] * 2**38) for x in range(-MAX_X, MAX_X + 1)]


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


def start(l):
    return (1 if l>0 else -1)*min(M,3*abs(l))

def lower_bounds(eta, command, rounds):
    """Lower bounds for Pr[col(u) = 1] and Pr[col(u) = col(v) = 1], to seven places."""
    triples = list(product(LABELS, MESSAGES, MESSAGES))
    # In the last round the type of (l, a, b) consists of the outgoing message and
    # the list of incoming messages for which the color is +1.
    type_of = {triple: (psi(*triple), tuple(c for c in MESSAGES if is_plus(eta, *triple, c)))
               for triple in triples}
    assert all(type_of[l, a, b] == type_of[l, b, a] for l, a, b in triples)
    types = sorted(set(type_of.values()))

    numbers = [rounds, rounds - 9]
    numbers += [len(MESSAGES)] + [start(l)+M for l,a,b in triples]
    numbers += [len(MESSAGES)] + [min(start(l),psi(l,a,b))+M for l,a,b in triples]
    numbers += [len(MESSAGES)] + [psi(*triple) + M for triple in triples]
    numbers += [len(types)] + [types.index(type_of[triple]) for triple in triples]
    density = density_table()
    assert 0 <= min(density) <= max(density) < 2**31
    output = run(command, eta, numbers + density)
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


def patterns(command):
    up = [ceil(DELTA * phi(x * DELTA)[1] * 2**38) for x in range(-MAX_X, MAX_X + 1)]
    assert 0 <= min(up) <= max(up) < 2**31
    out = run(command, 1, pmap + cmap + up)
    assert len(out) == 4
    return out


def initial_checks():
    validate()
    inverse_variance = (2 - TAU**2) / TAU**2 + 1 / SIGMA**2
    theta = exp_minus(2 * PI[0]**2 / (inverse_variance * DELTA**2))[1]
    assert KAPPA * (1 + 2 * theta / (1 - theta)) <= 1


def finish(plus, minus, pattern):
    print("Rounds per sign:", ROUNDS)
    print("Lower bounds for positive, positive-positive:", *map(decimal, plus))
    print("Lower bounds for negative, negative-negative:", *map(decimal, minus))
    bias = Fraction(1, 2) - min(plus[0], minus[0])
    cut = 1 - plus[1] - minus[1]
    print("Upper bounds for absolute bias and disagreement:", decimal(bias), decimal(cut))
    assert bias <= Fraction("0.0000009")
    assert cut <= Fraction("0.0791989")
    print("Lower bounds for free stars (-,+), then free pairs (+,-):")
    print(*map(decimal, pattern))
    assert all(v >= Fraction(t) for v,t in zip(pattern, ('0.0006415', '0.0010574', '0.0027089', '0.0071125')))
    print("PASS")


if __name__ == "__main__":
    initial_checks()
    with tempfile.TemporaryDirectory() as tmp:
        paths = [tmp+"/positive", tmp+"/negative"]
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs = [pool.submit(lower_bounds, eta, [sys.argv[1], path], ROUNDS)
                    for eta, path in zip((1,-1), paths)]
            plus, minus = [job.result() for job in jobs]
        pattern = patterns([sys.argv[2]] + paths)
    finish(plus, minus, pattern)
