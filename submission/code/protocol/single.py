"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = 41
RHO = Fraction("5031/5000")
GROUPS = 144104
DATA = {'S0': '4.3884',
 'S1': '0.0059669',
 'row': 1,
 'vartheta': ['0.00367359', '0.00815698', '0.01362868', '0.02030656', '0.02845648', '0.03840296'],
 'inverse_alpha': [308, 281, 256, 234, 215, 195, 178, 162, 148, 134, 121, 108, 97, 81, 56],
 'ten_beta': [59, 57, 55, 53, 51, 49, 47, 45, 43, 41, 39, 37, 35, 34, 32],
 'r': 8,
 'lambda': 17,
 'g': 0,
 'c0': 0,
 'theta': 26,
 'W': 20,
 'k1': 51,
 'd0': 14,
 'kappa': 10,
 'key_bits': 128,
 'classes': ['00', '10', '01', '11'],
 'labels': [['00', '01', '10', '11'],
            ['00', '01', '10', '11'],
            ['00', '01', '10', '11'],
            ['00', '01', '1']],
 'stages': [{'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '61/4',
             'nu': 259},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '123/8',
             'nu': 258},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '31/2',
             'nu': 256},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '63/4',
             'nu': 254},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '61/4',
             'nu': 259},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '123/8',
             'nu': 258},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '31/2',
             'nu': 256},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '63/4',
             'nu': 254},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '61/4',
             'nu': 259},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '123/8',
             'nu': 258},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '31/2',
             'nu': 256},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '63/4',
             'nu': 254},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [383, 90],
             'v': [380, 47],
             'eta': 62,
             'log3_C': 8,
             'chi': '61/4',
             'nu': 259},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 4,
             'm': [340, 45],
             'v': [278, 5],
             'eta': 67,
             'log3_C': 9,
             'chi': '123/8',
             'nu': 181},
            {'sampler_field': [22, 1, 0],
             'mu': 5,
             'f': 2,
             'm': [155, 62],
             'v': [182, 81],
             'eta': 66,
             'log3_C': 9,
             'chi': '31/2',
             'nu': 84}]}


def instance():
    return Parameters(DATA), GROUPS


def main():
    p, g = instance()
    require(g > 0, "positive number of groups")
    # Direct field certification. A tuple lists all nonzero exponents.
    from check_algebra import irreducible
    fields = set()
    for st in DATA["stages"]:
        fields.add(tuple(st["sampler_field"]))
        for key in ("m", "v"):
            degree, middle = st[key]
            require(0 < middle < degree, "trinomial")
            fields.add((degree, middle, 0))
    for exponents in sorted(fields):
        require(tuple(sorted(set(exponents), reverse=True)) == exponents, "ordered exponents")
        require(exponents[-1] == 0, "nonzero constant term")
        modulus = sum(1 << i for i in exponents)
        require(irreducible(modulus), "Rabin test")
        print("irreducible over F2, exponents", *exponents)
    check_valid(p, g)
    a, b = nodes(p, g)
    n = 2 ** A
    require(a + b <= n < size(p, g + 1), "exact size comparison")
    q = p.group_bits * g
    S0, S1 = Fraction(DATA["S0"]), Fraction(DATA["S1"])
    S = ceil(S0 * q)
    increment = ceil(S1 * q)
    require(S0 * q > q + p.first_seed_bits, "input length")
    require(RHO * n <= S0 * q <= S <= 2 * n, "threshold and logarithm")
    require(0 < increment <= Fraction(q, 10), "rounded increment")
    error = advantage(p, g)
    require(error <= Fraction(1, 2 ** 40), "total advantage")
    theta, xi, y, needed = check_criterion(p, DATA, g, A + 1)
    print("A rho", A, RHO)
    print("r b lambda stages", p.r, p.code.b, p.lam, len(p.stages))
    print("groups, public bits per group", g, p.group_bits)
    print("q, initial seed bits, transcript bits", q, p.first_seed_bits, transcript_bits(p, g))
    print("Alice, Bob, total nodes", a, b, a + b)
    print("budget, unused nodes, size at one more group", n, n - a - b, size(p, g + 1))
    print("S0, S1", S0, S1)
    print("S, S-plus, requested threshold", S, S + increment, RHO * n)
    print("upper bound on total advantage in units of 2^-60", ceil(error * 2 ** 60))
    print("cut row, number of intervals", DATA["row"], len(DATA["vartheta"]))
    print("ceiling of 10^9 Theta_0/q", ceil(theta * 10 ** 9))
    print("floor of 10^9 Xi_K1/q", xi * 10 ** 9 // 1)
    print("floor of 10^9 min y_0/q", y * 10 ** 9 // 1)
    print("ceiling of 10^9 required y_0/q bound", ceil(needed * 10 ** 9))
    print("All checks passed.")


if __name__ == "__main__":
    main()
