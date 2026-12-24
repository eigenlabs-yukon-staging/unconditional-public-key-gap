"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = 45
RHO = Fraction("55009/50000")
GROUPS = 225748
DATA = {'S0': '4.70371',
 'S1': '0.0028947',
 'row': 1,
 'vartheta': ['0.000477',
              '0.001058',
              '0.001769',
              '0.002636',
              '0.003696',
              '0.004989',
              '0.006568',
              '0.008496',
              '0.010850'],
 'inverse_alpha': [1155,
                   1054,
                   964,
                   886,
                   815,
                   753,
                   698,
                   651,
                   601,
                   543,
                   489,
                   442,
                   398,
                   356,
                   317,
                   283,
                   249,
                   211,
                   168,
                   106],
 'ten_beta': [76, 74, 72, 70, 67, 65, 63, 61, 59, 57, 55, 52, 50, 48, 46, 44, 42, 39, 37, 35],
 'r': 9,
 'lambda': 20,
 'g': 0,
 'c0': 0,
 'theta': 28,
 'W': 22,
 'k1': 52,
 'd0': 14,
 'kappa': 10,
 'key_bits': 128,
 'classes': ['100', '101', '00', '01', '11'],
 'labels': [['00', '01', '10', '11'],
            ['00', '01', '10', '11'],
            ['00', '01', '10', '11'],
            ['00', '01', '10', '11'],
            ['00', '01', '10', '11']],
 'stages': [{'sampler_field': [26, 6, 2, 1, 0],
             'mu': 22,
             'f': 5,
             'm': [529, 42],
             'v': [332, 89],
             'eta': 64,
             'log3_C': 7,
             'chi': '19.125',
             'nu': '250.36'},
            {'sampler_field': [26, 6, 2, 1, 0],
             'mu': 22,
             'f': 5,
             'm': [529, 42],
             'v': [327, 34],
             'eta': 63,
             'log3_C': 7,
             'chi': '19.25',
             'nu': '248.56'},
            {'sampler_field': [26, 6, 2, 1, 0],
             'mu': 22,
             'f': 5,
             'm': [529, 42],
             'v': [332, 89],
             'eta': 64,
             'log3_C': 7,
             'chi': '19.375',
             'nu': '246.07'},
            {'sampler_field': [26, 6, 2, 1, 0],
             'mu': 22,
             'f': 5,
             'm': [529, 42],
             'v': [327, 34],
             'eta': 63,
             'log3_C': 7,
             'chi': '19.5',
             'nu': '244.29'},
            {'sampler_field': [26, 6, 2, 1, 0],
             'mu': 22,
             'f': 5,
             'm': [527, 47],
             'v': [332, 89],
             'eta': 64,
             'log3_C': 7,
             'chi': '19.125',
             'nu': '245.35'},
            {'sampler_field': [26, 6, 2, 1, 0],
             'mu': 22,
             'f': 6,
             'm': [449, 134],
             'v': [396, 25],
             'eta': 64,
             'log3_C': 7,
             'chi': '19.25',
             'nu': '242.86'},
            {'sampler_field': [26, 6, 2, 1, 0],
             'mu': 22,
             'f': 5,
             'm': [511, 10],
             'v': [327, 34],
             'eta': 63,
             'log3_C': 7,
             'chi': '19.375',
             'nu': '235.81'},
            {'sampler_field': [26, 6, 2, 1, 0],
             'mu': 22,
             'f': 5,
             'm': [503, 3],
             'v': [321, 31],
             'eta': 62,
             'log3_C': 7,
             'chi': '19.5',
             'nu': '231.37'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [505, 156],
             'v': [337, 55],
             'eta': 65,
             'log3_C': 8,
             'chi': '19.125',
             'nu': '239.71'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [505, 156],
             'v': [337, 55],
             'eta': 65,
             'log3_C': 8,
             'chi': '19.25',
             'nu': '237.62'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [505, 156],
             'v': [337, 55],
             'eta': 65,
             'log3_C': 8,
             'chi': '19.375',
             'nu': '235.55'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [503, 3],
             'v': [337, 55],
             'eta': 65,
             'log3_C': 8,
             'chi': '19.5',
             'nu': '232.79'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [503, 3],
             'v': [329, 50],
             'eta': 64,
             'log3_C': 8,
             'chi': '19.125',
             'nu': '235.33'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [503, 3],
             'v': [337, 55],
             'eta': 65,
             'log3_C': 8,
             'chi': '19.25',
             'nu': '232.70'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [503, 3],
             'v': [329, 50],
             'eta': 64,
             'log3_C': 8,
             'chi': '19.375',
             'nu': '231.23'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [503, 3],
             'v': [337, 55],
             'eta': 65,
             'log3_C': 8,
             'chi': '19.5',
             'nu': '228.66'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [497, 78],
             'v': [337, 55],
             'eta': 65,
             'log3_C': 8,
             'chi': '19.125',
             'nu': '228.51'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [463, 93],
             'v': [340, 45],
             'eta': 66,
             'log3_C': 8,
             'chi': '19.25',
             'nu': '214.18'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 4,
             'm': [350, 53],
             'v': [276, 63],
             'eta': 66,
             'log3_C': 9,
             'chi': '19.375',
             'nu': '150.88'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 11,
             'f': 2,
             'm': [151, 3],
             'v': [172, 1],
             'eta': 61,
             'log3_C': 9,
             'chi': '19.5',
             'nu': '68.65'}]}


def instance():
    return Parameters(DATA), GROUPS


def main():
    p, g = instance()
    require(g > 0, "positive number of groups")
    # These fields and this base code are covered by the supplied algebra checks.
    known = [s for row in load("ranges.json") for s in row["stages"]]
    require(any(row["r"] == p.r for row in load("ranges.json")), "base code")
    for s in DATA["stages"]:
        for key in ("m", "v", "sampler_field"):
            require(any(t[key] == s[key] for t in known), "field polynomial")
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
