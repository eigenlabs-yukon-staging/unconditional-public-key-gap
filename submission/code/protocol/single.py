"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = 42
RHO = Fraction("10423/10000")
GROUPS = 84789
DATA = {'S0': '4.5289',
 'S1': '0.0073049',
 'row': 1,
 'vartheta': ['0.001246',
              '0.002741',
              '0.004538',
              '0.006696',
              '0.009287',
              '0.012399',
              '0.016137',
              '0.020626'],
 'inverse_alpha': [575,
                   527,
                   484,
                   447,
                   413,
                   383,
                   356,
                   334,
                   314,
                   297,
                   278,
                   257,
                   237,
                   217,
                   192,
                   172,
                   153,
                   133,
                   102,
                   64],
 'ten_beta': [75, 73, 71, 68, 66, 64, 62, 60, 58, 56, 53, 51, 49, 47, 45, 43, 40, 38, 36, 36],
 'r': 8,
 'lambda': 29,
 'g': 0,
 'c0': 0,
 'theta': 28,
 'W': 22,
 'k1': 51,
 'd0': 14,
 'kappa': 10,
 'key_bits': 128,
 'classes': ['000', '100', '101', '001', '01', '11'],
 'labels': [['00', '01', '10', '11'],
            ['00', '01', '10', '11'],
            ['00', '01', '1'],
            ['0', '1'],
            ['00', '01', '10', '11'],
            ['1', '00', '01']],
 'stages': [{'sampler_field': [24, 7, 2, 1, 0],
             'mu': 23,
             'f': 5,
             'm': [503, 3],
             'v': [332, 89],
             'eta': 64,
             'log3_C': 7,
             'chi': '25',
             'nu': '203.76'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 23,
             'f': 5,
             'm': [503, 3],
             'v': [332, 89],
             'eta': 64,
             'log3_C': 7,
             'chi': '25.125',
             'nu': '202.13'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 23,
             'f': 5,
             'm': [505, 156],
             'v': [332, 89],
             'eta': 64,
             'log3_C': 7,
             'chi': '25.125',
             'nu': '201.69'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 23,
             'f': 5,
             'm': [503, 3],
             'v': [340, 45],
             'eta': 66,
             'log3_C': 7,
             'chi': '25.375',
             'nu': '198.44'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 23,
             'f': 5,
             'm': [503, 3],
             'v': [327, 34],
             'eta': 63,
             'log3_C': 7,
             'chi': '25',
             'nu': '200.01'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 23,
             'f': 5,
             'm': [503, 3],
             'v': [340, 45],
             'eta': 66,
             'log3_C': 7,
             'chi': '25.125',
             'nu': '197.65'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 23,
             'f': 5,
             'm': [503, 3],
             'v': [327, 34],
             'eta': 63,
             'log3_C': 7,
             'chi': '25.125',
             'nu': '197.39'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 23,
             'f': 5,
             'm': [503, 3],
             'v': [340, 45],
             'eta': 66,
             'log3_C': 7,
             'chi': '25.375',
             'nu': '194.46'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 23,
             'f': 5,
             'm': [497, 78],
             'v': [332, 89],
             'eta': 64,
             'log3_C': 7,
             'chi': '25',
             'nu': '194.06'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 23,
             'f': 5,
             'm': [497, 78],
             'v': [340, 45],
             'eta': 66,
             'log3_C': 7,
             'chi': '25.125',
             'nu': '192.03'},
            {'sampler_field': [23, 5, 0],
             'mu': 11,
             'f': 5,
             'm': [494, 17],
             'v': [345, 22],
             'eta': 67,
             'log3_C': 8,
             'chi': '25.125',
             'nu': '193.06'},
            {'sampler_field': [23, 5, 0],
             'mu': 11,
             'f': 5,
             'm': [484, 105],
             'v': [350, 53],
             'eta': 68,
             'log3_C': 8,
             'chi': '25',
             'nu': '189.56'},
            {'sampler_field': [23, 5, 0],
             'mu': 11,
             'f': 5,
             'm': [476, 9],
             'v': [329, 50],
             'eta': 64,
             'log3_C': 8,
             'chi': '25.125',
             'nu': '186.92'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [479, 104],
             'v': [340, 45],
             'eta': 66,
             'log3_C': 8,
             'chi': '25',
             'nu': '189.89'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [481, 138],
             'v': [340, 45],
             'eta': 66,
             'log3_C': 8,
             'chi': '25.125',
             'nu': '188.90'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [473, 200],
             'v': [359, 68],
             'eta': 70,
             'log3_C': 8,
             'chi': '25.125',
             'nu': '184.58'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [463, 93],
             'v': [329, 50],
             'eta': 64,
             'log3_C': 8,
             'chi': '25.375',
             'nu': '181.37'},
            {'sampler_field': [21, 2, 0],
             'mu': 5,
             'f': 5,
             'm': [439, 49],
             'v': [340, 45],
             'eta': 66,
             'log3_C': 9,
             'chi': '25',
             'nu': '177.63'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 4,
             'm': [340, 45],
             'v': [278, 5],
             'eta': 67,
             'log3_C': 9,
             'chi': '25.125',
             'nu': '128.45'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 2,
             'm': [155, 62],
             'v': [182, 81],
             'eta': 66,
             'log3_C': 9,
             'chi': '25.125',
             'nu': '64.99'}]}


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
