"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction("1613/40")
RHO = Fraction("50019/50000")
GROUPS = 93004
DATA = {'r': 7,
 'g': 0,
 'c0': 0,
 'theta': 28,
 'W': 20,
 'k1': 53,
 'd0': 13,
 'kappa': 11,
 'key_bits': 128,
 'classes': ['000', '001', '100', '101', '01', '11'],
 'labels': [['00', '01', '10', '11'], ['00', '01', '1'], ['0', '1'], ['0', '1'], ['00', '01', '1'], ['00', '01', '1']],
 'lambda': 32,
 'stages': [{'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 5,
             'm': [463, 93],
             'v': [308, 15],
             'eta': 59,
             'log3_C': 6,
             'chi': '30.5',
             'nu': '169.531'},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 5,
             'm': [463, 93],
             'v': [308, 15],
             'eta': 59,
             'log3_C': 6,
             'chi': '31',
             'nu': '167.415'},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 5,
             'm': [463, 93],
             'v': [308, 15],
             'eta': 59,
             'log3_C': 6,
             'chi': '31.5',
             'nu': '165.352'},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 5,
             'm': [463, 93],
             'v': [308, 15],
             'eta': 59,
             'log3_C': 6,
             'chi': '32',
             'nu': '163.34'},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 5,
             'm': [455, 38],
             'v': [308, 15],
             'eta': 59,
             'log3_C': 6,
             'chi': '30.5',
             'nu': '165.464'},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 6,
             'm': [385, 6],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '31',
             'nu': '162.249'},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 6,
             'm': [386, 83],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '31.5',
             'nu': '161.883'},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 6,
             'm': [386, 83],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '30.5',
             'nu': '164.373'},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 6,
             'm': [385, 6],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '31',
             'nu': '162.036'},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '30.5',
             'nu': '161.583'},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 5,
             'm': [439, 49],
             'v': [316, 63],
             'eta': 61,
             'log3_C': 7,
             'chi': '31',
             'nu': '158.417'},
            {'sampler_field': [20, 3, 0],
             'mu': 12,
             'f': 5,
             'm': [433, 33],
             'v': [316, 63],
             'eta': 61,
             'log3_C': 7,
             'chi': '30.625',
             'nu': '155.813'},
            {'sampler_field': [20, 3, 0],
             'mu': 12,
             'f': 5,
             'm': [433, 33],
             'v': [316, 63],
             'eta': 61,
             'log3_C': 7,
             'chi': '31',
             'nu': '154.235'},
            {'sampler_field': [19, 5, 2, 1, 0],
             'mu': 6,
             'f': 5,
             'm': [433, 33],
             'v': [322, 67],
             'eta': 62,
             'log3_C': 8,
             'chi': '31.5',
             'nu': '153.767'},
            {'sampler_field': [20, 3, 0],
             'mu': 12,
             'f': 5,
             'm': [399, 26],
             'v': [322, 67],
             'eta': 62,
             'log3_C': 8,
             'chi': '30.625',
             'nu': '145.78'},
            {'sampler_field': [20, 3, 0],
             'mu': 12,
             'f': 4,
             'm': [313, 79],
             'v': [258, 71],
             'eta': 62,
             'log3_C': 8,
             'chi': '31',
             'nu': '110.149'},
            {'sampler_field': [19, 5, 2, 1, 0],
             'mu': 6,
             'f': 2,
             'm': [151, 3],
             'v': [174, 13],
             'eta': 62,
             'log3_C': 9,
             'chi': '31.5',
             'nu': '62.912'}],
 'S0': '4.476380312799',
 'S1': '0.004640928565004',
 'row': 6,
 'vartheta': ['0.00161424981668',
              '0.003601150626142',
              '0.006046729238479',
              '0.009056871828705',
              '0.01276190848866',
              '0.01732225612672',
              '0.02293536403596'],
 'inverse_alpha': [531, 488, 451, 423, 397, 371, 346, 317, 293, 269, 247, 225, 198, 171, 143, 112, 73],
 'ten_beta': [67, 65, 63, 60, 58, 56, 54, 52, 49, 47, 45, 43, 41, 39, 37, 35, 33]}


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
    require(p.r == 7 and p.code.b == 101 and p.code.and_gates == 50, "base code")
    from check_algebra import check_block_code
    check_block_code(p.r)
    require(all(len(l) == len(r) == 3 for l, r in p.code.formulas), "shape")
    require(len(p.code.formulas) == 10, "formula count")
    check_valid(p, g)
    a, b = nodes(p, g)
    n_power = 2 ** A.numerator
    require((a + b) ** A.denominator <= n_power < size(p, g + 1) ** A.denominator, "exact size comparison")
    q = p.group_bits * g
    S0, S1 = Fraction(DATA["S0"]), Fraction(DATA["S1"])
    S = ceil(S0 * q)
    increment = ceil(S1 * q)
    require(S0 * q > q + p.first_seed_bits, "input length")
    require(RHO ** A.denominator * n_power <= (S0 * q) ** A.denominator and S0 * q <= S <= 2 ** (ceil(A) + 1), "threshold and logarithm")
    require(0 < increment <= Fraction(q, 10), "rounded increment")
    error = advantage(p, g)
    require(error <= Fraction(1, 2 ** 40), "total advantage")
    theta, xi, y, needed = check_criterion(p, DATA, g, ceil(A) + 1)
    print("A rho", A, RHO)
    print("r b lambda stages", p.r, p.code.b, p.lam, len(p.stages))
    print("groups, public bits per group", g, p.group_bits)
    print("q, initial seed bits, transcript bits", q, p.first_seed_bits, transcript_bits(p, g))
    print("Alice, Bob, total nodes", a, b, a + b)
    print("size at one more group", size(p, g + 1))
    print("size powers bracket 2^A.numerator")
    print("S0, S1", S0, S1)
    print("S, S-plus", S, S + increment)
    print("exact threshold check passed")
    print("upper bound on total advantage in units of 2^-60", ceil(error * 2 ** 60))
    print("cut row, number of intervals", DATA["row"], len(DATA["vartheta"]))
    print("ceiling of 10^9 Theta_0/q", ceil(theta * 10 ** 9))
    print("floor of 10^9 Xi_K1/q", xi * 10 ** 9 // 1)
    print("floor of 10^9 min y_0/q", y * 10 ** 9 // 1)
    print("ceiling of 10^9 required y_0/q bound", ceil(needed * 10 ** 9))
    print("All checks passed.")


if __name__ == "__main__":
    main()
