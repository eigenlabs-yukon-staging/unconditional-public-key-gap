"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction("42")
RHO = Fraction("52171/50000")
GROUPS = 102297
DATA = {'r': 8,
 'g': 0,
 'c0': 0,
 'theta': 30,
 'W': 20,
 'k1': 53,
 'd0': 13,
 'kappa': 10,
 'key_bits': 128,
 'classes': ['000', '100', '101', '001', '01', '11'],
 'labels': [['00', '01', '10', '11'],
            ['00', '01', '10', '11'],
            ['00', '01', '1'],
            ['0', '1'],
            ['00', '01', '10', '11'],
            ['1', '00', '01']],
 'lambda': 24,
 'stages': [{'sampler_field': [24, 7, 2, 1, 0],
             'mu': 24,
             'f': 6,
             'm': [439, 49],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '20.75',
             'nu': '227.5'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [383, 90],
             'v': [431, 120],
             'eta': 60,
             'log3_C': 6,
             'chi': '20.875',
             'nu': '225.5'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 24,
             'f': 6,
             'm': [439, 49],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '20.875',
             'nu': '226.6'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [383, 90],
             'v': [431, 120],
             'eta': 60,
             'log3_C': 6,
             'chi': '21.25',
             'nu': '222.8'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 24,
             'f': 6,
             'm': [439, 49],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '20.75',
             'nu': '227.5'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [383, 90],
             'v': [431, 120],
             'eta': 60,
             'log3_C': 6,
             'chi': '20.875',
             'nu': '225.5'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 24,
             'f': 6,
             'm': [439, 49],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '20.875',
             'nu': '226.6'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 24,
             'f': 6,
             'm': [436, 165],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '21.25',
             'nu': '222.1'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 24,
             'f': 6,
             'm': [431, 120],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '20.75',
             'nu': '224.3'},
            {'sampler_field': [24, 7, 2, 1, 0],
             'mu': 24,
             'f': 6,
             'm': [428, 105],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '20.875',
             'nu': '221.5'},
            {'sampler_field': [23, 5, 0],
             'mu': 11,
             'f': 6,
             'm': [428, 105],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '20.875',
             'nu': '221.5'},
            {'sampler_field': [23, 5, 0],
             'mu': 11,
             'f': 6,
             'm': [422, 149],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '20.75',
             'nu': '220'},
            {'sampler_field': [23, 5, 0],
             'mu': 11,
             'f': 6,
             'm': [415, 102],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '20.875',
             'nu': '216.4'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [415, 102],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '20.75',
             'nu': '217.2'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [415, 102],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '20.875',
             'nu': '216.4'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [409, 87],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '20.875',
             'nu': '213.9'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [407, 71],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '21.25',
             'nu': '210.7'},
            {'sampler_field': [21, 2, 0],
             'mu': 5,
             'f': 5,
             'm': [449, 134],
             'v': [322, 67],
             'eta': 62,
             'log3_C': 8,
             'chi': '20.75',
             'nu': '204.4'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 4,
             'm': [343, 75],
             'v': [252, 15],
             'eta': 60,
             'log3_C': 7,
             'chi': '20.875',
             'nu': '147.6'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 2,
             'm': [151, 3],
             'v': [172, 1],
             'eta': 60,
             'log3_C': 8,
             'chi': '20.875',
             'nu': '71.3'}],
 'row': 1,
 'S0': '4.54067958749',
 'S1': '0.006693239467386',
 'vartheta': ['0.002700896231504', '0.00595406863828', '0.009872446021597', '0.01459204873497', '0.02027671041838', '0.0271237652273'],
 'inverse_alpha': [433, 400, 371, 346, 326, 307, 290, 276, 264, 254, 242, 225, 211, 194, 174, 155, 139, 118, 92, 60],
 'ten_beta': [71, 69, 67, 65, 62, 60, 58, 56, 54, 52, 50, 48, 45, 43, 41, 39, 37, 36, 34, 32]}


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
    require(p.r in (8,9,10,11,12,13,14,16,17,19,23,26,32), "base code")
    if p.r != 8:
        from check_algebra import check_block_code
        check_block_code(p.r)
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
