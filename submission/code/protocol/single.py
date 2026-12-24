"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction("813/20")
RHO = Fraction("25021/25000")
GROUPS = 137008
DATA = {'r': 8,
 'g': 0,
 'c0': 0,
 'theta': 26,
 'W': 20,
 'k1': 53,
 'd0': 13,
 'kappa': 11,
 'key_bits': 128,
 'classes': ['00', '10', '01', '11'],
 'labels': [['00', '01', '10', '11'], ['00', '01', '10', '11'], ['00', '01', '10', '11'], ['00', '01', '1']],
 'lambda': 14,
 'stages': [{'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 6,
             'm': [377, 41],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '12.875',
             'nu': '293.967'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 6,
             'm': [377, 41],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '13',
             'nu': '290.871'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 6,
             'm': [377, 41],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '13.125',
             'nu': '287.827'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 6,
             'm': [377, 41],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '13.25',
             'nu': '284.834'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 6,
             'm': [377, 41],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '12.875',
             'nu': '289.325'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 6,
             'm': [377, 41],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '13',
             'nu': '286.291'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 6,
             'm': [377, 41],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '13.125',
             'nu': '283.309'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 6,
             'm': [377, 41],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '13.25',
             'nu': '280.377'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 6,
             'm': [377, 41],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '12.875',
             'nu': '284.89'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 6,
             'm': [377, 41],
             'v': [367, 21],
             'eta': 59,
             'log3_C': 6,
             'chi': '13',
             'nu': '281.916'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 5,
             'm': [439, 49],
             'v': [308, 15],
             'eta': 59,
             'log3_C': 6,
             'chi': '13.125',
             'nu': '278.179'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 5,
             'm': [433, 33],
             'v': [308, 15],
             'eta': 59,
             'log3_C': 6,
             'chi': '13.25',
             'nu': '272.286'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 5,
             'm': [401, 152],
             'v': [308, 15],
             'eta': 59,
             'log3_C': 6,
             'chi': '12.875',
             'nu': '260.081'},
            {'sampler_field': [22, 1, 0],
             'mu': 12,
             'f': 4,
             'm': [313, 79],
             'v': [252, 15],
             'eta': 60,
             'log3_C': 7,
             'chi': '13',
             'nu': '182.874'},
            {'sampler_field': [21, 2, 0],
             'mu': 6,
             'f': 2,
             'm': [151, 3],
             'v': [172, 1],
             'eta': 60,
             'log3_C': 8,
             'chi': '13.125',
             'nu': '82.549'}],
 'S0': '4.373865857727',
 'S1': '0.006343170067496',
 'row': 6,
 'vartheta': ['0.002142806494182', '0.004805937796466', '0.008115741249303', '0.0122292443601', '0.01734160468109', '0.02369536869868'],
 'inverse_alpha': [504, 457, 419, 381, 347, 314, 285, 260, 238, 215, 194, 176, 157, 132, 88],
 'ten_beta': [61, 59, 56, 54, 52, 50, 48, 46, 43, 41, 39, 37, 35, 33, 31]}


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
