"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction("41")
RHO = Fraction("12687/12500")
GROUPS = 153051
DATA = {'r': 8,
 'g': 0,
 'c0': 0,
 'theta': 26,
 'W': 20,
 'k1': 53,
 'd0': 13,
 'kappa': 10,
 'key_bits': 128,
 'classes': ['00', '10', '01', '11'],
 'labels': [['00', '01', '10', '11'], ['00', '01', '10', '11'], ['00', '01', '10', '11'], ['00', '01', '1']],
 'lambda': 16,
 'stages': [{'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.375',
             'nu': '273.72'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.5',
             'nu': '271.002'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.625',
             'nu': '268.327'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.875',
             'nu': '264.207'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.375',
             'nu': '269.186'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.5',
             'nu': '266.529'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.625',
             'nu': '263.913'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.875',
             'nu': '259.859'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.375',
             'nu': '264.857'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.5',
             'nu': '262.258'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 6,
             'm': [380, 47],
             'v': [377, 41],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.625',
             'nu': '259.699'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [436, 165],
             'v': [316, 63],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.875',
             'nu': '252.157'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 5,
             'm': [401, 152],
             'v': [316, 63],
             'eta': 61,
             'log3_C': 7,
             'chi': '14.375',
             'nu': '240.548'},
            {'sampler_field': [22, 1, 0],
             'mu': 11,
             'f': 4,
             'm': [313, 79],
             'v': [252, 15],
             'eta': 60,
             'log3_C': 7,
             'chi': '14.5',
             'nu': '171.22'},
            {'sampler_field': [21, 2, 0],
             'mu': 5,
             'f': 2,
             'm': [151, 3],
             'v': [172, 1],
             'eta': 60,
             'log3_C': 8,
             'chi': '14.625',
             'nu': '79.974'}],
 'S0': '4.428210570628',
 'S1': '0.005386308542323',
 'row': 6,
 'vartheta': ['0.001530551667523', '0.003446137513674', '0.00584361890018', '0.008844224177251', '0.01259967858014', '0.0172998761969'],
 'inverse_alpha': [696, 629, 570, 517, 472, 427, 386, 349, 316, 286, 256, 231, 205, 169, 113],
 'ten_beta': [61, 59, 57, 55, 52, 50, 48, 46, 44, 41, 39, 37, 35, 33, 31]}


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
