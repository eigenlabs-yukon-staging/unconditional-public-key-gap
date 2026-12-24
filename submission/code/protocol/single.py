"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction(817, 20)
RHO = Fraction("5001/5000")
GROUPS = 129864
DATA = {
    'S0': '4.36248',
    'S1': '0.0059967',
    'row': 1,
    'vartheta': ['0.00394587', '0.00875404', '0.01461294', '0.02175219', '0.03045159', '0.04105206'],
    'inverse_alpha': [286, 262, 239, 219, 201, 183, 168, 153, 140, 127, 115, 104, 94, 78, 54],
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
    'labels': [['00', '01', '10', '11'], ['00', '01', '10', '11'], ['00', '01', '10', '11'], ['00', '01', '1']],
}
BASE = [
    {'sampler_field': [22, 1, 0], 'mu': 11, 'f': 5, 'm': [446, 105], 'v': [319, 36], 'eta': 62, 'log3_C': 8}
] * 13 + [
    {'sampler_field': [22, 1, 0], 'mu': 11, 'f': 4, 'm': [340, 45], 'v': [278, 5], 'eta': 67, 'log3_C': 9},
    {'sampler_field': [22, 1, 0], 'mu': 5, 'f': 2, 'm': [155, 62], 'v': [182, 81], 'eta': 66, 'log3_C': 9}
]
ENTROPY = [('61/4', 258), ('123/8', 257), ('31/2', 256), ('63/4', 253), ('61/4', 258), ('123/8', 257), ('31/2', 256), ('63/4', 253), ('61/4', 258), ('123/8', 257), ('31/2', 256), ('63/4', 253), ('61/4', 258), ('123/8', 173), ('31/2', 76)]
DATA["stages"] = [dict(s, chi=x, nu=y) for s, (x,y) in zip(BASE, ENTROPY)]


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
    n20 = 2 ** 817
    require((a + b) ** 20 <= n20 < size(p, g + 1) ** 20, "exact size comparison")
    q = p.group_bits * g
    S0, S1 = Fraction(DATA["S0"]), Fraction(DATA["S1"])
    S = ceil(S0 * q)
    increment = ceil(S1 * q)
    require(S0 * q > q + p.first_seed_bits, "input length")
    require(RHO ** 20 * n20 <= (S0 * q) ** 20 and S0 * q <= S <= 2 ** 42, "threshold and logarithm")
    require(0 < increment <= Fraction(q, 10), "rounded increment")
    error = advantage(p, g)
    require(error <= Fraction(1, 2 ** 40), "total advantage")
    theta, xi, y, needed = check_criterion(p, DATA, g, 42)
    print("A rho", A, RHO)
    print("r b lambda stages", p.r, p.code.b, p.lam, len(p.stages))
    print("groups, public bits per group", g, p.group_bits)
    print("q, initial seed bits, transcript bits", q, p.first_seed_bits, transcript_bits(p, g))
    print("Alice, Bob, total nodes", a, b, a + b)
    print("size at one more group", size(p, g + 1))
    print("20th powers of the sizes bracket 2^817")
    print("S0, S1", S0, S1)
    print("S, S-plus", S, S + increment)
    print("20th power threshold check passed")
    print("upper bound on total advantage in units of 2^-60", ceil(error * 2 ** 60))
    print("cut row, number of intervals", DATA["row"], len(DATA["vartheta"]))
    print("ceiling of 10^9 Theta_0/q", ceil(theta * 10 ** 9))
    print("floor of 10^9 Xi_K1/q", xi * 10 ** 9 // 1)
    print("floor of 10^9 min y_0/q", y * 10 ** 9 // 1)
    print("ceiling of 10^9 required y_0/q bound", ceil(needed * 10 ** 9))
    print("All checks passed.")


if __name__ == "__main__":
    main()
