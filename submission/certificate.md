# An explicit key agreement circuit at exponent 80

This certificate proves both claims for one instance of Construction 8.6. The reference argument is included in proof.md. I use its general security criterion, Theorem 13.4(b), at the group count below. Neither the example scores nor the range theorem supply a premise. A denotes the exponent in the challenge. The paper uses a for the internal bucket dimension.

## Circuit and correctness

Take the exact data below, also in code/protocol/single.py. Call single.instance() to obtain p and G and then circuit.build(p,G,emit) in code/protocol. The sequence of emitted gates and coins, their owners and the returned key wires define the circuit. Treat sequences as mathematical finite sequences with no host storage limit. The historical member(n) selector does not enter this definition. Here r = 23, b = 15637, lambda = 20, G = 1774684861, and the ordered lists of classes and labels give exactly 48 stages. If labels are omitted, each class uses 00, 01, 10, 11 in that order, as in Parameters. The linear forms, sums and tree descriptions are the r = 23 entry in code/protocol/data/blocks.json.

The program checks linear independence of the top homogeneous polynomials for every non-root vertex. Each column records all multilinear monomials of the prescribed degree, reducing products with repeated variables by discarding their lower-degree terms. With coordinate forms this is simply a test of distinct square-free monomials. The injectivity lemma in Section 10 then gives Upsilon zero. For the fields, the program checks every distinct modulus directly. A listed tuple of exponents specifies a polynomial over F2 with exactly those nonzero coefficients. check_algebra.irreducible squares X modulo the modulus by spacing the bits two apart and eliminating high terms by XOR. For degree d it tests X^(2^d) = X and tests coprimality with X^(2^i) + X for each proper positive divisor i of d. The former polynomial difference is square-free and has as factors precisely the monic irreducibles whose degrees divide d. The latter tests exclude every factor of smaller degree. The fields use the polynomial bases from the paper. The remaining validity checks include the prefix codes, bucket count, dimensions of each sampler field, condenser degree and gcd, and capacity of the output map. They apply to the actual G.

Every coin is an independent uniform input. The messages in Construction 8.6 use the cross-party wires counted in Section 9, so the transcript has the specification used in the uniform transcript lemma. In a successful bucket the equal switch choices lead to the same unit. The label and inverse-bijection tests ensure that both parties use the same row and position. A failed bucket contributes zero on both sides. Starting with the public seed, the parties therefore compute the same compacted strings, hashes and next seeds at each step. This is the induction in Lemma 8.7 and establishes equality of the final 128 bits for every coin assignment, including the fallback cases.

The exact formulas in Section 9 and parameters.nodes include every gate and coin of both parties. Write A = m/d in reduced form. The program verifies N^d <= 2^m < N_next^d for the count N = 1208925819361347085609634 and the count N_next with one additional group. The first inequality is the requested size bound. The same power comparison verifies rho^d 2^m <= (S0 q)^d for rho = 31101/25000, using positivity and exact rational arithmetic.

## Security

Use q = 297971378852430799175680, S = ceil((5047304111511/1000000000000)q) = 1503952165594475809616018 and S-plus = S + ceil((105743277196967/1000000000000000000)q) = 1503983674064586564676717. The cut is row 5 with c = 1537/12500 and Lambda = 1040000000000000000. Every entry of inverse_alpha specifies a reciprocal. Every entry of ten_beta is divided by ten, and the 3 increasing vartheta entries are normalized by q with initial entry zero implicit. Each stage specifies its own chi and nu. The program checks S > q plus the first seed length, log2(S) <= 81 and the positive increment at most q/10.

The verification procedure of Step 3 in Section 14 is applied pointwise. In check_ranges.entropies the normalized entropy upper bounds include the multiplicity term, hull exclusions, the following sample length, the first seed and the additive constants. The final required normalized increment is bounded by S1. For the cut, the program uses S0 + S1 + 2/q as an upper bound for S-plus divided by q, and S1 and S0 as lower bounds for the normalized increment and S respectively. The directions are safe because c, gamma and phi are positive and the variance penalty increases with the variance. Positive exponential sums rounded down give lower bounds on exponential denominators. Square roots use upper integer enclosures.

In each interval check_criterion starts with y at K+1 and K equal to zero. It obtains the preceding normalized y by downward rounding from the first inequality of Theorem 13.4, checks monotonicity and checks the second inequality using the minimum with S0. Its minimum initial y is at least S0 + 1/q + 0.26 times the normalized input length. This covers the ceiling in S and all interval choices. The advantage calculation at G includes both overflow contributions, the condenser and hash errors, the tail remainder and twice the statistical distance from ideal bijections. The printed ceiling is at most 1048576 in units of 2^-60. This proves both prediction and distinguishing bounds of 2^-40 by Theorem 13.4(b) for the full transcript and every circuit below S. Since (31101/25000) times 2^(80) is at most S0 q and hence S, this covers the entire required gate range.

## Exact verification

Run python3 -B code/protocol/single.py from submission. This is its complete source and standard output. The copies in code/protocol and code/protocol/expected are provided for replay.

```python
"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction("80")
RHO = Fraction("31101/25000")
GROUPS = 1774684861
DATA = {'S0': '5.047304111511',
 'S1': '105743277196967/1000000000000000000',
 'row': 5,
 'vartheta': ['0.0009020415831404', '0.001915713776174', '0.00222547101562'],
 'inverse_alpha': [377,
                   341,
                   311,
                   287,
                   276,
                   262,
                   252,
                   249,
                   248,
                   244,
                   243,
                   246,
                   252,
                   262,
                   267,
                   280,
                   292,
                   300,
                   295,
                   288,
                   269,
                   240,
                   210,
                   182,
                   158,
                   137,
                   124,
                   117,
                   118,
                   121,
                   125,
                   108,
                   107,
                   94,
                   73,
                   107,
                   70,
                   80,
                   70,
                   70,
                   63,
                   62,
                   75,
                   54,
                   61,
                   55,
                   49,
                   49],
 'ten_beta': [116,
              115,
              114,
              113,
              112,
              111,
              110,
              109,
              108,
              107,
              107,
              106,
              105,
              104,
              104,
              104,
              103,
              103,
              103,
              103,
              103,
              103,
              103,
              102,
              102,
              102,
              101,
              101,
              100,
              100,
              99,
              101,
              98,
              97,
              95,
              94,
              93,
              91,
              90,
              89,
              69,
              85,
              37,
              75,
              52,
              52,
              9,
              49],
 'r': 23,
 'lambda': 20,
 'g': 1,
 'c0': 0,
 'theta': 28,
 'W': 37,
 'k1': 54,
 'd0': 18,
 'kappa': 14,
 'key_bits': 128,
 'classes': ['010000', '010001', '00000', '00001', '01001', '0101', '0001', '100', '101', '001', '011', '11'],
 'stages': [{'sampler_field': [60, 1, 0],
             'mu': 192,
             'f': 4,
             'm': [1458, 729],
             'v': [449, 134],
             'eta': 88,
             'log3_C': 23,
             'chi': 34,
             'nu': 316},
            {'sampler_field': [60, 1, 0],
             'mu': 192,
             'f': 4,
             'm': [1458, 729],
             'v': [449, 134],
             'eta': 88,
             'log3_C': 23,
             'chi': 34,
             'nu': 315},
            {'sampler_field': [60, 1, 0],
             'mu': 192,
             'f': 4,
             'm': [1458, 729],
             'v': [449, 134],
             'eta': 88,
             'log3_C': 23,
             'chi': 34,
             'nu': 314},
            {'sampler_field': [60, 1, 0],
             'mu': 192,
             'f': 4,
             'm': [1458, 729],
             'v': [449, 134],
             'eta': 88,
             'log3_C': 23,
             'chi': 35,
             'nu': 307},
            {'sampler_field': [60, 1, 0],
             'mu': 192,
             'f': 4,
             'm': [1458, 729],
             'v': [449, 134],
             'eta': 88,
             'log3_C': 23,
             'chi': 34,
             'nu': 313},
            {'sampler_field': [60, 1, 0],
             'mu': 192,
             'f': 4,
             'm': [1458, 729],
             'v': [449, 134],
             'eta': 88,
             'log3_C': 23,
             'chi': 34,
             'nu': 312},
            {'sampler_field': [60, 1, 0],
             'mu': 192,
             'f': 4,
             'm': [1458, 729],
             'v': [449, 134],
             'eta': 88,
             'log3_C': 23,
             'chi': 34,
             'nu': 312},
            {'sampler_field': [60, 1, 0],
             'mu': 192,
             'f': 4,
             'm': [1458, 729],
             'v': [449, 134],
             'eta': 88,
             'log3_C': 23,
             'chi': 35,
             'nu': 304},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 34,
             'nu': 315},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 34,
             'nu': 313},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 34,
             'nu': 313},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 35,
             'nu': 307},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 34,
             'nu': 311},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 34,
             'nu': 311},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 34,
             'nu': 310},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 35,
             'nu': 303},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 34,
             'nu': 308},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 34,
             'nu': 307},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 34,
             'nu': 306},
            {'sampler_field': [58, 6, 5, 1, 0],
             'mu': 96,
             'f': 4,
             'm': [1458, 729],
             'v': [457, 16],
             'eta': 90,
             'log3_C': 24,
             'chi': 35,
             'nu': 300},
            {'sampler_field': [56, 7, 4, 2, 0],
             'mu': 48,
             'f': 4,
             'm': [1458, 729],
             'v': [462, 73],
             'eta': 91,
             'log3_C': 25,
             'chi': 34,
             'nu': 311},
            {'sampler_field': [56, 7, 4, 2, 0],
             'mu': 48,
             'f': 4,
             'm': [1458, 729],
             'v': [462, 73],
             'eta': 91,
             'log3_C': 25,
             'chi': 34,
             'nu': 310},
            {'sampler_field': [56, 7, 4, 2, 0],
             'mu': 48,
             'f': 4,
             'm': [1458, 729],
             'v': [462, 73],
             'eta': 91,
             'log3_C': 25,
             'chi': 34,
             'nu': 309},
            {'sampler_field': [56, 7, 4, 2, 0],
             'mu': 48,
             'f': 4,
             'm': [1458, 729],
             'v': [462, 73],
             'eta': 91,
             'log3_C': 25,
             'chi': 35,
             'nu': 303},
            {'sampler_field': [56, 7, 4, 2, 0],
             'mu': 48,
             'f': 4,
             'm': [1458, 729],
             'v': [462, 73],
             'eta': 91,
             'log3_C': 25,
             'chi': 34,
             'nu': 308},
            {'sampler_field': [56, 7, 4, 2, 0],
             'mu': 48,
             'f': 4,
             'm': [1458, 729],
             'v': [462, 73],
             'eta': 91,
             'log3_C': 25,
             'chi': 34,
             'nu': 307},
            {'sampler_field': [56, 7, 4, 2, 0],
             'mu': 48,
             'f': 4,
             'm': [1458, 729],
             'v': [462, 73],
             'eta': 91,
             'log3_C': 25,
             'chi': 34,
             'nu': 306},
            {'sampler_field': [56, 7, 4, 2, 0],
             'mu': 48,
             'f': 4,
             'm': [1458, 729],
             'v': [462, 73],
             'eta': 91,
             'log3_C': 25,
             'chi': 35,
             'nu': 299},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 311},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 310},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 309},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 35,
             'nu': 302},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 307},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 306},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 305},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 35,
             'nu': 298},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 304},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 303},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 302},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 35,
             'nu': 294},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 300},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 299},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 34,
             'nu': 298},
            {'sampler_field': [54, 6, 5, 4, 3, 2, 0],
             'mu': 24,
             'f': 4,
             'm': [1458, 729],
             'v': [473, 200],
             'eta': 94,
             'log3_C': 27,
             'chi': 35,
             'nu': 291},
            {'sampler_field': [52, 3, 0],
             'mu': 12,
             'f': 4,
             'm': [1458, 729],
             'v': [481, 138],
             'eta': 96,
             'log3_C': 28,
             'chi': 34,
             'nu': 303},
            {'sampler_field': [52, 3, 0],
             'mu': 12,
             'f': 3,
             'm': [1458, 729],
             'v': [382, 81],
             'eta': 95,
             'log3_C': 28,
             'chi': 34,
             'nu': 249},
            {'sampler_field': [52, 3, 0], 'mu': 12, 'f': 5, 'm': [521, 32], 'v': [532, 1], 'eta': 87, 'log3_C': 22, 'chi': 34, 'nu': 169},
            {'sampler_field': [52, 3, 0], 'mu': 12, 'f': 2, 'm': [204, 27], 'v': [278, 5], 'eta': 90, 'log3_C': 25, 'chi': 35, 'nu': 79}]}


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
```

```
irreducible over F2, exponents 52 3 0
irreducible over F2, exponents 54 6 5 4 3 2 0
irreducible over F2, exponents 56 7 4 2 0
irreducible over F2, exponents 58 6 5 1 0
irreducible over F2, exponents 60 1 0
irreducible over F2, exponents 204 27 0
irreducible over F2, exponents 278 5 0
irreducible over F2, exponents 382 81 0
irreducible over F2, exponents 449 134 0
irreducible over F2, exponents 457 16 0
irreducible over F2, exponents 462 73 0
irreducible over F2, exponents 473 200 0
irreducible over F2, exponents 481 138 0
irreducible over F2, exponents 521 32 0
irreducible over F2, exponents 532 1 0
irreducible over F2, exponents 1458 729 0
r = 23:  0 sums,  429 formulas,  7818 inner vertices, b = 15637: independent
A rho 80 31101/25000
r b lambda stages 23 15637 20 48
groups, public bits per group 1774684861 167901009018880
q, initial seed bits, transcript bits 297971378852430799175680 5267 297971378877106017488291
Alice, Bob, total nodes 753454076073781158815018 455471743287565926794616 1208925819361347085609634
size at one more group 1208925820042552996741507
size powers bracket 2^A.numerator
S0, S1 5047304111511/1000000000000 105743277196967/1000000000000000000
S, S-plus 1503952165594475809616018 1503983674064586564676717
exact threshold check passed
upper bound on total advantage in units of 2^-60 399639
cut row, number of intervals 5 3
ceiling of 10^9 Theta_0/q 2189550
floor of 10^9 Xi_K1/q 2061655
floor of 10^9 min y_0/q 5494987170
ceiling of 10^9 required y_0/q bound 5307304112
All checks passed.
```
