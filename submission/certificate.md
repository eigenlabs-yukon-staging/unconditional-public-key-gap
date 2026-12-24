# An explicit key agreement circuit at exponent 58

This certificate proves both claims for one instance of Construction 8.6. The reference argument is included in proof.md. I use its general security criterion, Theorem 13.4(b), at the group count below. Neither the example scores nor the range theorem supply a premise. A denotes the exponent in the challenge. The paper uses a for the internal bucket dimension.

## Circuit and correctness

Take the exact data below, also in code/protocol/single.py. Call single.instance() to obtain p and G and then circuit.build(p,G,emit) in code/protocol. The sequence of emitted gates and coins, their owners and the returned key wires define the circuit. Treat sequences as mathematical finite sequences with no host storage limit. The historical member(n) selector does not enter this definition. Here r = 13, b = 3503, lambda = 30, G = 2535245, and the ordered lists of classes and labels give exactly 44 stages. If labels are omitted, each class uses 00, 01, 10, 11 in that order, as in Parameters. The linear forms, sums and tree descriptions are the r = 13 entry in code/protocol/data/blocks.json.

The program checks linear independence of the top homogeneous polynomials for every non-root vertex. Each column records all multilinear monomials of the prescribed degree, reducing products with repeated variables by discarding their lower-degree terms. With coordinate forms this is simply a test of distinct square-free monomials. The injectivity lemma in Section 10 then gives Upsilon zero. For the fields, the program checks every distinct modulus directly. A listed tuple of exponents specifies a polynomial over F2 with exactly those nonzero coefficients. check_algebra.irreducible squares X modulo the modulus by spacing the bits two apart and eliminating high terms by XOR. For degree d it tests X^(2^d) = X and tests coprimality with X^(2^i) + X for each proper positive divisor i of d. The former polynomial difference is square-free and has as factors precisely the monic irreducibles whose degrees divide d. The latter tests exclude every factor of smaller degree. The fields use the polynomial bases from the paper. The remaining validity checks include the prefix codes, bucket count, dimensions of each sampler field, condenser degree and gcd, and capacity of the output map. They apply to the actual G.

Every coin is an independent uniform input. The messages in Construction 8.6 use the cross-party wires counted in Section 9, so the transcript has the specification used in the uniform transcript lemma. In a successful bucket the equal switch choices lead to the same unit. The label and inverse-bijection tests ensure that both parties use the same row and position. A failed bucket contributes zero on both sides. Starting with the public seed, the parties therefore compute the same compacted strings, hashes and next seeds at each step. This is the induction in Lemma 8.7 and establishes equality of the final 128 bits for every coin assignment, including the fallback cases.

The exact formulas in Section 9 and parameters.nodes include every gate and coin of both parties. Write A = m/d in reduced form. The program verifies N^d <= 2^m < N_next^d for the count N = 288230361965316516 and the count N_next with one additional group. The first inequality is the requested size bound. The same power comparison verifies rho^d 2^m <= (S0 q)^d for rho = 1204009/1000000, using positivity and exact rational arithmetic.

## Security

Use q = 69842736788275200, S = ceil((198750568911/40000000000)q) = 347032091774273124 and S-plus = S + ceil((159138629823413/1000000000000000000)q) = 347043206451708728. The cut is row 3 with c = 2503/20000 and Lambda = 332000000000. Every entry of inverse_alpha specifies a reciprocal. Every entry of ten_beta is divided by ten, and the 5 increasing vartheta entries are normalized by q with initial entry zero implicit. Each stage specifies its own chi and nu. The program checks S > q plus the first seed length, log2(S) <= 59 and the positive increment at most q/10.

The verification procedure of Step 3 in Section 14 is applied pointwise. In check_ranges.entropies the normalized entropy upper bounds include the multiplicity term, hull exclusions, the following sample length, the first seed and the additive constants. The final required normalized increment is bounded by S1. For the cut, the program uses S0 + S1 + 2/q as an upper bound for S-plus divided by q, and S1 and S0 as lower bounds for the normalized increment and S respectively. The directions are safe because c, gamma and phi are positive and the variance penalty increases with the variance. Positive exponential sums rounded down give lower bounds on exponential denominators. Square roots use upper integer enclosures.

In each interval check_criterion starts with y at K+1 and K equal to zero. It obtains the preceding normalized y by downward rounding from the first inequality of Theorem 13.4, checks monotonicity and checks the second inequality using the minimum with S0. Its minimum initial y is at least S0 + 1/q + 0.26 times the normalized input length. This covers the ceiling in S and all interval choices. The advantage calculation at G includes both overflow contributions, the condenser and hash errors, the tail remainder and twice the statistical distance from ideal bijections. The printed ceiling is at most 1048576 in units of 2^-60. This proves both prediction and distinguishing bounds of 2^-40 by Theorem 13.4(b) for the full transcript and every circuit below S. Since (1204009/1000000) times 2^(58) is at most S0 q and hence S, this covers the entire required gate range.

## Exact verification

Run python3 -B code/protocol/single.py from submission. This is its complete source and standard output. The copies in code/protocol and code/protocol/expected are provided for replay.

```python
"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction("58")
RHO = Fraction("1204009/1000000")
GROUPS = 2535245
DATA = {'S0': '4.968764222775',
 'S1': '159138629823413/1000000000000000000',
 'row': 3,
 'vartheta': ['0.0008010182353622', '0.001733142686735', '0.002817832091201', '0.003196433453229', '0.003328580951617'],
 'inverse_alpha': [567,
                   535,
                   508,
                   484,
                   464,
                   444,
                   425,
                   408,
                   389,
                   368,
                   348,
                   328,
                   311,
                   300,
                   295,
                   295,
                   286,
                   268,
                   245,
                   221,
                   202,
                   189,
                   187,
                   188,
                   180,
                   162,
                   146,
                   137,
                   132,
                   126,
                   115,
                   107,
                   103,
                   97,
                   90,
                   87,
                   82,
                   78,
                   104,
                   70,
                   83,
                   72,
                   48,
                   48],
 'ten_beta': [114,
              113,
              112,
              111,
              110,
              110,
              109,
              109,
              108,
              108,
              107,
              107,
              107,
              106,
              106,
              105,
              105,
              103,
              102,
              101,
              99,
              97,
              95,
              93,
              90,
              88,
              85,
              82,
              79,
              77,
              74,
              72,
              71,
              69,
              68,
              67,
              64,
              65,
              24,
              61,
              39,
              37,
              24,
              35],
 'r': 13,
 'lambda': 30,
 'g': 0,
 'c0': 0,
 'theta': 28,
 'W': 27,
 'k1': 54,
 'd0': 15,
 'kappa': 12,
 'key_bits': 128,
 'classes': ['01000', '00000', '00001', '01001', '0101', '0001', '100', '101', '001', '011', '11'],
 'stages': [{'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 233},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 233},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 232},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 232},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 231},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 230},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 230},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 229},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 229},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 228},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 227},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 226},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 226},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [545, 122],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 225},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [537, 94],
             'v': [577, 25],
             'eta': 68,
             'log3_C': 10,
             'chi': 33,
             'nu': 221},
            {'sampler_field': [38, 6, 5, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [529, 42],
             'v': [569, 77],
             'eta': 67,
             'log3_C': 9,
             'chi': 33,
             'nu': 218},
            {'sampler_field': [36, 5, 4, 2, 0],
             'mu': 48,
             'f': 6,
             'm': [607, 105],
             'v': [508, 9],
             'eta': 68,
             'log3_C': 10,
             'chi': 33,
             'nu': 223},
            {'sampler_field': [36, 5, 4, 2, 0],
             'mu': 48,
             'f': 6,
             'm': [607, 105],
             'v': [508, 9],
             'eta': 68,
             'log3_C': 10,
             'chi': 33,
             'nu': 222},
            {'sampler_field': [36, 5, 4, 2, 0],
             'mu': 48,
             'f': 6,
             'm': [607, 105],
             'v': [508, 9],
             'eta': 68,
             'log3_C': 10,
             'chi': 33,
             'nu': 221},
            {'sampler_field': [36, 5, 4, 2, 0],
             'mu': 48,
             'f': 6,
             'm': [607, 105],
             'v': [508, 9],
             'eta': 68,
             'log3_C': 10,
             'chi': 33,
             'nu': 221},
            {'sampler_field': [36, 5, 4, 2, 0],
             'mu': 48,
             'f': 6,
             'm': [607, 105],
             'v': [508, 9],
             'eta': 68,
             'log3_C': 10,
             'chi': 33,
             'nu': 220},
            {'sampler_field': [36, 5, 4, 2, 0],
             'mu': 48,
             'f': 6,
             'm': [607, 105],
             'v': [508, 9],
             'eta': 68,
             'log3_C': 10,
             'chi': 33,
             'nu': 219},
            {'sampler_field': [36, 5, 4, 2, 0],
             'mu': 48,
             'f': 7,
             'm': [524, 167],
             'v': [590, 93],
             'eta': 70,
             'log3_C': 11,
             'chi': 33,
             'nu': 217},
            {'sampler_field': [36, 5, 4, 2, 0],
             'mu': 48,
             'f': 7,
             'm': [518, 33],
             'v': [590, 93],
             'eta': 70,
             'log3_C': 11,
             'chi': 33,
             'nu': 215},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 218},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 218},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 217},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 216},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 215},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 215},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 214},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 213},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 212},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 211},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 210},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 210},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [518, 33],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 209},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 6,
             'm': [590, 93],
             'v': [526, 97],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 208},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 6,
             'm': [580, 237],
             'v': [526, 97],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 204},
            {'sampler_field': [34, 4, 3, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [500, 27],
             'v': [599, 30],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 201},
            {'sampler_field': [32, 7, 3, 2, 0],
             'mu': 12,
             'f': 6,
             'm': [569, 77],
             'v': [540, 9],
             'eta': 73,
             'log3_C': 13,
             'chi': 33,
             'nu': 206},
            {'sampler_field': [32, 7, 3, 2, 0],
             'mu': 12,
             'f': 6,
             'm': [532, 1],
             'v': [545, 122],
             'eta': 74,
             'log3_C': 14,
             'chi': 33,
             'nu': 196},
            {'sampler_field': [32, 7, 3, 2, 0],
             'mu': 12,
             'f': 5,
             'm': [385, 6],
             'v': [460, 19],
             'eta': 72,
             'log3_C': 13,
             'chi': 33,
             'nu': 142},
            {'sampler_field': [32, 7, 3, 2, 0],
             'mu': 12,
             'f': 2,
             'm': [191, 9],
             'v': [247, 82],
             'eta': 73,
             'log3_C': 14,
             'chi': 33,
             'nu': 78}]}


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
irreducible over F2, exponents 32 7 3 2 0
irreducible over F2, exponents 34 4 3 1 0
irreducible over F2, exponents 36 5 4 2 0
irreducible over F2, exponents 38 6 5 1 0
irreducible over F2, exponents 191 9 0
irreducible over F2, exponents 247 82 0
irreducible over F2, exponents 385 6 0
irreducible over F2, exponents 460 19 0
irreducible over F2, exponents 500 27 0
irreducible over F2, exponents 508 9 0
irreducible over F2, exponents 518 33 0
irreducible over F2, exponents 524 167 0
irreducible over F2, exponents 526 97 0
irreducible over F2, exponents 529 42 0
irreducible over F2, exponents 532 1 0
irreducible over F2, exponents 537 94 0
irreducible over F2, exponents 540 9 0
irreducible over F2, exponents 545 122 0
irreducible over F2, exponents 569 77 0
irreducible over F2, exponents 577 25 0
irreducible over F2, exponents 580 237 0
irreducible over F2, exponents 590 93 0
irreducible over F2, exponents 599 30 0
irreducible over F2, exponents 607 105 0
r = 13: 26 sums,  204 formulas,  1751 inner vertices, b =  3503: independent
A rho 58 1204009/1000000
r b lambda stages 13 3503 30 44
groups, public bits per group 2535245 27548712960
q, initial seed bits, transcript bits 69842736788275200 3242 69842747902792522
Alice, Bob, total nodes 179040539614114449 109189822351202067 288230361965316516
size at one more group 288230475654258896
size powers bracket 2^A.numerator
S0, S1 198750568911/40000000000 159138629823413/1000000000000000000
S, S-plus 347032091774273124 347043206451708728
exact threshold check passed
upper bound on total advantage in units of 2^-60 405224
cut row, number of intervals 3 5
ceiling of 10^9 Theta_0/q 2075764
floor of 10^9 Xi_K1/q 4117544
floor of 10^9 min y_0/q 5466327560
ceiling of 10^9 required y_0/q bound 5228764223
All checks passed.
```
