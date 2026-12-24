# An explicit key agreement circuit at exponent 67

This certificate proves both claims for one instance of Construction 8.6. The reference argument is included in proof.md. I use its general security criterion, Theorem 13.4(b), at the group count below. Neither the example scores nor the range theorem supply a premise. A denotes the exponent in the challenge. The paper uses a for the internal bucket dimension.

## Circuit and correctness

Take the exact data below, also in code/protocol/single.py. Call single.instance() to obtain p and G and then circuit.build(p,G,emit) in code/protocol. The sequence of emitted gates and coins, their owners and the returned key wires define the circuit. Treat sequences as mathematical finite sequences with no host storage limit. The historical member(n) selector does not enter this definition. Here r = 17, b = 5525, lambda = 25, G = 31201933, and the ordered lists of classes and labels give exactly 52 stages. If labels are omitted, each class uses 00, 01, 10, 11 in that order, as in Parameters. The linear forms, sums and tree descriptions are the r = 17 entry in code/protocol/data/blocks.json.

The program checks linear independence of the top homogeneous polynomials for every non-root vertex. Each column records all multilinear monomials of the prescribed degree, reducing products with repeated variables by discarding their lower-degree terms. With coordinate forms this is simply a test of distinct square-free monomials. The injectivity lemma in Section 10 then gives Upsilon zero. For the fields, the program checks every distinct modulus directly. A listed tuple of exponents specifies a polynomial over F2 with exactly those nonzero coefficients. check_algebra.irreducible squares X modulo the modulus by spacing the bits two apart and eliminating high terms by XOR. For degree d it tests X^(2^d) = X and tests coprimality with X^(2^i) + X for each proper positive divisor i of d. The former polynomial difference is square-free and has as factors precisely the monic irreducibles whose degrees divide d. The latter tests exclude every factor of smaller degree. The fields use the polynomial bases from the paper. The remaining validity checks include the prefix codes, bucket count, dimensions of each sampler field, condenser degree and gcd, and capacity of the output map. They apply to the actual G.

Every coin is an independent uniform input. The messages in Construction 8.6 use the cross-party wires counted in Section 9, so the transcript has the specification used in the uniform transcript lemma. In a successful bucket the equal switch choices lead to the same unit. The label and inverse-bijection tests ensure that both parties use the same row and position. A failed bucket contributes zero on both sides. Starting with the public seed, the parties therefore compute the same compacted strings, hashes and next seeds at each step. This is the induction in Lemma 8.7 and establishes equality of the final 128 bits for every coin assignment, including the fallback cases.

The exact formulas in Section 9 and parameters.nodes include every gate and coin of both parties. Write A = m/d in reduced form. The program verifies N^d <= 2^m < N_next^d for the count N = 147573951556150157767 and the count N_next with one additional group. The first inequality is the requested size bound. The same power comparison verifies rho^d 2^m <= (S0 q)^d for rho = 1226769/1000000, using positivity and exact rational arithmetic.

## Security

Use q = 36152945897635840000, S = ceil((1001518319/200000000)q) = 181039188011490962755 and S-plus = S + ceil((259362001444097/1000000000000000000)q) = 181048564711897073743. The cut is row 4 with c = 6209/50000 and Lambda = 55900000000000. Every entry of inverse_alpha specifies a reciprocal. Every entry of ten_beta is divided by ten, and the 1 increasing vartheta entries are normalized by q with initial entry zero implicit. Each stage specifies its own chi and nu. The program checks S > q plus the first seed length, log2(S) <= 68 and the positive increment at most q/10.

The verification procedure of Step 3 in Section 14 is applied pointwise. In check_ranges.entropies the normalized entropy upper bounds include the multiplicity term, hull exclusions, the following sample length, the first seed and the additive constants. The final required normalized increment is bounded by S1. For the cut, the program uses S0 + S1 + 2/q as an upper bound for S-plus divided by q, and S1 and S0 as lower bounds for the normalized increment and S respectively. The directions are safe because c, gamma and phi are positive and the variance penalty increases with the variance. Positive exponential sums rounded down give lower bounds on exponential denominators. Square roots use upper integer enclosures.

In each interval check_criterion starts with y at K+1 and K equal to zero. It obtains the preceding normalized y by downward rounding from the first inequality of Theorem 13.4, checks monotonicity and checks the second inequality using the minimum with S0. Its minimum initial y is at least S0 + 1/q + 0.26 times the normalized input length. This covers the ceiling in S and all interval choices. The advantage calculation at G includes both overflow contributions, the condenser and hash errors, the tail remainder and twice the statistical distance from ideal bijections. The printed ceiling is at most 1048576 in units of 2^-60. This proves both prediction and distinguishing bounds of 2^-40 by Theorem 13.4(b) for the full transcript and every circuit below S. Since (1226769/1000000) times 2^(67) is at most S0 q and hence S, this covers the entire required gate range.

## Exact verification

Run python3 -B code/protocol/single.py from submission. This is its complete source and standard output. The copies in code/protocol and code/protocol/expected are provided for replay.

```python
"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction("67")
RHO = Fraction("1226769/1000000")
GROUPS = 31201933
DATA = {'S0': '1001518319/200000000',
 'S1': '259362001444097/1000000000000000000',
 'row': 4,
 'vartheta': ['0.003494'],
 'inverse_alpha': [827,
                   776,
                   731,
                   690,
                   654,
                   620,
                   592,
                   568,
                   550,
                   515,
                   483,
                   452,
                   426,
                   404,
                   382,
                   365,
                   346,
                   333,
                   320,
                   310,
                   300,
                   284,
                   267,
                   253,
                   238,
                   228,
                   216,
                   206,
                   197,
                   192,
                   181,
                   178,
                   171,
                   168,
                   162,
                   162,
                   158,
                   152,
                   139,
                   136,
                   124,
                   123,
                   110,
                   110,
                   99,
                   100,
                   87,
                   90,
                   79,
                   78,
                   54,
                   56],
 'ten_beta': [102,
              100,
              98,
              96,
              94,
              93,
              91,
              89,
              87,
              85,
              83,
              82,
              80,
              78,
              76,
              74,
              73,
              71,
              69,
              67,
              66,
              64,
              62,
              60,
              59,
              57,
              55,
              54,
              52,
              50,
              49,
              47,
              45,
              44,
              42,
              40,
              39,
              37,
              36,
              34,
              33,
              31,
              30,
              28,
              27,
              25,
              24,
              22,
              21,
              20,
              19,
              17],
 'r': 17,
 'lambda': 25,
 'g': 1,
 'c0': 0,
 'theta': 28,
 'W': 31,
 'k1': 54,
 'd0': 16,
 'kappa': 13,
 'key_bits': 128,
 'classes': ['000000', '000001', '10000', '10001', '00001', '0100', '0101', '0001', '1001', '101', '001', '011', '11'],
 'stages': [{'sampler_field': [48, 5, 3, 2, 0],
             'mu': 192,
             'f': 7,
             'm': [647, 5],
             'v': [596, 273],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 265},
            {'sampler_field': [48, 5, 3, 2, 0],
             'mu': 192,
             'f': 7,
             'm': [647, 5],
             'v': [596, 273],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 264},
            {'sampler_field': [48, 5, 3, 2, 0],
             'mu': 192,
             'f': 7,
             'm': [647, 5],
             'v': [596, 273],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 264},
            {'sampler_field': [48, 5, 3, 2, 0],
             'mu': 192,
             'f': 7,
             'm': [647, 5],
             'v': [596, 273],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 263},
            {'sampler_field': [48, 5, 3, 2, 0],
             'mu': 192,
             'f': 7,
             'm': [647, 5],
             'v': [596, 273],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 263},
            {'sampler_field': [48, 5, 3, 2, 0],
             'mu': 192,
             'f': 7,
             'm': [647, 5],
             'v': [596, 273],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 262},
            {'sampler_field': [48, 5, 3, 2, 0],
             'mu': 192,
             'f': 7,
             'm': [641, 11],
             'v': [596, 273],
             'eta': 71,
             'log3_C': 12,
             'chi': 33,
             'nu': 259},
            {'sampler_field': [48, 5, 3, 2, 0],
             'mu': 192,
             'f': 7,
             'm': [639, 16],
             'v': [615, 211],
             'eta': 74,
             'log3_C': 14,
             'chi': 33,
             'nu': 257},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [639, 16],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 261},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [641, 11],
             'v': [609, 31],
             'eta': 73,
             'log3_C': 13,
             'chi': 33,
             'nu': 262},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [639, 16],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 260},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [641, 11],
             'v': [609, 31],
             'eta': 73,
             'log3_C': 13,
             'chi': 33,
             'nu': 261},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [639, 16],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 259},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [641, 11],
             'v': [609, 31],
             'eta': 73,
             'log3_C': 13,
             'chi': 33,
             'nu': 259},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [639, 16],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 257},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [641, 11],
             'v': [609, 31],
             'eta': 73,
             'log3_C': 13,
             'chi': 33,
             'nu': 258},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [639, 16],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 256},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [633, 101],
             'v': [615, 211],
             'eta': 74,
             'log3_C': 14,
             'chi': 33,
             'nu': 254},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [625, 133],
             'v': [609, 31],
             'eta': 73,
             'log3_C': 13,
             'chi': 33,
             'nu': 251},
            {'sampler_field': [46, 1, 0],
             'mu': 96,
             'f': 7,
             'm': [620, 9],
             'v': [615, 211],
             'eta': 74,
             'log3_C': 14,
             'chi': 33,
             'nu': 248},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 253},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 252},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 252},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 251},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 250},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 249},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 249},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 248},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 247},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 246},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 245},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 244},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [622, 297],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 243},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [620, 9],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 243},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [614, 45],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 240},
            {'sampler_field': [44, 5, 0],
             'mu': 48,
             'f': 7,
             'm': [607, 105],
             'v': [631, 307],
             'eta': 76,
             'log3_C': 15,
             'chi': 33,
             'nu': 237},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [609, 31],
             'v': [651, 14],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 242},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [609, 31],
             'v': [651, 14],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 242},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [609, 31],
             'v': [651, 14],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 241},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [609, 31],
             'v': [651, 14],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 240},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [609, 31],
             'v': [651, 14],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 239},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [609, 31],
             'v': [651, 14],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 238},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [609, 31],
             'v': [651, 14],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 237},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [609, 31],
             'v': [651, 14],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 236},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [609, 31],
             'v': [651, 14],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 235},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [607, 105],
             'v': [646, 249],
             'eta': 78,
             'log3_C': 16,
             'chi': 33,
             'nu': 235},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 7,
             'm': [599, 30],
             'v': [646, 249],
             'eta': 78,
             'log3_C': 16,
             'chi': 33,
             'nu': 231},
            {'sampler_field': [42, 5, 2, 1, 0],
             'mu': 24,
             'f': 6,
             'm': [676, 31],
             'v': [559, 34],
             'eta': 77,
             'log3_C': 16,
             'chi': 33,
             'nu': 227},
            {'sampler_field': [40, 5, 4, 3, 0],
             'mu': 12,
             'f': 6,
             'm': [671, 15],
             'v': [574, 13],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 232},
            {'sampler_field': [40, 5, 4, 3, 0],
             'mu': 12,
             'f': 6,
             'm': [625, 133],
             'v': [574, 13],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 220},
            {'sampler_field': [40, 5, 4, 3, 0],
             'mu': 12,
             'f': 5,
             'm': [439, 49],
             'v': [492, 7],
             'eta': 79,
             'log3_C': 17,
             'chi': 33,
             'nu': 155},
            {'sampler_field': [40, 5, 4, 3, 0],
             'mu': 12,
             'f': 2,
             'm': [193, 15],
             'v': [255, 52],
             'eta': 79,
             'log3_C': 18,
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
irreducible over F2, exponents 40 5 4 3 0
irreducible over F2, exponents 42 5 2 1 0
irreducible over F2, exponents 44 5 0
irreducible over F2, exponents 46 1 0
irreducible over F2, exponents 48 5 3 2 0
irreducible over F2, exponents 193 15 0
irreducible over F2, exponents 255 52 0
irreducible over F2, exponents 439 49 0
irreducible over F2, exponents 492 7 0
irreducible over F2, exponents 559 34 0
irreducible over F2, exponents 574 13 0
irreducible over F2, exponents 596 273 0
irreducible over F2, exponents 599 30 0
irreducible over F2, exponents 607 105 0
irreducible over F2, exponents 609 31 0
irreducible over F2, exponents 614 45 0
irreducible over F2, exponents 615 211 0
irreducible over F2, exponents 620 9 0
irreducible over F2, exponents 622 297 0
irreducible over F2, exponents 625 133 0
irreducible over F2, exponents 631 307 0
irreducible over F2, exponents 633 101 0
irreducible over F2, exponents 639 16 0
irreducible over F2, exponents 641 11 0
irreducible over F2, exponents 646 249 0
irreducible over F2, exponents 647 5 0
irreducible over F2, exponents 651 14 0
irreducible over F2, exponents 671 15 0
irreducible over F2, exponents 676 31 0
r = 17: 40 sums,  209 formulas,  2762 inner vertices, b =  5525: independent
A rho 67 1226769/1000000
r b lambda stages 17 5525 25 52
groups, public bits per group 31201933 1158676480000
q, initial seed bits, transcript bits 36152945897635840000 3931 36152946237612105899
Alice, Bob, total nodes 91864548346039825509 55709403210110332258 147573951556150157767
size at one more group 147573956285790758205
size powers bracket 2^A.numerator
S0, S1 1001518319/200000000 259362001444097/1000000000000000000
S, S-plus 181039188011490962755 181048564711897073743
exact threshold check passed
upper bound on total advantage in units of 2^-60 405797
cut row, number of intervals 4 1
ceiling of 10^9 Theta_0/q 665454
floor of 10^9 Xi_K1/q 3896659
floor of 10^9 min y_0/q 97686398916
ceiling of 10^9 required y_0/q bound 5267591596
All checks passed.
```
