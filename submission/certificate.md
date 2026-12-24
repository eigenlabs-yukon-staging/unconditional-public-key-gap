# An explicit key agreement circuit at exponent 42

This certificate proves both claims for one instance of Construction 8.6. The reference argument is included in proof.md. I use its general security criterion, Theorem 13.4(b), directly at the group count below. Neither the example scores nor the range theorem supply a premise. A denotes the exponent in the challenge. The paper uses a for the internal bucket dimension.

## Circuit and correctness

Take the exact data below, also in code/protocol/single.py. Call single.instance() to obtain p and G and then circuit.build(p,G,emit) in code/protocol. The sequence of emitted gates and coins, their owners and the returned key wires define the circuit. Treat sequences as mathematical finite sequences with no host storage limit. The historical member(n) selector does not enter this definition. Here r = 8, b = 201, lambda = 24, G = 102297, and the ordered lists of classes and labels give exactly 20 stages. If labels are omitted, each class uses 00, 01, 10, 11 in that order, as in Parameters. The linear forms, sums and tree descriptions are the r = 8 entry in code/protocol/data/blocks.json.

Lemma 10.4 gives Upsilon at most 1/50. The complete multiplicity calculation is included under code/collisions. It uses the same entry of blocks.json. For the fields, the program checks every distinct modulus directly. A listed tuple of exponents specifies a polynomial over F2 with exactly those nonzero coefficients. check_algebra.irreducible squares X modulo the modulus by spacing the bits two apart and eliminating high terms by XOR. For degree d it tests X^(2^d) = X and tests coprimality with X^(2^i) + X for each proper positive divisor i of d. The former polynomial difference is square-free and has as factors precisely the monic irreducibles whose degrees divide d. The latter tests exclude every factor of smaller degree. The fields use the polynomial bases from the paper. The remaining validity checks include the prefix codes, bucket count, dimensions of each sampler field, condenser degree and gcd, and capacity of the output map. They apply to the actual G.

Every coin is an independent uniform input. The messages in Construction 8.6 use the cross-party wires counted in Section 9, so the transcript has the specification used in the uniform transcript lemma. In a successful bucket the equal switch choices lead to the same unit. The label and inverse-bijection tests ensure that both parties use the same row and position. A failed bucket contributes zero on both sides. Starting with the public seed, the parties therefore compute the same compacted strings, hashes and next seeds at each step. This is the induction in Lemma 8.7 and establishes equality of the final 128 bits for every coin assignment, including the fallback cases.

The exact formulas in Section 9 and parameters.nodes include every gate and coin of both parties. Write A = m/d in reduced form. The program verifies N^d <= 2^m < N_next^d for the count N = 4398032529345 and the count N_next with one additional group. The first inequality is the requested size bound. The same power comparison verifies rho^d 2^m <= (S0 q)^d for rho = 52171/50000, using positivity and exact rational arithmetic.

## Security

Use q = 1010648530944, S = ceil((454067958749/100000000000)q) = 4589031154585 and S-plus = S + ceil((3346619733693/500000000000000)q) = 4595795667220. The cut is row 1 with c = 129957/1000000 and Lambda = 24700000. Every entry of inverse_alpha specifies a reciprocal. Every entry of ten_beta is divided by ten, and the 6 increasing vartheta entries are normalized by q with initial entry zero implicit. Each stage specifies its own chi and nu. The program checks S > q plus the first seed length, log2(S) <= 43 and the positive increment at most q/10.

The proof of Step 3 in Section 14 is applied pointwise. In check_ranges.entropies the normalized entropy upper bounds include the multiplicity term, hull exclusions, the following sample length, the first seed and the additive constants. The final required normalized increment is bounded by S1. For the cut, the program uses S0 + S1 + 2/q as an upper bound for S-plus divided by q, and S1 and S0 as lower bounds for the normalized increment and S respectively. The directions are safe because c, gamma and phi are positive and the variance penalty increases with the variance. Positive exponential sums rounded down give lower bounds on exponential denominators. Square roots use upper integer enclosures.

In each interval check_criterion starts with y at K+1 and K equal to zero. It obtains the preceding normalized y by downward rounding from the first inequality of Theorem 13.4, checks monotonicity and checks the second inequality using the minimum with S0. Its minimum initial y is at least S0 + 1/q + 0.26 times the normalized input length. This covers the ceiling in S and all interval choices. The advantage calculation at G includes both overflow contributions, the condenser and hash errors, the tail remainder and twice the statistical distance from ideal bijections. The printed ceiling is at most 1048576 in units of 2^-60. This proves both prediction and distinguishing bounds of 2^-40 by Theorem 13.4(b) for the full transcript and every circuit below S. Since (52171/50000) times 2^(42) is at most S0 q and hence S, this covers the entire required gate range.

## Exact verification

Run python3 -B code/protocol/single.py from submission. This is its complete source and standard output. The copies in code/protocol and code/protocol/expected are provided for replay.

```python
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
```

```
irreducible over F2, exponents 21 2 0
irreducible over F2, exponents 22 1 0
irreducible over F2, exponents 23 5 0
irreducible over F2, exponents 24 7 2 1 0
irreducible over F2, exponents 151 3 0
irreducible over F2, exponents 172 1 0
irreducible over F2, exponents 252 15 0
irreducible over F2, exponents 322 67 0
irreducible over F2, exponents 343 75 0
irreducible over F2, exponents 367 21 0
irreducible over F2, exponents 377 41 0
irreducible over F2, exponents 383 90 0
irreducible over F2, exponents 407 71 0
irreducible over F2, exponents 409 87 0
irreducible over F2, exponents 415 102 0
irreducible over F2, exponents 422 149 0
irreducible over F2, exponents 428 105 0
irreducible over F2, exponents 431 120 0
irreducible over F2, exponents 436 165 0
irreducible over F2, exponents 439 49 0
irreducible over F2, exponents 449 134 0
A rho 42 52171/50000
r b lambda stages 8 201 24 20
groups, public bits per group 102297 9879552
q, initial seed bits, transcript bits 1010648530944 2246 1010711445845
Alice, Bob, total nodes 2703972722404 1694059806941 4398032529345
size at one more group 4398075430164
size powers bracket 2^A.numerator
S0, S1 454067958749/100000000000 3346619733693/500000000000000
S, S-plus 4589031154585 4595795667220
exact threshold check passed
upper bound on total advantage in units of 2^-60 570005
cut row, number of intervals 1 6
ceiling of 10^9 Theta_0/q 2137882
floor of 10^9 Xi_K1/q 74245491
floor of 10^9 min y_0/q 4800679804
ceiling of 10^9 required y_0/q bound 4800679589
All checks passed.
```
