# An explicit key agreement circuit at exponent 813/20

This certificate proves both claims for one instance of Construction 8.6. The reference argument is included in proof.md. I use its general security criterion, Theorem 13.4(b), at the group count below, with the proof extension detailed here. Neither the example scores nor the range theorem supply a premise. A denotes the exponent in the challenge. The paper uses a for the internal bucket dimension.

## Circuit and correctness

Take the exact data below, also in code/protocol/single.py. Call single.instance() to obtain p and G and then circuit.build(p,G,emit) in code/protocol. The sequence of emitted gates and coins, their owners and the returned key wires define the circuit. Treat sequences as mathematical finite sequences with no host storage limit. The historical member(n) selector does not enter this definition. Here r = 8, b = 201, lambda = 14, G = 137008, and the ordered lists of classes and labels give exactly 15 stages. If labels are omitted, each class uses 00, 01, 10, 11 in that order, as in Parameters. The linear forms, sums and tree descriptions are the r = 8 entry in code/protocol/data/blocks.json.

Lemma 10.4 gives Upsilon at most 1/50. The complete multiplicity calculation is included under code/collisions. It uses the same entry of blocks.json. For the fields, the program checks every distinct modulus directly. A listed tuple of exponents specifies a polynomial over F2 with exactly those nonzero coefficients. check_algebra.irreducible squares X modulo the modulus by spacing the bits two apart and eliminating high terms by XOR. For degree d it tests X^(2^d) = X and tests coprimality with X^(2^i) + X for each proper positive divisor i of d. The former polynomial difference is square-free and has as factors precisely the monic irreducibles whose degrees divide d. The latter tests exclude every factor of smaller degree. The fields use the polynomial bases from the paper. The remaining validity checks include the prefix codes, bucket count, dimensions of each sampler field, condenser degree and gcd, and capacity of the output map. They apply to the actual G.

Every coin is an independent uniform input. The messages in Construction 8.6 use the cross-party wires counted in Section 9, so the transcript has the specification used in the uniform transcript lemma. In a successful bucket the equal switch choices lead to the same unit. The label and inverse-bijection tests ensure that both parties use the same row and position. A failed bucket contributes zero on both sides. Starting with the public seed, the parties therefore compute the same compacted strings, hashes and next seeds at each step. This is the induction in Lemma 8.7 and establishes equality of the final 128 bits for every coin assignment, including the fallback cases.

The exact formulas in Section 9 and parameters.nodes include every gate and coin of both parties. Write A = m/d in reduced form. The program verifies N^d <= 2^m < N_next^d for the count N = 1725318112114 and the count N_next with one additional group. The first inequality is the requested size bound. The same power comparison verifies rho^d 2^m <= (S0 q)^d for rho = 25021/25000, using positivity and exact rational arithmetic.

## Additional random cut and extension of the criterion

I extend the proof in Sections 13 and 16–18 by a sixth row. In the three JSON lists in code/monotone the sixth entries, indexed by the row number 6, give all its data. The five original rows and the historical range calculations still refer to the original five choices. The new parameters are depth R = 7, b1 = 1.376, b2 = 0.478, sigma = 0.055, threshold = 1.03, grid denominator = 33, Lambda = 7220549 and c = 131337/1000000. Here the word threshold refers to the type rule in Section 18.

### Certificate for the new cut

Use the Gaussian field in Section 16 with these three field parameters. The generator and conditional densities there need only 0 < 2 b2 < 1 and 0 < b1 < 1 + b2. With the stated positive sigma, check_rules.py tests the grid precision inequality of that section in rational arithmetic for the actual step. The tables in rules.py are defined by the sixth rounds list of rules.json. The program tests oddness and monotonicity, the bounds on the extreme types, the initial independence of the neighbor sum and the last-round additive identity. Thus the argument of Section 18 with this depth and these tables gives a monotone rule. There is no approximation from the choice of the rule.

For clarity, the computation follows both consecutive messages on a directed edge, conditional on the values of the field before independent noise at its endpoints. The initial law uses the conditional type masses. The two forward branches are independent conditional on the field at the root, its parent and its two children. Multiplying the two laws and summing them with the lower grid weights gives the next law as in the displayed recurrence of Section 18. At the final vertex the event that all three edges are positive uses the three incoming message pairs and the independent tie signs. Add the separate lower bound for extreme positive type in that section. All omitted nonnegative terms and all downward rounding in this calculation decrease the resulting lower bound for the event. By symmetry, subtracting twice that lower bound from one bounds the bichromatic probability above. The integer convolution explanation in proof.md applies unchanged. Run the compiled recursion with check_rules.py and argument 6. The corresponding line of expected-rules.txt is

    row 6: R = 7, theta = 1.03, h = 1/33, bichromatic with probability at most 0.1313357

The program checks against c minus 1/1000000 before accepting. No rounded decimal printed in the output is used as a premise.

Now take the finite kernel, the positive sequences p,t and the two edge constants from kernels.json at row 6. The same check_kernels.py gives all four conditions of Lemma 17.3 for this row. In particular the computation checks absolute covariance errors at distances 0 through 16, the inequalities for every possible common ancestor depth, the interval polynomial bounds on the two orientations of Q, and the spectral inequality on the entire interval from -3 to 3. The Bernstein checks split exact rational intervals. The ball has less than 3 times 2^8 vertices and this quantity is at most 200000000 sigma squared. Since the ideal covariance has least eigenvalue at least sigma squared, the relative Frobenius error is at most 0.000002. The divergence and Pinsker argument in Section 17 bounds the increase of the event probability by 0.000001. Consequently the finite rule has bichromatic probability at most c on the tree. Its majority and the symmetry under permuting the three incident edges give the two half-edge bounds in Theorem 13.1. The full proof for arbitrary cubic multigraphs is in Section 17 of proof.md. It gives the disconnected case by independence, treats both incidences of a loop separately on the covering tree, and derives concentration using the shift lemma and heat flow. The theorem statements and proofs there include row 6.

### Numerical hypotheses in the coloring argument

This row has c above the convenient sufficient cutoff 0.13 used in the original statement. Here is why the same conclusion holds under the explicit checks in this instance. In the random-coloring proposition the probability calculations use only the three conclusions just established. The bound on the positive part in Step 4 uses alpha positive, and Step 5 uses 0 < gamma < 1 and 4c < log2(S) when substituting the lower bound on late edges. Indeed N = 2(S-plus - q-prime + u_K + 1), so the two constant losses there are 2c and at most gamma log2(S)/2. They fit in log2(S) since 4c < log2(S) and gamma < 1. Here S > q > 16 and c < 1/4. The case of few subfunctions does not use c.

The time-choice argument in Theorem 13.4 needs the coefficient of u_(j+1) in the surplus inequality to be at least one half after absorbing u_K. It suffices that delta_j + 13 alpha_j + 2c - gamma_j <= 1/2, since u_K <= u_(j+1) and gamma_j <= 2c. For positive intervals the term in u_j has coefficient 0.26 phi_j - gamma_j, which must be nonnegative, and the residual coefficient in u_(j+1) is at least 1/2 - 0.26 (gamma_j + phi_j) because n_j has coefficient gamma_j + phi_j. This is at least 0.248 since gamma_j <= 0.2 and 0.26 phi_j <= 0.2. For empty intervals the loss of gamma_j u_(j+1) must leave at least 0.3 u_(j+1). Both follow from 0 < gamma_j <= 0.26 phi_j <= 0.2. The ceiling and sink losses are unchanged. All these coefficient inequalities are checked separately at every stage by check_criterion, using gamma_j = 4c/3 - 15 alpha_j/4 and phi_j = 2/3 + 9 alpha_j/4. It also checks 0 < alpha_j <= c/6, which implies 0 < gamma_j < 2c, and all of the original entropy and interval conditions. This proves the instance of the criterion needed here, without extrapolating a range theorem or assuming that a larger cutoff holds for arbitrary inputs.

## Security

Use q = 394793484288, S = ceil((4373865857727/1000000000000)q) = 1726773741781 and S-plus = S + ceil((792896258437/125000000000000)q) = 1729277983994. The cut is row 6 with c = 131337/1000000 and Lambda = 7220549. Every entry of inverse_alpha specifies a reciprocal. Every entry of ten_beta is divided by ten, and the 6 increasing vartheta entries are normalized by q with initial entry zero implicit. Each stage specifies its own chi and nu. The program checks S > q plus the first seed length, log2(S) <= 42 and the positive increment at most q/10.

The verification procedure of Step 3 in Section 14 is applied pointwise. In check_ranges.entropies the normalized entropy upper bounds include the multiplicity term, hull exclusions, the following sample length, the first seed and the additive constants. The final required normalized increment is bounded by S1. For the cut, the program uses S0 + S1 + 2/q as an upper bound for S-plus divided by q, and S1 and S0 as lower bounds for the normalized increment and S respectively. The directions are safe because c, gamma and phi are positive and the variance penalty increases with the variance. Positive exponential sums rounded down give lower bounds on exponential denominators. Square roots use upper integer enclosures.

In each interval check_criterion starts with y at K+1 and K equal to zero. It obtains the preceding normalized y by downward rounding from the first inequality of Theorem 13.4, checks monotonicity and checks the second inequality using the minimum with S0. Its minimum initial y is at least S0 + 1/q + 0.26 times the normalized input length. This covers the ceiling in S and all interval choices. The advantage calculation at G includes both overflow contributions, the condenser and hash errors, the tail remainder and twice the statistical distance from ideal bijections. The printed ceiling is at most 1048576 in units of 2^-60. This proves both prediction and distinguishing bounds of 2^-40 by Theorem 13.4(b) for the full transcript and every circuit below S. Since (25021/25000) times 2^(813/20) is at most S0 q and hence S, this covers the entire required gate range.

## Exact verification

Run python3 -B code/protocol/single.py from submission. This is its complete source and standard output. The copies in code/protocol and code/protocol/expected are provided for replay.

```python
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
```

```
irreducible over F2, exponents 21 2 0
irreducible over F2, exponents 22 1 0
irreducible over F2, exponents 151 3 0
irreducible over F2, exponents 172 1 0
irreducible over F2, exponents 252 15 0
irreducible over F2, exponents 308 15 0
irreducible over F2, exponents 313 79 0
irreducible over F2, exponents 367 21 0
irreducible over F2, exponents 377 41 0
irreducible over F2, exponents 401 152 0
irreducible over F2, exponents 433 33 0
irreducible over F2, exponents 439 49 0
A rho 813/20 25021/25000
r b lambda stages 8 201 14 15
groups, public bits per group 137008 2881536
q, initial seed bits, transcript bits 394793484288 1888 394838561808
Alice, Bob, total nodes 1059808705217 665509406897 1725318112114
size at one more group 1725330673517
size powers bracket 2^A.numerator
S0, S1 4373865857727/1000000000000 792896258437/125000000000000
S, S-plus 1726773741781 1729277983994
exact threshold check passed
upper bound on total advantage in units of 2^-60 1042442
cut row, number of intervals 6 6
ceiling of 10^9 Theta_0/q 1989220
floor of 10^9 Xi_K1/q 108463560
floor of 10^9 min y_0/q 4633865938
ceiling of 10^9 required y_0/q bound 4633865859
All checks passed.
```
