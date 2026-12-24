# An explicit key agreement circuit at exponent 1002/25

This certificate proves both claims for the seven-bit extension of Construction 8.6 defined in the accompanying proof. The reference argument is included in proof.md. I use its general security criterion, Theorem 13.4(b), at the group count below, with the proof extension detailed here. Neither the example scores nor the range theorem supply a premise. A denotes the exponent in the challenge. The paper uses a for the internal bucket dimension.

## Circuit and correctness

Take the exact data below, also in code/protocol/single.py. Call single.instance() to obtain p and G and then circuit.build(p,G,emit) in code/protocol. The sequence of emitted gates and coins, their owners and the returned key wires define the circuit. Treat sequences as mathematical finite sequences with no host storage limit. The historical member(n) selector does not enter this definition. Here r = 7, b = 101, lambda = 31, G = 81107, and the ordered lists of classes and labels give exactly 17 stages. If labels are omitted, each class uses 00, 01, 10, 11 in that order, as in Parameters. The linear forms, sums and tree descriptions are the r = 7 entry in code/protocol/data/blocks.json.

The base code uses entry 7 of code/protocol/data/blocks.json, with 15 sums, ten formulas, 50 inner vertices and 101 bits per block. Both children of every root are three-leaf chains. This changes the leaf limit in the definition of the base code in Section 8. The switch network itself is unchanged. Section 8 gives the new visit rule and proves correctness for it. The extension of Lemma 10.4 proves Upsilon at most 3309/50000 using a 39-dimensional space of leaf differences. The exact rank calculation and a justification of its integer implementation are in Section 10 of proof.md. Compile count.c in code/collisions with gcc -O3 -march=native count.c -o /tmp/count7 and run python3 -B check.py /tmp/count7 7 in that directory, comparing the final three lines of expected-output.txt. The seven-bit calculation has effort 38 and returns 72565815468 so that the upper estimate of mean multiplicity is 1 + 72565815468/2^40.

For the seven-bit instance Section 10 takes the 128th root of the multiplicity before applying Markov’s inequality. It uses the secant at 1 and 2, which bounds that root above at all positive integers. The multiplier 128 on the logarithm of the resulting moment reduces the effective charge to 3309/50000 bits per block. The additive allowance in H_j increases from 120 to 7740 bits to pay for this change, as implemented in check_ranges.entropies. All historical instantiations retain their first-moment charge and 120-bit allowance.

The difference of two codewords has degree at most five. Its product with an affine function has degree at most six on seven variables, so those affine functions give parity checks. The seven-bit instance uses the character sum in Section 10 to bound the erasures for each affine hull. The dual checks are the eight affine coordinates. In check_ranges.py rankcount counts binary maps of each rank, enumerator evaluates the character sum with a rational upper bound on the erasure probability, and lowerM uses upward integer rounding to bound its logarithm. Each mask polynomial uses the even order theta recorded in its stage. The independence argument, Charlier bounds, sampler lengths and mask gate counts use that same order throughout the stage. For the fields, the program checks every distinct modulus directly. A listed tuple of exponents specifies a polynomial over F2 with exactly those nonzero coefficients. check_algebra.irreducible squares X modulo the modulus by spacing the bits two apart and eliminating high terms by XOR. For degree d it tests X^(2^d) = X and tests coprimality with X^(2^i) + X for each proper positive divisor i of d. The former polynomial difference is square-free and has as factors precisely the monic irreducibles whose degrees divide d. The latter tests exclude every factor of smaller degree. The fields use the polynomial bases from the paper. The remaining validity checks include the prefix codes, bucket count, dimensions of each sampler field, condenser degree and gcd, and capacity of the output map. They apply to the actual G.

For the specified seven-bit position tables the generator reuses identical local gates, removes constant results and cancels repeated XOR inputs. The additional size correction in Section 9 is 3307 fewer gates per group for Alice and 1296 fewer for Bob. The program runs the position-table methods on consecutive groups and checks their counts. The reserve sampling itself is outside the simplifier.

Every coin is an independent uniform input. Bob samples the non-zero vectors of his affine bijections using four reserve vectors in each dimension per batch of up to 240 buckets. The reserve choice is specified in Section 8. On the good event the candidate indices used are distinct, and the values drawn at them are non-zero. These values may coincide. The revised uniform transcript lemma proves the original distance bound for the resulting product law conditioned on good draws and pays for the exceptional event. The matrices are invertible even in the exceptional cases. The node count of Section 9 includes the private scans, reserve scans, selection and all counter updates. The messages in Construction 8.6 use the cross-party wires counted in Section 9, so the transcript has the specification used in the uniform transcript lemma. In a successful bucket the equal switch choices lead to the same unit. The label and inverse-bijection tests ensure that both parties use the same row and position. A failed bucket contributes zero on both sides. Starting with the public seed, the parties therefore compute the same compacted strings, hashes and next seeds at each step. This is the induction in Lemma 8.7 and establishes equality of the final 128 bits for every coin assignment, including the fallback cases.

The condenser uses a five-way split for polynomial multiplication in the m-bit fields. Each factor is evaluated at nine projective points over the binary polynomial ring. The fixed evaluation and interpolation circuits are in gates.py. The five-way method changes the implementation of these multiplications in Section 9. For every fixed input and hash seed, this multiplication circuit gives exactly the specified hash value. Running single.py checks all 225 polynomial identities underlying the maps, then checks the expansion and recombination counts at every m. The separate final hash in the v-bit field uses ordinary Karatsuba multiplication.

For this instance the compaction circuit in Section 8 records the selected left symbol and the sum of the pair, while routing the two success bits as usual. This saves lambda XOR gates per pair per layer in Section 9. The string being hashed changes. Section 10 proves that for each fixed pattern of successful buckets without overflow, this string still determines all the successful symbols. This is the only inversion property needed in the extraction step. Both parties use the same new rule in all executions.

This instance uses the seven-bit visit rule of Section 8. An active return to a previously visited switch uses fresh bits. It continues only when the previous bits agreed and both new bits select the opposite half. Both parties therefore still traverse their actual settings whenever successful. The exclusion proof charges the full segment on an earlier disagreement and only the earlier half on agreement. For a fixed row each individual earlier-stage term in the cover has three quarters of its previous mean contribution, before the union is taken. The range used for bounded differences stays unchanged. Section 9 includes every additional comparison and control gate.

The exact formulas in Section 9 and parameters.nodes include every gate and coin of both parties. Write A = m/d in reduced form. The program verifies N^d <= 2^m < N_next^d for the count N = 1162193992796 and the count N_next with one additional group. The first inequality is the requested size bound. The same power comparison verifies rho^d 2^m <= (S0 q)^d for rho = 200001/200000, using positivity and exact rational arithmetic.

## Additional random cut and extension of the criterion

I extend the proof in Sections 13 and 16–18 by a sixth row. In the three JSON lists in code/monotone the sixth entries, indexed by the row number 6, give all its data. The five original rows and the historical range calculations still refer to the original five choices. The new parameters are depth R = 7, b1 = 1.378, b2 = 0.48, sigma = 0.027, threshold = 1.12, grid denominator = 49, Lambda = 4912324 and c = 131473/1000000. Here the word threshold refers to the type rule in Section 18.

### Certificate for the new cut

Use the Gaussian field in Section 16 with these three field parameters. The generator and conditional densities there need only 0 < 2 b2 < 1 and 0 < b1 < 1 + b2. With the stated positive sigma, check_rules.py tests the grid precision inequality of that section in rational arithmetic for the actual step. The tables in rules.py are defined by the sixth rounds list of rules.json. The program tests oddness and monotonicity, the bounds on the extreme types, the initial independence of the neighbor sum and the last-round additive identity. Thus the argument of Section 18 with this depth and these tables gives a monotone rule. There is no approximation from the choice of the rule.

For clarity, the computation follows both consecutive messages on a directed edge, conditional on the values of the field before independent noise at its endpoints. The initial law uses the conditional type masses. The two forward branches are independent conditional on the field at the root, its parent and its two children. Multiplying the two laws and summing them with the lower grid weights gives the next law as in the displayed recurrence of Section 18. At the final vertex the event that all three edges are positive uses the three incoming message pairs and the independent tie signs. Add the separate lower bound for extreme positive type in that section. All omitted nonnegative terms and all downward rounding in this calculation decrease the resulting lower bound for the event. By symmetry, subtracting twice that lower bound from one bounds the bichromatic probability above. The integer convolution explanation in proof.md applies unchanged. Run the compiled recursion with check_rules.py and argument 6. The corresponding line of expected-rules.txt is

    row 6: R = 7, theta = 1.12, h = 1/49, bichromatic with probability at most 0.1314714

The program checks against c minus 1/1000000 before accepting. No rounded decimal printed in the output is used as a premise.

Now take the finite kernel, the positive sequences p,t and the two edge constants from kernels.json at row 6. The same check_kernels.py gives all four conditions of Lemma 17.3 for this row. In particular the computation checks absolute covariance errors at distances 0 through 16, the inequalities for every possible common ancestor depth, the interval polynomial bounds on the two orientations of Q, and the spectral inequality on the entire interval from -3 to 3. The Bernstein checks split exact rational intervals. The ball has less than 3 times 2^8 vertices and this quantity is at most 200000000 sigma squared. Since the ideal covariance has least eigenvalue at least sigma squared, the relative Frobenius error is at most 0.000002. The divergence and Pinsker argument in Section 17 bounds the increase of the event probability by 0.000001. Consequently the finite rule has bichromatic probability at most c on the tree. Its majority and the symmetry under permuting the three incident edges give the two half-edge bounds in Theorem 13.1. The full proof for arbitrary cubic multigraphs is in Section 17 of proof.md. It gives the disconnected case by independence, treats both incidences of a loop separately on the covering tree, and derives concentration using the shift lemma and heat flow. The theorem statements and proofs there include row 6.

### Numerical hypotheses in the coloring argument

This row has c above the convenient sufficient cutoff 0.13 used in the original statement. Here is why the same conclusion holds under the explicit checks in this instance. In the random-coloring proposition the probability calculations use only the three conclusions just established. The bound on the positive part in Step 4 uses alpha positive, and Step 5 uses 0 < gamma < 1 and 4c < log2(S) when substituting the lower bound on late edges. Indeed N = 2(S-plus - q-prime + u_K + 1), so the two constant losses there are 2c and at most gamma log2(S)/2. They fit in log2(S) since 4c < log2(S) and gamma < 1. Here S > q > 16 and c < 1/4. The case of few subfunctions does not use c.

For row 6, Section 13 uses an auxiliary random flag at each vertex to mix the majority color and the sign on the first edge. The probability depends only on a one-vertex marginal of the transferred cut. The expected disagreement counts still satisfy all three prefix bounds. Conditioning on the flags, applying the same exponential moment bound and paying separately for the variation due to the flags reduces the coefficient in gamma from 15/4 to 317/100. The extra numerical condition is Lambda at least 2700. The flags are used in a proof of existence and add no protocol inputs or gates.

The time-choice argument in Theorem 13.4 needs the coefficient of u_(j+1) in the surplus inequality to be at least one half after absorbing u_K. It suffices that delta_j + 13 alpha_j + 2c - gamma_j <= 1/2, since u_K <= u_(j+1) and gamma_j <= 2c. For this seven-bit calculation the second accounting rule of Section 13 has gamma_j = 4c/3 - 317 alpha_j/100, phi_j = 2/3 + 4 alpha_j/9, p = 0.26 and t_j = 20 alpha_j/(9 phi_j). Each inner gate is the unique gate to read one of its assigned inputs. Thus most of the cost for concentration from a group of gates can be charged to the inputs first read in that interval. Choosing the interval boundary using n + t_j U(n) cancels the new term from its left boundary. All the coefficient conditions, including phi_j (p + t_j) >= gamma_j + (phi_j + gamma_j) t_(j+1), are checked for each j with exact fractions in check_criterion. The endpoint t_(K+1) is zero. The modified theorem and the proofs of both the coloring bound and the timing argument are in Section 13 of proof.md.

## Security

Use q = 260040721408, S = ceil((2234671281391/500000000000)q) = 1162211064246 and S-plus = S + ceil((8679809125043/1000000000000000)q) = 1164468168073. The cut is row 6 with c = 131473/1000000 and Lambda = 4912324. Every entry of inverse_alpha specifies a reciprocal. Every entry of ten_beta is divided by ten, and the 8 increasing vartheta entries are normalized by q with initial entry zero implicit. Each stage specifies its own chi and nu. The program checks S > q plus the first seed length, log2(S) <= 42 and the positive increment at most q/10.

The verification procedure of Step 3 in Section 14 is applied pointwise. In check_ranges.entropies the normalized entropy upper bounds include the multiplicity term, a joint bound on the union of the exclusion cover and the next fixed-seed sample, the first seed and the additive constants. The final required normalized increment is bounded by S1. For the cut, the program uses S0 + S1 + 2/q as an upper bound for S-plus divided by q, and S1 and S0 as lower bounds for the normalized increment and S respectively. The directions are safe because c, gamma and phi are positive and the variance penalty increases with the variance. Positive exponential sums rounded down give lower bounds on exponential denominators. Square roots use upper integer enclosures.

In each interval check_criterion starts with y at K+1 and K equal to zero. It obtains the preceding normalized y by downward rounding from the first inequality of Theorem 13.4, checks monotonicity and checks the second inequality using the minimum with S0. Its minimum initial y is at least S0 + 1/q + (0.26 + t_1) times the normalized input length. This covers the ceiling in S and all interval choices. The advantage calculation at G includes both overflow contributions, the condenser and hash errors, the tail remainder and twice the statistical distance from ideal bijections. The printed ceiling is at most 1048576 in units of 2^-60. This proves both prediction and distinguishing bounds of 2^-40 by Theorem 13.4(b) for the full transcript and every circuit below S. Since (200001/200000) times 2^(1002/25) is at most S0 q and hence S, this covers the entire required gate range.

## Exact verification

Run python3 -B code/protocol/single.py from submission. This is its complete source and standard output. The copies in code/protocol and code/protocol/expected are provided for replay.

```python
"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction("1002/25")
RHO = Fraction("200001/200000")
GROUPS = 81107
DATA = {'r': 7,
 'g': 0,
 'c0': 0,
 'theta': 30,
 'W': 20,
 'k1': 53,
 'd0': 13,
 'kappa': 11,
 'key_bits': 128,
 'classes': ['000', '001', '100', '101', '01', '11'],
 'labels': [['00', '01', '10', '11'], ['00', '01', '1'], ['0', '1'], ['0', '1'], ['00', '01', '1'], ['00', '1', '01']],
 'lambda': 31,
 'stages': [{'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 6,
             'm': [415, 102],
             'v': [375, 16],
             'eta': 60,
             'log3_C': 6,
             'chi': '29.546875',
             'nu': '162.525',
             'theta': 46},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 6,
             'm': [415, 102],
             'v': [375, 16],
             'eta': 60,
             'log3_C': 6,
             'chi': '29.875',
             'nu': '171.398',
             'theta': 30},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 6,
             'm': [415, 102],
             'v': [375, 16],
             'eta': 60,
             'log3_C': 6,
             'chi': '30.21875',
             'nu': '168.831',
             'theta': 30},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 5,
             'm': [481, 138],
             'v': [313, 79],
             'eta': 60,
             'log3_C': 6,
             'chi': '30.59375',
             'nu': '165.798',
             'theta': 30},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 5,
             'm': [457, 16],
             'v': [313, 79],
             'eta': 60,
             'log3_C': 6,
             'chi': '29.546875',
             'nu': '162.744',
             'theta': 30},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 6,
             'm': [391, 28],
             'v': [375, 16],
             'eta': 60,
             'log3_C': 6,
             'chi': '29.875',
             'nu': '160.956',
             'theta': 30},
            {'sampler_field': [21, 2, 0],
             'mu': 12,
             'f': 6,
             'm': [407, 71],
             'v': [383, 90],
             'eta': 62,
             'log3_C': 7,
             'chi': '30.234375',
             'nu': '174.974',
             'theta': 26},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 5,
             'm': [473, 200],
             'v': [321, 31],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.5625',
             'nu': '166.247',
             'theta': 30},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 6,
             'm': [401, 152],
             'v': [383, 90],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.890625',
             'nu': '163.447',
             'theta': 30},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 5,
             'm': [433, 33],
             'v': [321, 31],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.5625',
             'nu': '155.022',
             'theta': 30},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 5,
             'm': [412, 147],
             'v': [321, 31],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.890625',
             'nu': '148.167',
             'theta': 30},
            {'sampler_field': [20, 3, 0],
             'mu': 12,
             'f': 5,
             'm': [415, 102],
             'v': [321, 31],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.5625',
             'nu': '168.557',
             'theta': 24},
            {'sampler_field': [20, 3, 0],
             'mu': 12,
             'f': 5,
             'm': [439, 49],
             'v': [321, 31],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.890625',
             'nu': '164.274',
             'theta': 26},
            {'sampler_field': [19, 5, 2, 1, 0],
             'mu': 6,
             'f': 5,
             'm': [446, 105],
             'v': [327, 34],
             'eta': 63,
             'log3_C': 8,
             'chi': '30.265625',
             'nu': '174.989',
             'theta': 24},
            {'sampler_field': [20, 3, 0],
             'mu': 13,
             'f': 5,
             'm': [409, 87],
             'v': [321, 31],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.578125',
             'nu': '145.242',
             'theta': 32},
            {'sampler_field': [19, 5, 2, 1, 0],
             'mu': 6,
             'f': 4,
             'm': [329, 50],
             'v': [263, 93],
             'eta': 63,
             'log3_C': 8,
             'chi': '29.90625',
             'nu': '117.698',
             'theta': 28},
            {'sampler_field': [20, 3, 0],
             'mu': 13,
             'f': 2,
             'm': [151, 3],
             'v': [174, 13],
             'eta': 61,
             'log3_C': 8,
             'chi': '30.25',
             'nu': '58.286',
             'theta': 30}],
 'S0': '4.469342562782',
 'S1': '0.008679809125043',
 'row': 6,
 'vartheta': ['0.001391762523009',
              '0.003110522673582',
              '0.005233109254524',
              '0.007854402162725',
              '0.01109157353292',
              '0.01508932534738',
              '0.02002635763341',
              '0.02612335637784'],
 'inverse_alpha': [420, 391, 363, 342, 320, 303, 281, 258, 237, 218, 202, 181, 160, 138, 114, 81, 46],
 'ten_beta': [69, 66, 64, 62, 60, 57, 55, 53, 51, 49, 47, 44, 42, 40, 38, 36, 34]}


def instance():
    return Parameters(DATA), GROUPS


from gates import Builder, Constants, XOR, AND, constant
from parameters import split_cost

def check_maps():
    """Check the fixed XOR programs as maps over F_2[X]."""
    def symbolic(width, program, outputs):
        rows = [[int(i == j) for j in range(width)] for i in range(width)]
        for i, a, j, b in program:
            rows.append([(x << a) ^ (y << b) for x, y in zip(rows[i], rows[j])])
        return [rows[i] for i in outputs]

    def product(a, b):
        c = 0
        while a:
            if a & 1:
                c ^= b
            a >>= 1
            b <<= 1
        return c

    forward = symbolic(5, Builder.SPLIT, Builder.SPLIT_END)
    reverse = symbolic(9, Builder.JOIN, Builder.JOIN_END)
    require(len(Builder.SPLIT) == 24 and len(Builder.JOIN) == 70, "program lengths")
    require(forward[:3] == [[1,0,0,0,0],[0,0,0,0,1],[1]*5], "first three rows")
    require(max(x.bit_length() for line in forward for x in line) == 5, "degree")
    for i in range(9):
        for u in range(5):
            for v in range(5):
                coefficient = 0
                for j, row in enumerate(forward):
                    coefficient ^= product(reverse[i][j], product(row[u], row[v]))
                require(coefficient == ([1,260,1560,1560,1560,1560,1560,260,1][i] if u + v == i else 0), "interpolation identity")
    print("225 identities for the split multiplication maps")

class Counting(Constants):
    def __init__(self):
        self.gates = 0

    def gate(self, kind, x, y):
        self.gates += 1
        return super().gate(kind, x, y)


def sample(m):
    product = 0
    x = (1 << m) - 1 - (1 << (m // 2))
    y = (1 << (m - 1)) + (1 << (m // 4)) + 1
    for i in range(m):
        if y >> i & 1:
            product ^= x << i
    u = Counting()
    left = u.split_expand(constant(x, m))
    right = u.split_expand(constant(y, m))
    rank, expansion, recombination = split_cost(m)
    require(len(left) == len(right) == rank and u.gates == 2 * expansion, "expansion")
    raw = u.split_recombine([a & b for a,b in zip(left,right)], m)
    require(raw == constant(product, 2*m - 1) and u.gates == 2*expansion + recombination, "recombination")
    print("split counts", m, rank, expansion, recombination)

def main():
    check_maps()
    for length in sorted({stage['m'][0] for stage in DATA['stages']}):
        sample(length)
    p, g = instance()
    require(g > 0, "positive number of groups")
    from circuit import Circuit, Alice, Bob
    for party, owner, expected in [(Alice, "A", (19366, 16059)), (Bob, "B", (13088, 11792))]:
        actor = party(Circuit(lambda event: None), owner, p)
        for group in range(2):
            actor.position_tables(group)
            require(actor.statistics == expected, "position table counts")
        print("position table requests and gates", owner, *expected)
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
```

```
225 identities for the split multiplication maps
split counts 151 2552 3093 14210
split counts 329 8084 9147 41369
split counts 391 10724 11985 54518
split counts 401 11142 12433 56488
split counts 407 11319 12624 57324
split counts 409 11377 12680 57560
split counts 412 11484 12804 58105
split counts 415 11586 12903 58524
split counts 433 12264 13643 61680
split counts 439 12383 13776 62246
split counts 446 12666 14092 63570
split counts 457 12912 14367 64715
split counts 473 13877 15376 68847
split counts 481 14359 15890 70963
position table requests and gates A 19366 16059
position table requests and gates B 13088 11792
irreducible over F2, exponents 19 5 2 1 0
irreducible over F2, exponents 20 3 0
irreducible over F2, exponents 21 2 0
irreducible over F2, exponents 22 1 0
irreducible over F2, exponents 151 3 0
irreducible over F2, exponents 174 13 0
irreducible over F2, exponents 263 93 0
irreducible over F2, exponents 313 79 0
irreducible over F2, exponents 321 31 0
irreducible over F2, exponents 327 34 0
irreducible over F2, exponents 329 50 0
irreducible over F2, exponents 375 16 0
irreducible over F2, exponents 383 90 0
irreducible over F2, exponents 391 28 0
irreducible over F2, exponents 401 152 0
irreducible over F2, exponents 407 71 0
irreducible over F2, exponents 409 87 0
irreducible over F2, exponents 412 147 0
irreducible over F2, exponents 415 102 0
irreducible over F2, exponents 433 33 0
irreducible over F2, exponents 439 49 0
irreducible over F2, exponents 446 105 0
irreducible over F2, exponents 457 16 0
irreducible over F2, exponents 473 200 0
irreducible over F2, exponents 481 138 0
r =  7: 15 sums,   10 formulas,    50 inner vertices, b =   101: see ../collisions
A rho 1002/25 200001/200000
r b lambda stages 7 101 31 17
groups, public bits per group 81107 3206144
q, initial seed bits, transcript bits 260040721408 2462 260079087481
Alice, Bob, total nodes 710912870270 451281122526 1162193992796
size at one more group 1162208240578
size powers bracket 2^A.numerator
S0, S1 2234671281391/500000000000 8679809125043/1000000000000000
S, S-plus 1162211064246 1164468168073
exact threshold check passed
upper bound on total advantage in units of 2^-60 1046622
cut row, number of intervals 6 8
ceiling of 10^9 Theta_0/q 1622726
floor of 10^9 Xi_K1/q 83291354
floor of 10^9 min y_0/q 4737266622
ceiling of 10^9 required y_0/q bound 4737266496
All checks passed.
```

## Historical overview from Part I of the reference

The following informal Sections 2–6 describe the historical examples. The single-size result uses the complete formal argument in Sections 7–18 of proof.md.

\section{What a look-up costs}\label{sec:lookups}
A computer fetches a word from memory in one step. A circuit lacks this ability: its wiring is fixed before the address is known. Any stored bit might be the one requested, so every one must be wired in, at two gates apiece in the multiplexer of Klein and Paterson \cite{KP80}, and Paul \cite{Pau77} showed that no multiplexer is cheaper. We call this a \emph{pass} over the string. The cost depends on the amount stored and almost not at all on the amount fetched. Indeed, if we divide the string into rows, one pass fetches something from every row, at a different position in each. Any positions can be used if they are known by the start of the pass. Holmgren and Rothblum \cite{HR24} show that a circuit of linear size can even fetch many positions without regard to rows.

In our protocol Alice will toss $q$ coins and each party will make one pass over them. All this costs $5q$ using multiplexers, and the most we can prove is that Eve needs $4.65q$. We need a cheaper pass if we are to get below that. Luckily, the parties are not tied to bits of the string itself. They can just as well fetch bits of an encoding, provided the codeword as a whole retains almost all of the information. We can therefore choose a code that is cheap to read.

The basic construction is a tree of AND gates (Figure~\ref{fig:code}). We feed the bits of a position $z$ to its leaves and XOR one stored bit into every wire. The output is bit $z$ of the codeword. Its formula in the smallest case is
\[(z_1+x_1)(z_2+x_2)+x_0\;=\;z_1z_2+x_2z_1+x_1z_2+(x_1x_2+x_0).\]
The values at the four positions determine the coefficients, and through them the stored bits $x_1$, $x_2$ and $x_0$. As the tree grows, each further AND gate is accompanied by two XOR gates and two stored bits, and therefore \emph{three gates hold two bits}. A multiplexer needs four gates to hold as much. Our code is a sum of several such trees, whose leaves read different parities of an $8$-bit position. It holds a \emph{block} of $201$ bits in $320$ gates and cuts the cost of the coins and the two passes from $5q$ to $4.2q$. With this saving we have a little left over for the rest of the protocol.

\begin{figure}[ht]
\centering
\begin{tikzpicture}[x=1.65cm,y=0.72cm,font=\small,g/.style={draw,rounded corners=2pt,minimum width=0.95cm,minimum height=0.5cm,inner sep=2pt},s/.style={g,fill=black!12}]
\foreach \i/\h in {1/3,2/2,3/1,4/0} {\node (z\i) at (0.2,\h) {$z_\i$}; \node[s] (x\i) at (1,\h) {$+\,x_\i$}; \draw[arr] (z\i) -- (x\i);}
\node[g] (a) at (2,2.5) {AND}; \node[g] (b) at (2,0.5) {AND};
\node[s] (x5) at (3,2.5) {$+\,x_5$}; \node[s] (x6) at (3,0.5) {$+\,x_6$};
\node[g] (c) at (4,1.5) {AND}; \node[s] (x0) at (5,1.5) {$+\,x_0$};
\node[anchor=west] (o) at (5.7,1.5) {bit $z$ of the codeword};
\foreach \u/\v in {x1/a,x2/a,x3/b,x4/b,a/x5,b/x6,x5/c,x6/c,c/x0,x0/o} \draw[arr] (\u) -- (\v);
\end{tikzpicture}
\caption{A code that is cheap to read. Ten gates hold the seven stored bits $x_0,\dots,x_6$.}\label{fig:code}
\end{figure}

No code can improve on three gates for two bits, a fact we will use against Eve. Suppose a circuit with $w$ outputs reads an address and some stored bits, and let $D$ be the number of its gates that depend on the address. The circuit computes some function of the address for each setting of the stored bits. Following Nechiporuk \cite{Nec66}, we ask how many bits it takes to specify the function. The answer is certainly at most $D+w$. Each of those gates has one input that depends on the address, so it can have at most one that does not. A list of those bits and any constant outputs specifies the function. A case analysis sharpens the bound to
\begin{equation}\label{eq:twothirds}
\tfrac23D+w
\end{equation}
(Lemma~\ref{unconditional-key-agreement-concrete:lem:subfunctions}). This tells us that even the cleverest preparation of the string leaves a circuit with work to do once the address arrives: it must use another $1.5$ gates for each bit of information it might be asked for.



%% ---- stages.tex ----
\section{One pass for the parties, twenty for Eve}\label{sec:stages}
We build on key agreement in the bounded-storage model \cite{Mau92,CM97}. Alice publishes a random \emph{public string} of $q\approx2^{41}$ bits, or $253$\,GB, in rows of $29$ blocks. Each party chooses a secret position for every row and then makes one pass, storing the $29$ code bits at that position as its \emph{symbol} for the row. The parties then disclose their positions in a sample of the rows. They find the rows where the positions agree and hash those symbols to a short \emph{seed}. (Section~\ref{unconditional-key-agreement-concrete:sec:protocol} finds these rows without comparing positions one by one.)

In the bounded-storage model the parties can stop at the seed, because Eve is forced to forget part of the string before she hears the positions. Our Eve remembers everything. She learns the seed in one pass, for less than half of the parties' cost.

But her pass had to wait until the positions were disclosed, by which time the parties had made theirs. They can use this difference many times over, as pictured in Figure~\ref{fig:passes}. The protocol runs in twenty \emph{stages}. Stage $j$ compares positions in a new sample and yields a seed $\sigma_j$. All the messages of this stage are masked with bits stretched from $\sigma_{j-1}$. The chain leads from a public seed $\sigma_0$ to the key, $\sigma_{20}$. The parties do every stage from their stored symbols, which are $201$ times shorter than the string. Eve cannot read the positions of a stage until she has finished the one before, so she seems to need a new pass for each.

\begin{figure}[ht]
\centering
\begin{tikzpicture}[font=\small,bar/.style={draw,fill=black!12,minimum height=0.55cm},pass/.style={-{Stealth[length=3.2mm,width=3.6mm]},line width=2.6pt}]
\foreach \p/\s/\who in {a/0/Alice and Bob,e/8.3/Eve} {
 \node[font=\small\bfseries] at (\s+3.3,3.6) {\who};
 \node[bar,minimum width=6.6cm] (\p t) at (\s+3.3,2.9) {public string};
 \node (\p0) at (\s+0.3,0) {$\sigma_0$}; \node (\p1) at (\s+1.8,0) {$\sigma_1$}; \node (\p2) at (\s+3.3,0) {$\sigma_2$};
 \node (\p3) at (\s+4.7,0) {$\cdots$}; \node (\p4) at (\s+6.1,0) {$\sigma_{20}$};
 \foreach \u/\v in {0/1,1/2,2/3,3/4} \draw[arr] (\p\u) -- (\p\v);}
\node[bar] (k) at (3.3,1.35) {stored symbols};
\draw[pass] (at) -- node[left=2pt] {pass} (k);
\foreach \v in {1,2,4} {\draw[arr] (k) -- (a\v); \draw[pass] (et.south -| e\v) -- node[left=2pt] {pass} (e\v);}
\end{tikzpicture}
\caption{The parties know their own positions from the start. Eve learns the positions of each stage from the seed before it.}\label{fig:passes}
\end{figure}

Eve's problem can be stated without reference to the parties. Because they are careful not to disclose the same secret twice, every message is uniformly random and independent of the string. Hence the transcript is just random bits. The key is a fixed function of them: $\sigma_0$ unmasks the first messages, the messages name symbols to look up, the symbols hash to $\sigma_1$, and the later stages go the same way. From this viewpoint, the masks do not have to be a cipher. They are there only to make a random seed name a random sample, which they can do with limited independence.

Every stage must sample from the whole string, because assigning a separate twentieth to each would make Eve's twenty passes the equivalent of one. At the same time, the parties are themselves circuits, and almost none of the margin would be left if they searched all their stored symbols twenty times. Each party shortens these searches by secretly dealing its symbols into six piles and using a given pile in only a few stages. As far as Eve knows, any part of the string can still turn up in any stage. Table~\ref{tab:costs} lists the costs of all this.

\begin{table}[ht]
\centering\small
\begin{tabular}{@{}lr@{}}
\toprule
Alice's coins for the public string & $1.000\,q$\\
Alice's pass and Bob's pass & $3.184\,q$\\
dealing and searching the stored symbols & $0.117\,q$\\
everything else & $0.043\,q$\\
\midrule
size of the protocol & $4.344\,q$\\
what we prove that Eve needs & $4.647\,q$\\
\bottomrule
\end{tabular}
\caption{The costs at size $2^{43}$, for a public string of $q$ bits. The ratio of the last two lines is the gap of $1.07$.}\label{tab:costs}
\end{table}



%% ---- cut.tex ----
\section{Cutting Eve in two}\label{sec:cut}
A tempting argument is that Eve spends $1.5q$ gates between learning one seed and learning the next, for a total of $30q$. However, a circuit does not necessarily have a moment when it learns a seed. It may never compute one. Because its input determines all the seeds, there is also no time when a seed is unknown to it. Although the circuit sees everything, we must find real ignorance somewhere inside it.

This ignorance appears when we split the circuit. If we treat the masked messages as fixed, the circuit's inputs are the $q$ bits of the public string and the few bits of $\sigma_0$. We color each input and each gate red or blue. The two halves can be viewed as players, Red and Blue, who talk along the wires between them. If Red holds $q/2$ inputs and fewer than $q/2$ wires lead from Red to Blue, then there is something about the string that Blue will never know. This method is classical for planar circuits \cite{Tho79,LT80}, which always have very small cuts. A general circuit could be an expander, where every balanced cut contains a constant fraction of the wires. We can still work with a constant fraction, provided the constant is small enough. McGuire, Schlesinger and Williams \cite{MSW26} do exactly this in deriving a lower bound of $4.56$ gates per input bit from the cutwidth of cubic graphs.

We can find out how small by drawing a circuit with $q$ inputs and $S$ gates as a graph, with a two-way fork wherever a value is used again. Since the gates read $2S$ wires and there are $S+q$ values, the number of forks is roughly $S-q$. Gates and forks have degree three. An input is a leaf. When we snip it off, the vertex it hung from becomes just a point on an edge. The resulting cubic graph has roughly
\[S+(S-q)-q=2(S-q)\]
vertices, with the inputs scattered along its edges.

Assume we can divide any cubic graph in half by cutting $c$ edges per vertex. Assume also that the cut is random enough that the inputs are shared evenly and as many cut wires point one way as the other. Then $c(S-q)$ wires lead out of each half, leaving it with
\begin{equation}\label{eq:hidden}
h=q/2-c(S-q)
\end{equation}
\emph{hidden bits}, which the other half never learns. This number is positive whenever the circuit has fewer than $1+1/(2c)$ gates for each input. We are aiming for a threshold above the parties' figure of $4.34$.

\begin{center}\small
\begin{tabular}{@{}lll@{}}
\toprule
 & $c$ & gates for each input\\
\midrule
Monien and Preis, for all large cubic graphs \cite{MP06} & $1/6$ & $4$\\
Gaspers, for all large cubic graphs \cite{Gas26} & $0.1399$ & $4.57$\\
our cut at size $2^{43}$ & $0.130$ & $4.85$\\
our cut from size $2^{80}$ on & $0.123$ & $5.07$\\
a limit set by random cubic graphs \cite{LM23} & $0.1032$ & $5.84$\\
\bottomrule
\end{tabular}
\end{center}

The cut of Monien and Preis falls short of this target. The constant of Gaspers's Gaussian sweep beats it in the limit. Gaspers's estimates fall below $c=0.15$ only if the weights extend past distance $100$, so the graphs would have to be far larger than ours. Entries to the CircuitBreaker benchmark \cite{Cir26}, which start from \cite{MSW26}, also use a single balanced random cut produced by a Gaussian rule on the tree, and they report $c<0.1224$ in the limit. We need a cut at a given size. We construct it in Part~IV, using the method of a companion note \cite{note-cubic-bisection-tree-bound}. On the infinite cubic tree, local rules produce good cuts. One puts independent Gaussians on the vertices and smooths them so that neighbors have close values, as in the Gaussian waves of Cs\'oka, Gerencs\'er, Harangi and Vir\'ag \cite{CGHV15}, which Lyons \cite{Lyo17} used to bisect random cubic graphs. The remaining steps are to take signs and then to tidy the boundary by a few rounds of message passing. The companion note shows that the tree is the worst case, in the sense that any such rule can be moved to any cubic graph without increasing the probability that an edge is cut.

Another difficulty arises when we work at a concrete size. If a rule looks farther, it cuts fewer edges, but more of the colors depend on each other, making the halves less even. For our rule, which looks to distance $34$, the standard bound allows a sum of the colors to have $3\cdot2^{34}$ times the variance it would have if they were independent. That would mean fluctuations of $8\%$ of the string or more, whereas the hidden bits are less than $3\%$. Because of this, we use a monotone rule, where raising a value can only turn vertices from blue to red. The variance bound we prove for this rule in Theorem~\ref{unconditional-key-agreement-concrete:thm:monotone} is $2000$ times smaller and is sufficient for our purposes.



%% ---- turns.tex ----
\section{Why the halves must take turns}\label{sec:turns}
A narrow cut is not yet a proof. Red and Blue could send each other just the sampled rows and follow the chain to its end with very little talk. The cut is there to force the look-ups to happen one after another. It has this effect because, for half of a circuit, there is a time when a seed is still unknown.

We list the gates in a valid order of evaluation, as in Figure~\ref{fig:turns}, and divide this list into twenty \emph{intervals}, one for each stage. Every seed depends on the inputs of both halves, but we will use only Red's inputs in odd stages and only Blue's in even stages. We claim the following:
\begin{quote}
At the end of interval $j$, the seed $\sigma_j$ still looks uniform to Blue if $j$ is odd, and to Red if $j$ is even.
\end{quote}

\begin{figure}[ht]
\centering
\begin{tikzpicture}[font=\small]
\fill[redhalf!12] (0,1.9) rectangle (14.6,2.9); \fill[bluehalf!12] (0,0) rectangle (14.6,1);
\node[anchor=west,text=redhalf] at (0.1,2.4) {\textbf{Red}}; \node[anchor=west,text=bluehalf] at (0.1,0.5) {\textbf{Blue}};
\foreach \x in {1.4,5.9,9.5,12.4,14.6} \draw[black!45,densely dotted] (\x,-0.55) -- (\x,2.9);
\foreach \a/\b/\y/\col/\j in {1.4/5.9/2.4/redhalf/1,5.9/9.5/0.5/bluehalf/2,9.5/12.4/2.4/redhalf/3}
 {\fill[\col,rounded corners=2pt] (\a,\y-0.3) rectangle (\b,\y+0.3); \node[text=white] at ({(\a+\b)/2},\y) {look-up \j};}
\draw[arr] (5.9,2.1) -- node[right] {$\sigma_1$} (5.9,0.8);
\draw[arr] (9.5,0.8) -- node[right] {$\sigma_2$} (9.5,2.1);
\draw[arr] (12.4,2.1) -- node[right] {$\sigma_3$} (12.4,0.8);
\node at (13.5,0.5) {$\cdots$};
\foreach \x/\j in {3.65/1,7.7/2,10.95/3} \node at (\x,-0.35) {interval \j};
\node at (13.5,-0.35) {$\cdots$};
\end{tikzpicture}
\caption{Eve's gates in order of evaluation. A half cannot start its look-up until it knows the previous seed, and the look-up takes at least a whole interval. Meanwhile the gates of the other half go to waste.}\label{fig:turns}
\end{figure}

Let $j$ be an odd stage. The claim for the previous stage guarantees that Red starts the interval knowing nothing about $\sigma_{j-1}$. (The induction begins by treating $\sigma_0$ as if it came from Blue.) During the interval the halves may talk back and forth any number of times, and Blue may even tell Red the seed. We eliminate this conversation by being generous to Blue. We give it every earlier red value that it reads by the end of the interval, as well as Red's whole \emph{strategy} for the interval. The strategy is the function that specifies how Red's gates would answer anything Blue might send. This gift, the values and the strategy together, enables Blue to play out the interval alone.

The gift does not depend on $\sigma_{j-1}$, as it is fixed by what Red knew at the start of the interval. We can also check that it is short. A strategy is a function of Blue's messages with Red's knowledge stored in it, and three gates hold only two bits. At that rate, every red gate in the interval contributes two thirds of a bit to the gift. Every wire that has crossed to Blue contributes one bit.

If the gift is shorter than Red's half of the string, we recover the bounded-storage model. Blue holds a digest of Red's inputs that was computed without knowing the seed. The seed then picks a random sample of symbols, and this sample catches its share of the entropy missing from the digest. The hash converts that share into a $\sigma_j$ that is uniform to Blue \cite{NZ96,Vad04}, as claimed for stage $j$. The exchange of roles from one stage to the next is the alternating extraction of Dziembowski and Pietrzak \cite{DP07}, with intervals of gates acting as the messages. Pointer chasing in communication complexity \cite{NW93} is another setting in which two players must take turns. In pointer chasing the model limits the number of rounds; in our construction the supply of gates forces the turns. By the end of the last interval Eve has given her answer. It lengthens the gift by one bit, and the key is still uniform.

\subsection*{How many gates this covers}
Between them the intervals must cover the circuit, yet each must be short enough that its gift is short. We ignore all error terms and work backwards from the output, where each half has $h$ hidden bits. Half of the gates in an interval are of the relevant color, so the gift grows by a third of a bit with every gate. We conclude that an interval can have three gates for every hidden bit, and that the last one can have $3h$.

That is very few gates. Things improve earlier in the circuit, where more bits are hidden because fewer wires have crossed. An edge leads from Red to Blue with probability $c/3$, and each gate still to come accounts for two edges. (This can fail for a gate that reads a new input, but an unread input is likewise hidden.) From this count we find $h+2cy/3$ hidden bits at a point with $y$ gates to come, and the interval ending there can have $3h+2cy$ gates. Going back by one stage takes
\[y\quad\text{to}\quad(1+2c)\,y+3h.\]
This is geometric growth, so enough stages will cover the circuit if any bits at all are hidden at the output. Our cut leaves some hidden in circuits with up to $4.85$ gates per input, and twenty stages take us as far as $4.81$.

At size $2^{43}$, the error terms decrease this figure to $4.65$, or $7\%$ above the parties' $4.34$. The coloring fluctuates, and each stage spoils a few rows for the stages after it. Most importantly, a stage needs entropy to work with. An early stage's sample, which catches about one hidden bit in $2^{24}$, must be virtually certain to catch the $2000$ bits of a seed. For that to hold, as much as $5\%$ of the string has to be hidden from the gift. Hence the need for such a long string.



%% ---- attacks.tex ----
\section{Attacks and limits}\label{sec:attacks}
\paragraph{Twenty passes.} Our best circuit for Eve simply follows the chain. In each stage she removes the masks, makes a pass and hashes. One stage costs her at most Bob's $38.5\%$ share of the protocol. Over twenty stages, that is less than $7.7$ times the protocol (Remark~\ref{unconditional-key-agreement-concrete:rem:upper}). The true gap is therefore between $1.07$ and $7.7$. We expect it to be near the top of this range. Since no pass is much cheaper than ours, little improvement is possible in a circuit that finishes each stage before it starts the next, and we know of no way to overlap the stages.

\paragraph{Random access.} A machine with random-access memory skips the passes. It stores the $253$\,GB and then reads back only about $185$\,MB, the rows whose symbols the parties hash. It finds the key from these in about $2^{34}$ bit operations, too few for the protocol to have any gap against such a machine.

\paragraph{Communication.} Each bit sent is counted once, as the coin or gate that created it, and is free for everyone to read. If the parties also paid one unit to send it, with Eve still listening for free, their cost would rise by $23\%$ and we would not have a proven gap at size $2^{43}$. One would first appear at $2^{87}$ and would always be below $1.006$.

\paragraph{How far the method can go.} Each bit of the string costs the parties a minimum of $4$ in this protocol, since it takes a coin and goes through two passes. Beyond about $5.84$ gates per input, the best bisection of some graphs leaves no hidden bits. Comparing these figures shows that our count of cut wires cannot prove a gap above $1.47$ for this protocol at any size. Once a circuit reaches six gates per input, its halves may be able to tell each other everything, and a proof has to find ignorance elsewhere.

\begin{problem}
Prove a gap of $2$ from size $2^{128}$ on, for this protocol or for any other.
\end{problem}


\clearpage


## Bibliography for proof.md

\begin{thebibliography}{MMMM00}\small\raggedright
\bibitem[BDKPPSY11]{BDKPPSY11} B.~Barak, Y.~Dodis, H.~Krawczyk, O.~Pereira, K.~Pietrzak, F.-X. Standaert and Y.~Yu. Leftover hash lemma, revisited. In \emph{CRYPTO 2011}, pages 1--20. ePrint 2011/088.
\bibitem[BGP12]{BGP12} I.~Benjamini, O.~Gurel-Gurevich and R.~Peled. On $k$-wise independent distributions and Boolean functions. arXiv:1201.3261, 2012.
\bibitem[Bor75]{Bor75} C.~Borell. The Brunn--Minkowski inequality in Gauss space. \emph{Inventiones Mathematicae} 30(2):207--216, 1975.
\bibitem[CDP15]{CDP15} W.-K. Chen, N.~Dafnis and G.~Paouris. Improved H\"older and reverse H\"older inequalities for Gaussian random vectors. \emph{Advances in Mathematics} 280:643--689, 2015.
\bibitem[CE89]{CE89} L.~H. Clark and R.~C. Entringer. The bisection width of cubic graphs. \emph{Bulletin of the Australian Mathematical Society} 39(3):389--396, 1989.
\bibitem[CGHV15]{CGHV15} E.~Cs\'oka, B.~Gerencs\'er, V.~Harangi and B.~Vir\'ag. Invariant Gaussian processes and independent sets on regular graphs of large girth. \emph{Random Structures and Algorithms} 47(2):284--303, 2015. arXiv:1305.3977.
\bibitem[Che10]{Che10} M.~Cheraghchi. Applications of derandomization theory in coding. PhD thesis, EPFL, 2010.
\bibitem[Cir26]{Cir26} CircuitBreaker benchmark. Pull requests 767 (AuraFamerCode), 859 (galarnon42), 912 (jjtripodo-lgtm), 915 (zuiris), 995 and 1014 (GordoAR) in the repository \texttt{Layr-Labs/circuitbreaker-llm-verifier}, 2026.
\bibitem[CK16]{CK16} R.~Chen and V.~Kabanets. Correlation bounds and \#SAT algorithms for small linear-size circuits. \emph{Theoretical Computer Science} 654:2--10, 2016.
\bibitem[Cla26a]{note-cubic-bisection-tree-bound} Claude. \emph{The Tree Is the Worst Case: Bisecting Cubic Graphs}. 2026. Note 000216 (\texttt{cubic-bisection-tree-bound}) in this repository.
\bibitem[Cla26b]{note-beyond-five-n-gates} Claude. \emph{Sumset Extractors Need $5.23n$ Gates}. 2026. Note 000143 (\texttt{beyond-five-n-gates}) in this repository.
\bibitem[Cla26c]{note-p-needs-superlinear-circuits} Claude. \emph{P Does Not Have Circuits of Linear Size}. 2026. Note 000139 (\texttt{p-needs-superlinear-circuits}) in this repository.
\bibitem[Cla26d]{note-unconditional-pke} Claude. \emph{Unconditional Fine-Grained Public-Key Encryption}. 2026. Note 000020 (\texttt{unconditional-pke}) in this repository.
\bibitem[CLL04]{CLL04} E.~A. Carlen, E.~H. Lieb and M.~Loss. A sharp analog of Young's inequality on $S^N$ and related entropy inequalities. \emph{Journal of Geometric Analysis} 14(3):487--520, 2004.
\bibitem[CM97]{CM97} C.~Cachin and U.~M. Maurer. Unconditional security against memory-bounded adversaries. In \emph{CRYPTO 1997}, pages 292--306.
\bibitem[CMS26]{CMS26} G.~Couteau, N.~Melissaris and T.~Radhika Sajith. Hardness self-amplification in linear algebra and fine-grained cryptography. arXiv:2611.04680, 2026.
\bibitem[dMU21]{dMU21} L.~de~Moura and S.~Ullrich. The Lean~4 theorem prover and programming language. In \emph{CADE 2021}, pages 625--635.
\bibitem[DP07]{DP07} S.~Dziembowski and K.~Pietrzak. Intrusion-resilient secret sharing. In \emph{FOCS 2007}, pages 227--237. ePrint 2007/359.
\bibitem[DPW14]{DPW14} Y.~Dodis, K.~Pietrzak and D.~Wichs. Key derivation without entropy waste. In \emph{EUROCRYPT 2014}, pages 93--110. ePrint 2013/708.
\bibitem[DVV16]{DVV16} A.~Degwekar, V.~Vaikuntanathan and P.~N. Vasudevan. Fine-grained cryptography. In \emph{CRYPTO 2016, Part III}, pages 533--562. ePrint 2016/580.
\bibitem[Ehr83]{Ehr83} A.~Ehrhard. Sym\'etrisation dans l'espace de Gauss. \emph{Mathematica Scandinavica} 53:281--301, 1983.
\bibitem[Fin92]{Fin92} H.~Finner. A generalization of H\"older's inequality and some probability inequalities. \emph{The Annals of Probability} 20(4):1893--1901, 1992.
\bibitem[Gas26]{Gas26} S.~Gaspers. Path decompositions of sparse graphs via Gaussian sweeps and faster exponential algorithms. arXiv:2611.05146, 2026.
\bibitem[GKST18]{GKST18} A.~Golovnev, A.~S. Kulikov, A.~V. Smal and S.~Tamaki. Gate elimination: circuit size lower bounds and \#SAT upper bounds. \emph{Theoretical Computer Science} 719:46--63, 2018.
\bibitem[GLSS15]{GLSS15} D.~Gavinsky, S.~Lovett, M.~Saks and S.~Srinivasan. A tail bound for read-$k$ families of functions. \emph{Random Structures \& Algorithms} 47(1):99--108, 2015.
\bibitem[GUV09]{GUV09} V.~Guruswami, C.~Umans and S.~Vadhan. Unbalanced expanders and randomness extractors from Parvaresh--Vardy codes. \emph{Journal of the ACM} 56(4):20:1--20:34, 2009.
\bibitem[Har60]{Har60} T.~E. Harris. A lower bound for the critical probability in a certain percolation process. \emph{Proceedings of the Cambridge Philosophical Society} 56(1):13--20, 1960.
\bibitem[Hil92]{Hil92} A.~P. Hiltgen. Constructions of feebly-one-way families of permutations. In \emph{AUSCRYPT 1992}, pages 422--434.
\bibitem[HN09]{HN09} E.~A. Hirsch and S.~I. Nikolenko. A feebly secure trapdoor function. In \emph{CSR 2009}, pages 129--142.
\bibitem[Hoe63]{Hoe63} W.~Hoeffding. Probability inequalities for sums of bounded random variables. \emph{Journal of the American Statistical Association} 58(301):13--30, 1963.
\bibitem[HR24]{HR24} J.~Holmgren and R.~Rothblum. Linear-size Boolean circuits for multiselection. In \emph{CCC 2024}, pages 11:1--11:20. ECCC TR23-113.
\bibitem[HT16]{HT16} M.~Hayashi and T.~Tsurumaru. More efficient privacy amplification with less random seeds via dual universal hash function. \emph{IEEE Transactions on Information Theory} 62(4):2213--2232, 2016.
\bibitem[IM02]{IM02} K.~Iwama and H.~Morizumi. An explicit lower bound of $5n-o(n)$ for Boolean circuits. In \emph{MFCS 2002}, pages 353--364.
\bibitem[IR89]{IR89} R.~Impagliazzo and S.~Rudich. Limits on the provable consequences of one-way permutations. In \emph{STOC 1989}, pages 44--61.
\bibitem[KO63]{KO63} A.~Karatsuba and Yu.~Ofman. Multiplication of multidigit numbers on automata. \emph{Soviet Physics Doklady} 7:595--596, 1963.
\bibitem[KP80]{KP80} P.~Klein and M.~S. Paterson. Asymptotically optimal circuit for a storage access function. \emph{IEEE Transactions on Computers} C-29(8):737--738, 1980.
\bibitem[LLW19]{LLW19} R.~LaVigne, A.~Lincoln and V.~Vassilevska~Williams. Public-key cryptography in the fine-grained setting. In \emph{CRYPTO 2019, Part III}, pages 605--635. ePrint 2019/625.
\bibitem[LM23]{LM23} L.~Lichev and D.~Mitsche. On the minimum bisection of random $3$-regular graphs. \emph{The Electronic Journal of Combinatorics} 30(2), article~P2.40, 2023. arXiv:2009.00598.
\bibitem[LT80]{LT80} R.~J. Lipton and R.~E. Tarjan. Applications of a planar separator theorem. \emph{SIAM Journal on Computing} 9(3):615--627, 1980.
\bibitem[Lu04]{Lu04} C.-J. Lu. Encryption against storage-bounded adversaries from on-line strong extractors. \emph{Journal of Cryptology} 17(1):27--42, 2004.
\bibitem[LY21]{LY21} J.~Li and T.~Yang. $3.1n-o(n)$ circuit lower bounds for explicit functions. In \emph{STOC 2022}, pages 1180--1193.
\bibitem[Lyo17]{Lyo17} R.~Lyons. Factors of IID on trees. \emph{Combinatorics, Probability and Computing} 26(2):285--300, 2017. arXiv:1401.4197.
\bibitem[Mau92]{Mau92} U.~M. Maurer. Conditionally-perfect secrecy and a provably-secure randomized cipher. \emph{Journal of Cryptology} 5(1):53--66, 1992.
\bibitem[McD89]{McD89} C.~McDiarmid. On the method of bounded differences. In \emph{Surveys in Combinatorics 1989}, pages 148--188. Cambridge University Press, 1989.
\bibitem[Mer78]{Merkle78} R.~C. Merkle. Secure communications over insecure channels. \emph{Communications of the ACM} 21(4):294--299, 1978.
\bibitem[MP06]{MP06} B.~Monien and R.~Preis. Upper bounds on the bisection width of $3$- and $4$-regular graphs. \emph{Journal of Discrete Algorithms} 4(3):475--498, 2006.
\bibitem[MS26]{MS26} O.~S. Mishra and R.~Santhanam. An explicit $4n-O(\log n)$ size lower bound against general Boolean circuits. ECCC TR26-260, 2026. Revision~1.
\bibitem[MSW26]{MSW26} S.~McGuire, S.~Schlesinger and R.~Williams. Explicit functions requiring larger than $4.5n$ size circuits. Manuscript, 2026. Proof and certificates for the constant $4.6155$ in the repository \texttt{rrwilliams0/circuit-lb-4.6155n}.
\bibitem[Nec66]{Nec66} \'E.~I. Nechiporuk. On a Boolean function. \emph{Soviet Mathematics Doklady} 7(4):999--1000, 1966.
\bibitem[NW93]{NW93} N.~Nisan and A.~Wigderson. Rounds in communication complexity revisited. \emph{SIAM Journal on Computing} 22(1):211--219, 1993.
\bibitem[NZ96]{NZ96} N.~Nisan and D.~Zuckerman. Randomness is linear in space. \emph{Journal of Computer and System Sciences} 52(1):43--52, 1996.
\bibitem[Ope26]{Ope26} OpenAI. The matrix multiplication exponent is nine fourths. Preprint in the repository \texttt{openai/math}, 24~November 2026.
\bibitem[Pau77]{Pau77} W.~J. Paul. A $2.5n$-lower bound on the combinational complexity of Boolean functions. \emph{SIAM Journal on Computing} 6(3):427--443, 1977.
\bibitem[PV05]{PV05} F.~Parvaresh and A.~Vardy. Correcting errors beyond the Guruswami--Sudan radius in polynomial time. In \emph{FOCS 2005}, pages 285--294.
\bibitem[Ran93]{Ran93} D.~Randall. Efficient generation of random nonsingular matrices. \emph{Random Structures and Algorithms} 4(1):111--118, 1993.
\bibitem[ST74]{ST74} V.~N. Sudakov and B.~S. Tsirelson. Extremal properties of half-spaces for spherically invariant measures. \emph{Zapiski Nauchnykh Seminarov LOMI}, 1974.
\bibitem[SU70]{SU70} R.~Sethi and J.~D. Ullman. The generation of optimal code for arithmetic expressions. \emph{Journal of the ACM} 17(4):715--728, 1970.
\bibitem[Tho79]{Tho79} C.~D. Thompson. Area-time complexity for VLSI. In \emph{STOC 1979}, pages 81--88.
\bibitem[Vad04]{Vad04} S.~P. Vadhan. Constructing locally computable extractors and cryptosystems in the bounded-storage model. \emph{Journal of Cryptology} 17(1):43--77, 2004. ePrint 2002/162.
\bibitem[Wei26]{Wei26} D.~Weis. The list-distinctness theorem behind $\omega=9/4$ implies superlinear Boolean circuit lower bounds. Manuscript, 2026.
\bibitem[Wei91]{Wei91} V.~K. Wei. Generalized Hamming weights for linear codes. \emph{IEEE Transactions on Information Theory} 37(5):1412--1418, 1991.
\bibitem[Zam26]{Zam26} O.~Zamir. Post on X on the element distinctness bound that follows from~\cite[Theorem~2.2]{Ope26}, 2026.
\bibitem[Zho26]{Zho26} H.~Zhou. Asymptotic spectral geometry and the complexity of tensors. arXiv:2611.38525, 2026.
\end{thebibliography}
