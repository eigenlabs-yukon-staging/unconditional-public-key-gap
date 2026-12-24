# Public probe key agreement at exponent 200

We prove both claims for the explicit protocol Pi200 with gap 127263/100000. All references to the paper refer to the full reproduction in proof.md. We use its Construction 8.6 with the two changes below. We replace Section 8's base code and add its public affine coefficients to the transcript. We prove the replacements for the relevant parts of Section 10 here, and apply the alternating extraction and circuit coloring arguments of Sections 11–13. We need no claim about the historical numerical ranges.

## Exact circuit

Use p, Gamma from instance() in code/protocol/verify.py. Run build(p, Gamma, emit) in code/protocol/circuit.py in the mathematical sense of finite arrays and loops. The display of nodes, including their owners, is as in gates.py. Each coin is independent and fair. Gamma is the floor of (2^200 minus the intercept) divided by the slope of the affine function obtained by replacing the group-dependent ceilings in the size count by their arguments plus one. The exact check uses the actual ceilings and has no need of an optimality assertion about Gamma.

Take r = 71, λ = 2097152, g = c0 = 0. Classes are all 32 five-bit strings in lexicographic order, each with the four labels 00,01,10,11 in order. Thus K = 128 stages. Take θ = 24, W = 200, k1 = 65, d0 = 1 and κ = 0. At each stage set μ = 1, f = 7, η = 270, and use the least power C of three at least 2^200. Let w be the least integer of the form 2·3^j for j≥0 with w≥200 and take m = v the least of this form at least max(10·200,24w). These are the field degrees, distinct from the selector length m below. The key has 128 bits.

For degree D = 2·3^j the polynomial X^D + X^(D/2) + 1 is the cyclotomic polynomial of index 3^(j+1). The valuation of 4−1 at 3 is one. Cubing a number congruent to 1 modulo 3 increases the valuation of its difference from 1 by exactly one, by the binomial theorem. Thus the order of 4 modulo 3^(j+1) is 3^j. The order of 2 is even by reduction modulo 3, hence is 2·3^j. The Frobenius orbit of a primitive root of this index has size D. This proves irreducibility, and all fields use the polynomial basis in increasing degree order. The conditions of the valid-parameters definition in Section 8 apart from the replaced base code are checked by check_valid in check_ranges.py and these field facts.

Use F = 128 trees, height d = 8, B = 256 leaves per tree, t = 55 trial bits and m = 16 selector bits. For each row the coefficient coins come after the original public data, before the initial seed, in row-major order. Each position is read with the trial in its low bits. Number trees f = 0,...,F−1 and use heap labels 1,...,2B−1, with children 2v and 2v+1 of an internal node v. In each block store x0 first, then in tree order the bits of labels 2,...,2B−1 in order. Selector 2Bf+v chooses the subtree at v≥2. Within a row the coefficient order is by tree, leaf, first then second map, with the constant term first and the t linear terms in trial bit order. See forest.py for both loops. For this section t denotes the trial length, distinct from the paper's full public data string. All variables of this section are local to the code.

## Public random probes on balanced trees

This construction changes the base code and adds public coins to Construction 8.6 in note 000088. All randomness specified here is part of the protocol circuit. No code is selected by an existence argument. Take g = c0 = 0. Write F for the number of trees per block and B = 2^d for the number of leaves in each tree. Use full balanced trees of height d, in which every non-root node carries one bit of the block. The block also has one bit x0. Thus b = 2F(B−1)+1. A leaf outputs the XOR of its block bit and an external value. An internal node outputs the AND of its children, XOR its block bit if it has one. The block output is x0 XOR the F root outputs.

## Positions and the extra public string

Write a position of r bits as (i,s), with a t-bit trial i and a selector of m = r−t bits. The selector has codes for the b−1 non-root vertices in all formulas. The unused codes, including zero, give the baseline. For each row, Alice publishes independent uniform coefficients of two affine maps from t bits to one bit per leaf, called A and B' here. Use these same maps on all λ blocks of this row. Different rows have independent maps. In the baseline the input to leaf w is A_w(i). If s selects vertex v, change all inputs inside its subtree to B'_w(i), leaving all others at A_w(i).

The extra public bits per row are 2(t+1)FB. Each party decodes the selector once, propagates a selected flag by an OR at each non-root vertex, evaluates the two affine maps with 4t gates per leaf, and chooses between their values using three gates per leaf. This costs decoder_gates(m) + b−1 + (4t+3)FB gates per row per party. Each block costs 3F(B−1)+F gates per party. Sending the coefficients makes no private intermediate public.

## Sharing and the number of calls

The following is the entire forest branch inside the unit loop of Party.precompute in code/protocol/circuit.py. The older Party.encode path is bypassed. Every call that creates the input wires precedes the block loop.

```python
                # There is exactly one unit-loop iteration for this row.
                # A public forest in this family has g=0 and lambda blocks per row.
                position = down["", unit]
                if hasattr(p.code, "public"):
                    row_index = first // p.unit_blocks
                    # Emit and store ONE shared vector of leaf wire numbers here.
                    shared_wires = p.code.inputs(self, self.probes[row_index], position)
                    symbol = []
                    # This loop emits only the gates of Forest.bit for each block.
                    for block_number in range(p.lam):
                        block = randomiser[first + block_number]
                        symbol.append(p.code.bit(self, block, shared_wires))
                    up["", unit] = symbol
```

Here g=0, so each unit contains exactly one row, p.unit_blocks = p.lam = λ and first is λ times the row index. There are Gamma groups, 2^r tiles per group and 32 units per tile. The triple (group,tile,unit) indexes each row exactly once. For a fixed party, that triple executes the assignment to shared_wires exactly once. The returned object is a materialized list of lists of wire numbers. The same object is passed unchanged to every call of Forest.bit in the block loop. Forest.bit uses party only to emit gates. It never reads the coefficient coins or position and never calls inputs, decode or add_inner_product. It takes a shallow copy of a list of integer wire numbers to form a heap and never modifies shared_wires. Reading an existing wire any number of times is free in this gate model.

Consequently there are exactly N = Gamma·2^(r+5) calls to Forest.inputs and Nλ calls to Forest.bit per party. With F trees and B leaves per tree, each call to inputs emits decoder_gates(m) gates, 2F(B−1) OR gates, 4tFB gates for the affine maps and 3FB selection gates. Each call to bit emits FB leaf XORs, F(B−1) ANDs, F(B−2) internal XORs and F final XORs. That sums to 3F(B−1)+F per block. The number of extra coefficient coins is N·2(t+1)FB for Alice and zero for Bob. Thus exactly the following encoding cost is included in nodes, in addition to the original data coins and the unchanged operations of Section 9.

    N·2(t+1)FB + 2N·[decoder_gates(m) + 2F(B−1) + (4t+3)FB + λ(3F(B−1)+F)]

The call counts and arithmetic above hold for the full specified protocol. As a separate reproducibility check, code/protocol/rowcheck.py traces the actual build on test circuits with 64 rows and one, two and three blocks per row. It calls the real input and block methods, checks the number of gates emitted by each call, verifies identity of the shared wire list, and compares all emitted nodes to nodes(p,1). The examples exercise code paths only. They assert no security claim. From submission/ run python3 -B code/protocol/rowcheck.py. Here is its complete output, also at code/protocol/expected/rowcheck.txt.

```
blocks per row, party, calls to inputs, calls to bit, all nodes
1 A 64 64 338877
1 B 64 64 336956
2 A 64 128 340629
2 B 64 128 338260
3 A 64 192 342381
3 B 64 192 339564
```

## Why almost every stored bit is certified

Consider one row with maps fixed and one of its block codewords. Call a non-root node v certified if for some trial i the baseline output differs from the output obtained by selecting its sibling. The change can reach the root only if the value at v was 1 in the baseline. For each certified node take the first witnessing i. A decoder of the full codeword, given the stored bits at the uncertified nodes, can recover all other bits bottom up. For a leaf the known external value and the observed value 1 determine its stored bit. For an internal node, evaluate its children at the witness using their already recovered bits and XOR the AND with 1. Finally evaluate all roots at position zero to recover x0. All witnesses and missing locations are determined by the codeword alone. Hence the number of blocks with that codeword is at most two to the number of uncertified nodes. No entropy charge is needed to specify their locations.

Fix a block. For any subtree let p be its probability of output 1 with fresh independent fair leaf inputs. For a target node v of height h, write p_v for its density, p_w for the sibling's, and p_j for the other child encountered on the path above their parent at subtree heights j = h+1,...,d−1. For a uniform independent pair of assignments the probability of a witness is exactly

    H = p_v · 2p_w(1−p_w) · product_{j=h+1}^{d−1} p_j .

In fact, the sibling must change value and every side branch must be 1. These involve disjoint leaf sets and independent replacement values. The XORs with fixed bits preserve differences. Across the 2^t trials the witness indicators for this fixed target are pairwise independent. At any two distinct trial indices the two augmented input vectors (1,i) are linearly independent over F2, so every random affine output gives two independent fair bits. The maps and their coordinates are independent. The common baseline across selectors requires no independence between targets. The count has mean 2^t H and variance 2^t H(1−H). By Cauchy–Schwarz applied to the count and its positivity indicator, the chance of no witness is at most

    (1−H)/(1−H+2^t H),

including the trivial bound 1 for H = 0.

## An exact calculation of the expected missing fraction

For a uniform block, each non-root height-h density has a symmetric distribution P_h under p ↦ 1−p. P_0 is constant 1/2. For h>0 take two independent samples a,b of P_{h−1}. The parent outputs their product or its complement with equal probabilities because the parent bit is fair. By symmetry, the complement has the law of a+b−ab. Both the product and the latter expression are non-decreasing in both arguments. Densities belonging to disjoint subtrees are independent.

The program probes.py uses stochastic lower bounds throughout. Each such law can be coupled below the desired law by the usual quantile coupling. The routine child implements the preceding mixture, taking independent copies of the lower laws. The fixed-point grid rounds each position down, and lower moves any probability lost by division to zero. For the sibling factor use that min(p,1−p) has the distribution of the lower half of P_h renormalized, splitting an atom at 1/2 if needed. Indeed below 1/2 its cumulative distribution is twice that of p. More generally, taking the lower half replaces a cumulative distribution function G by min(2G,1), so this operation preserves stochastic order. The lower half is supported on [0,1/2]. Thus difference can apply the increasing transform 2x(1−x) there and round down. The products of independent lower laws made by product give a lower law for H. The no-witness bound decreases in H. Rounding its expectation up in failures, weighting each height by its number of non-root vertices 2^(d−h) in a tree, and dividing by 2B−2 gives an upper bound u for the expected fraction of missing bits among the b−1 non-root bits. The same bound applies with denominator b.

## Transfer to the security criterion

Let N=q/(λ b) be the number of rows. In the ideal uniform experiment include the extra public maps in a string C independent of t (the original public data string in the paper), σ0 and all ideal masked messages. This follows by first fixing C in the uniform transcript proof. For a row let Z be its total missing count divided by λ b. It belongs to [0,1] and its expectation is at most u. The row variables are independent under joint uniform C and data even though blocks within a row share probes. If N≥60·2^60, Hoeffding gives probability at most exp(−120)≤2^−120 that the average exceeds u+2^−30. Thus except with probability at most 2^−60 over C, the conditional probability of that event is at most 2^−60. For each remaining fixed C the logarithm of total multiplicity is at most (u+2^−30) q outside this exception, by the decoder and multiplication over blocks.

Use this event as the exceptional set in Section 10 of the paper, and replace Υ by b(u+2^−30) in H_j. Codes may now depend on the row. In the erasure lemma use the trivial upper bound 2^(λ|Z|) on the number of vector codewords with given values off a set Z. Its proof by independently erasing each remaining position with probability 2^−χ therefore gives

    M ≤ 2^(λ k0) (1+2^(λ−χ))^(2^r) ≤ 2^(λ k0+1)

for χ=λ+r+20. The final inequality uses 1+x≤exp(x) and exp(2^−20)<2. The bound is uniform over all probes and rows. The product of the row multiplicities and the bound on their sum in the extraction proof are consequently valid with these replacements. The +120 slack still suffices. Neither the sampling probabilities nor the sampler’s independence involve the code. Apply the remaining security proof with C hardwired into the functions at the adversary's gates. Each good C gives the claimed advantage of the modified criterion. Averaging costs at most 2^−60 more for bad C, since both advantages are bounded by 1. This transfer applies separately to every circuit and key bit, and to the absolute distinguishing advantage.


## Applying the general argument

The proof of correctness in Lemma 8.7 needs only that both parties obtain identical symbols at the same row and position. They use the same probe maps there. This holds also for degenerate maps, and the unsuccessful-bucket convention is unchanged. All other messages and functions are exactly as in Construction 8.6. Thus the parties' keys always agree. In the modified circuit, only the public coins added by Alice cross party boundaries in addition to the original transcript. The coefficients, public data, initial seed and stage messages account for every such wire. The code never passes one party's private evaluations to the other. Section 9's counts for the remainder of the circuit still apply. In parameters.py, nodes includes the public coins once and adds the row overhead to both parties. The number of rows is Gamma times 2^(r+5). The original q counts only the data bits in these rows. The program verifies Alice + Bob ≤ 2^200 directly, proving Claim 0.

For clarity, fix any good public maps as above. Section 8's uniform transcript argument and its bijection sampling error hold conditionally because none of the conditional fresh-message distributions uses the form of the encoder. A row index, its data and the position determine its symbol with these maps fixed. Thus all state and sampling statements remain as in the paper. The revised erasure bound holds in every row. In Section 10's extraction argument, sum backwards over data rows, dividing by each row's own multiplicity. The same bound M applies at every step. The only other use of the base code there is the bound on the exceptional set. In Section 12 the exceptional probability is averaged over the partition for a fixed ideal transcript-message string and over uniform data and initial seed. This is precisely the conditional bound for good maps. In particular no independence of the affine code within a cell of that partition is assumed. For fixed maps an adversary still has access to the entire transcript. Hardwiring its map inputs cannot increase its gate count. This proves that the criterion in Theorem 13.4(b) applies to the modified protocol conditional on good maps, with the stated revised H_j. The extra probability 2^−60 is included only when averaging over the maps.

Use χ = λ+r+20, ν = 300, and use the additional random cut proved below, locally numbered 6. Set S0 = 5.0963587, S1 = 0.00034823, S = ceil(S0 q), S-plus = S + ceil(S1 q). Take Q = 1, ϑ_1 = q/10^7, α_j = 1/10000, β_j = 0. The function check_criterion in check_ranges.py divides the inequalities of Theorem 13.4 by q. It uses (200+1)/q to bound log₂(S)/q, justified by the explicit check S ≤ 2^(200+1). It uses S0+S1+2/q for an upper bound on S-plus/q and S1 as a lower bound on the positive increment. It rounds entropy costs and losses up, then rounds the recursion from y_129=y_128=0 down. It checks both inequalities including empty intervals, monotonicity, and the final lower bound for y_0. The separate advantage check bounds ε + 2ε_id + 2^−60. The increment is tested after rounding. The historical selector and range certificates are unnecessary.

For every circuit of fewer than S gates both the prediction advantage for any particular bit and the absolute distinguishing advantage for a real versus an independent uniform 128-bit candidate are thus at most 2^−40. Since (127263/100000)·2^200 ≤ S0 q ≤ S, this proves Claim 1 for the same circuit as Claim 0.

## Reproduction

Run python3 -B code/protocol/verify.py from submission/. Its complete standard output is in code/protocol/expected/verify.txt. It imports probes.py and checks the expected missing fraction using only integer and rational arithmetic. For the subfunction lemma, run python3 -B code/subfunctions/check.py and compare with code/subfunctions/expected-output.txt. The final section gives the additional random-cut replay. All displayed decimal proof constants denote exact rationals.

## An additional random cut for the general theorem

Use depth D = 16, b1 = 1407800/10^6, b2 = 495500/10^6, sigma = 1/20, theta = 9/10 for the types and step h = 1/68. In this section D denotes the paper's cut depth R, unrelated to the base-code dimension r. I extend the list of admissible pairs in Theorem 13.1 by

    c = 121959/10^6,    Lambda = 3 times 2^(16+140) = 274031556999544297163190906134303066185487351808.

Number this additional pair 6 locally. It is proved below. Its Lambda is deliberately large. This permits a simple proof of concentration by counting the number of functions that can see a given coordinate. The bound is adequate because the honest budget is large enough that the ratio Lambda/q is small. Only this new pair is used by verify.py.

### Rule on the cubic tree

Use the field Y from Section 16 with the parameters above. The data file `code/monotone/beyond.json` specifies every round in the conventions of rules.py. The checking program `beyond.py` calls the function `bichromatic` in check_rules.py on these exact data. It tests the two restrictions on b1 and b2, the step inequality of Section 16, and all the conditions on the integer tables (range from the extreme rows and monotonicity, oddness under reversal, first-round constancy in the sum and last-round translation for ordinary types). Thus the construction in Section 18 gives an equivariant monotone rule of depth D, odd almost everywhere, on the infinite cubic tree.

The evaluation of the probability in Section 18 uses the depth and tables as inputs throughout. More explicitly, for each oriented edge it computes lower bounds on the joint probabilities of consecutive outgoing messages conditioned on the two endpoint field values before adding noise. For an ordinary type the two independent descendant subtrees, conditional on their root values and the parent, give the convolution of the two message pairs. The joint density for those root values is kappa. The table maps the two sums and the type to the resulting pair. At the last step the affine form of the final table makes the sign test for each incoming pair an upper tail with half weight at equality. Conditional on the values at the center and its three neighbors the three branches are independent and edge tie breakers are independent. The sum over the ordinary central types and the separate lower bound for the positive extreme type give a lower bound on the probability all three edges are positive. Oddness turns this into an upper bound on the probability of being bichromatic.

The grid lemma supplies the factor 1 - 10^-9 at each double integration, with nonnegative omitted terms. The code uses the same directed rounding as in the reproduced proof. `recursion.c` admits up to 100 central grid steps on either side of zero here. All depth, grid and convolution capacity checks remain active. The C code uses the full-width arithmetic explained in proof.md. If an unsigned nonnegative accumulator were to wrap, the resulting smaller mass still gives a lower bound, but the transform itself uses exact residue arithmetic with its prior product bound. In particular no signed approximation is used for an alternating series of probabilities. The certified ideal bichromatic probability is at most c - 10^-6.

### A finite moving average and a covariance check

Set M = 140. Take two independent standard normals at every vertex w. Use the two entries at index d of the array k in beyond.json divided by 2^(64+floor(d/2)) as the vector k_d for 0 <= d < M. Set k_d = 0 at larger distances. Equivalently append a zero third coordinate. The moving average Y' at v is the sum of the inner products of k_dist(v,w) with the vectors at w. The array is an explicit rational witness. Its numerical discovery is irrelevant to verification.

Fix the ball of radius D+1 about a vertex, with B = 3 times 2^(D+1) - 2 vertices. Write C and C' for the covariance matrices on this ball of Y and Y'. The covariance of Y at distance d is the Section 16 recurrence rho_d, plus sigma squared at d = 0. For the moving average it is the sum over w of the dot products at the two distances. For distinct endpoints, group w by its closest point on the path between the endpoints. At distance i from the path the count for a given closest point is 1 at i = 0, and otherwise 2^i at either endpoint and 2^(i-1) in the interior. This is `covariance` in check_kernels.py. At equal endpoints the ordinary sphere counts apply. Let e_d be the difference of the two covariances. Each row of the difference has at most sphere(d) entries at distance d and all distances are at most 2D+2.

The exact check verifies B times the sum of sphere(d) e_d^2 divided by sigma^4 is at most 4 times 10^-12. Since C is at least sigma^2 times the identity by independent noise, this bounds the squared Frobenius norm of C^(-1/2) C' C^(-1/2) minus the identity. In particular each eigenvalue deviation u has absolute value at most 2 times 10^-6 and C' is positive definite. For these u, u - ln(1+u) <= u^2 by integrating t/(1+t). The relative entropy of the centered Gaussian with covariance C' from that with covariance C is therefore at most half the sum of the squared deviations. Pinsker's inequality gives total variation distance at most 10^-6. The independent edge noises preserve that bound. All signs incident to the center and its majority sign depend only on this ball and those noises. Thus the bichromatic probability is at most c for Y'. By automorphism symmetry a specified incident half-edge is the minority with probability at most c/3, and a specified pair disagree with probability at most 2c/3.

### Transfer and concentration on any cubic multigraph

On each connected component use the universal cubic tree and the block symmetrizations of Section 17. The finite Gaussian input in each sign function makes every such symmetrization well-defined. The edge and vertex indicators are well-defined after symmetrization independently of the chosen lift by deck invariance, as shown there. Pointwise ordering and expectations are preserved. Applying the maximum and minimum argument from Section 17 to the incident signs, or to each indicated pair, proves the same three disagreement bounds on the graph. Oddness almost everywhere gives joint sign reversal symmetry. The symmetrized functions are non-decreasing in the independent Gaussian block coordinates. A block unused before symmetrization stays unused, since averaging an indicator constant in that block leaves it unchanged and the quantile threshold at probability zero or one is constant. This also holds at subsequent steps by induction.

For each v, its four original signs use vertex variables only within distance D+1+M-1 = D+M of a lift of v. After projection to the graph, a specific vertex block can therefore affect at most 3 times 2^(D+M) - 2 vertex neighborhoods, by counting non-backtracking walks. An edge tie block affects only its endpoints. Hence each independent coordinate can enter at most Lambda of the functions F_v in Theorem 13.1(c). The following elementary argument replaces the shifts and heat-flow estimates. For nonnegative bounded functions f_v of these coordinates,

    E product_v f_v <= product_v (E f_v^Lambda)^(1/Lambda).

Integrate one independent coordinate at a time. Apply ordinary Hölder to just the factors using the current coordinate with exponent Lambda, padding with a constant one for the remaining reciprocal weight. Replace each participating factor by its conditional Lambda-norm. This adds no coordinate to any factor. Iteration gives the displayed inequality since raising the new factor to Lambda cancels the preceding root. Taking f_v = exp(F_v) and applying Hoeffding's lemma gives the centered exponential bound with coefficient Lambda/8 times the sum of squared ranges. The same argument works for -F'_v. The two exponentials are oppositely monotone, so their covariance is nonpositive by Harris's inequality for product measures. This gives the asserted bound for the difference. Independent components combine by multiplication. Apply the exponential bound to a scalar multiple and compare quadratic terms at zero to obtain the variance bound. This proves all of Theorem 13.1 for the additional pair.

The derivation of Theorem 13.4 after the random-cut theorem uses the three cut properties and the numerical bounds on c and alpha, all satisfied here. Thus that derivation applies verbatim with this pair. The restriction of the original table to five rows, the old moving-average length limit and its spectral concentration certificates are unnecessary for this application.

### Exact reproduction of the additional cut

From code/monotone run the commands below. The round counters go to standard error. The complete certificate on standard output is in expected-beyond.txt.

```sh
cc -O3 -march=native recursion.c -o /tmp/cut-replay
python3 -B beyond.py /tmp/cut-replay > /tmp/cut-output
diff -u expected-beyond.txt /tmp/cut-output
```

```
depth, vectors 16 140
b1, b2, sigma 7039/5000 991/2000 1/20
Lambda 274031556999544297163190906134303066185487351808
ball size 393214
upper bound on squared relative Frobenius norm in 10^-18 units 3728
upper bound on ideal probability in 10^-7 units 1219576
upper bound after transfer 121959/1000000
All checks passed.
```
