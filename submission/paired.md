# A paired-omission base code at a = 200

I prove a gap of 127017/100000 at the honest size bound 2^200. The protocol is Construction 8.6 in the reproduced note 000088, with the following replacement for its parameter selection and base code. All theorems and equation numbers below refer to the copy in proof.md. In particular I apply **Theorem 13.4(b)** directly. The published range table, its group count selection and Theorem 7.4 are unnecessary here. Write A = 200 for the exponent in the challenge to distinguish it from the paper's internal bucket parameter a.

## Construction and exact cost

Use the pair (p, Gamma) returned by `instance()` in code/protocol/paired.py. For an explicit circuit construction, call `build(p, Gamma, emit)` in circuit.py with those arguments. All arrays and loops in the circuit description have their mathematical finite meanings, independent of host address-space limits. In particular do not call the default `member` selector for the paper's different instance. The base code uses r = 74, h = r/2, no auxiliary sums and the coordinate labels 0 through r-1. There is one formula per pair 0 <= i < j < h, in lexicographic order. Its root has two children. The left child combines in a left-associated binary tree the first h coordinates in order except i,j. The right child does the same in the second half except h+i,h+j. Bits at non-root vertices are taken in the order of code_bit in gates.py, with the block's initial bit first. There are F = binomial(h,2) formulas, r-4 leaves per formula, n_and = F(r-5) internal vertices in total and b = 2 n_and + 1 bits per block. Each code bit costs 3 n_and + F gates. The r-4 leaves lie within the allowed interval [2,r-2].

**Injectivity.** For a non-root vertex u, the polynomial Omega_u of Section 10 is the square-free monomial on all the formula's leaves outside the subtree rooted at u. Its support has exactly h-2 elements in one half and strictly fewer in the other. The larger half determines which side contains u by taking the opposite side. The two missing indices on the larger half identify the formula uniquely. We can therefore subtract the support from the known full leaf set to recover the subtree's leaf set. Distinct vertices in one binary tree with two children at every internal node have distinct leaf sets, since they are either disjoint or properly nested. Thus the monomials are distinct, nonconstant and linearly independent as multilinear polynomials over the binary field. The injectivity lemma of Section 10 gives entropy loss Upsilon = 0. This explains the zero default in entropies for the generated block entry. No search for a good code or collision estimate is required.

The interleaving is lambda = 4r, g = c0 = 0, so the internal a is r. The classes are all five-bit strings in increasing order, each with labels 00, 01, 10, 11. Hence K = 128. Use theta = 12, W = A, k1 = 65, d0 = 1, kappa = 0. Each stage has mu = 1, f = 7, eta = A+70, C the smallest power of three at least 2^A. Take w the least number of the form 2 times a nonnegative power of 3 at least A, and m = v the least such number at least max(10A,12w). For each degree d = 2 times 3^t use X^d + X^(d/2) + 1 with the polynomial basis in increasing order. This is the cyclotomic polynomial of index 3^(t+1) and is irreducible over F2. Indeed 4-1 has 3-adic valuation one, and cubing a number congruent to 1 modulo 3 raises the valuation of its difference from 1 by exactly one by the binomial expansion. Thus 4 has order 3^t modulo 3^(t+1) and 2 has order twice that, as its order is even modulo 3. The Frobenius orbit of a primitive root of unity of this index has the full degree d.

Use the affine upper count B(G) of Section 14 obtained by replacing the group-dependent ceilings by their arguments plus one, and take Gamma = floor((2^A - B(0))/(B(1)-B(0))). The exact node counts in the certificate use the original ceilings in `nodes`, including both parties' coins. The check explicitly compares their sum to 2^A, so maximality of Gamma is immaterial. The field argument above and `check_valid` verify the valid-parameters definition in Section 8, including capacity, hash lengths and the gcd condition. The circuit and cost proof of Section 9 and the correctness proof of Lemma 8.7 apply unchanged. Both outputs have 128 bits and agree for every choice of coins, including when a bucket is unsuccessful.

## Security at this single size

Use chi = 5r+20 and nu = 2000 in every stage. Take additional pair 6 proved below, S0 = 101993/20000, S1 = 1/100000, S = ceil(S0 q), S-plus = S + ceil(S1 q), with q the exact public string length. Use Q = 1, vartheta_1 = q/10^7, alpha_j = 1/10000, beta_j = 0. These are proof parameters only. The hypotheses and rounding steps of Section 14, Step 3, can be checked at Gamma alone because only one instance is claimed.

Specifically `check_criterion` normalizes lengths by q and uses (A+1)/q for an upper bound on (log S)/q, since S <= 2^(A+1) is checked. It upper bounds S-plus/q by S0 + S1 + 2/q and lower bounds the positive increment term by S1. It rounds entropy costs and loss terms up. The lower bound on Xi is combined with downward rounding in the recursion from y_129 = y_128 = 0. The program checks the second, empty-interval inequality for every stage as well as monotonicity and the final y_0 requirement. The check of the positive integer increment includes its q/10 upper bound. These are the hypotheses of Theorem 13.4. The independent advantage calculation upper bounds epsilon + 2 epsilon_id, including the error for sampling bijections. The full output uses integer ceilings for upper bounds and floors for lower bounds as indicated.

Consequently for every unrestricted binary circuit below S gates, on the entire transcript, part (b) bounds the success in predicting each key bit by 1/2 + 2^-40 and the absolute distinguishing advantage with a 128-bit real versus independent uniform candidate by 2^-40. Since (127017/100000) times 2^200 <= S0 q <= S, this is exactly the threshold needed for Claim 1. No bound on how the circuit uses the transcript, on its depth or on fan-out enters this comparison.

Run `python3 -B code/protocol/paired.py` from submission/. Its full expected output is in code/protocol/expected/paired.txt. The original parameter outputs in expected/check_ranges.txt are for the paper only. The programs and outputs for the subfunction lemma and the monotone rules are reproduced with the note.

## An additional random cut for the general theorem

Use depth D = 16, b1 = 1407800/10^6, b2 = 495500/10^6, sigma = 1/20, theta = 9/10 for the types and step h = 1/68. In this section D denotes the paper's cut depth R, unrelated to the base-code dimension r. I extend the list of admissible pairs in Theorem 13.1 by

    c = 121959/10^6,    Lambda = 3 times 2^(16+140) = 274031556999544297163190906134303066185487351808.

Number this additional pair 6 locally. It is proved below. Its Lambda is deliberately large. This permits a simple proof of concentration by counting the number of functions that can see a given coordinate. The bound is adequate because the honest budget is large enough that the ratio Lambda/q is small. Only this new pair is used by paired.py.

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
