# A timed simulation with two additive shares

## Verification map

* Claim 0 follows from Section 1, the correctness lemma in construction.md and the count there. The generator includes public probe coins and builds a row vector once for all blocks. Run `python3 -B protocol/count.py`. The output ends with PASS, a 389-bit cost and floor(10¹²·5.2058232q/N)=1300816075724. Thus the claimed ratio 1.300814 leaves more than one gate for the last reduction.
* Claim 1 follows from the extraction and alternating-seed induction in Sections 2 and 3. Section F of simulation.md supplies the record margin used there. Sections C–E use the two directions in stars.md, including the different orders of inputs at type X and type C gates. Run `python3 -B weights.py` for the 62 gate cases. The count check above also gives floor(10¹² times the lower credit per bit)=32002057.
* For the numerical inputs to those inequalities, `python3 -B tree/filter.py tree/design.json` checks degree 438 and radius 219. Section 4 gives the exact build and comparison commands for all five computations. The tree replay gives cut ≤0.0807323, bias ≤0.0000027, negative and positive stars ≥0.0006839 and ≥0.0010359, and both free pairs ≥0.0032361. The rule, finite integration and local realization are proved in cut.md.



We prove the scores **389 and 650407/500000**. The honest protocol uses Construction 8.6 of crypto note 000088 with the parameters below. For the lower bound we combine alternating extraction with a new simulation of a circuit on additive shares. The simulation schedules the information disclosed by a cut of the circuit. At a subdivided edge it sometimes transmits a Boolean function of a single bit. Its length for counting purposes uses a code on each side of the subdivision.

The evidence is self-contained. The protocol and the lemmas on its distribution, cost, extraction and circuit graphs are in construction.md. The circuit simulation and its proof are in simulation.md. The local rule and its proof are in cut.md. We use opposite starting values for the two orientations and compare consecutive rounds to bound the finite-time probabilities. The moves on its colored tree are proved in stars.md. All logs are base two unless denoted ln. A decimal in a bound is exact. At the end we give commands to reproduce the five finite checks.

## 1. The honest protocol

The exponent A is 389 and N=2^A. Use r=129, λ=2^26, g=c₀=0. The protocol uses the balanced public probe code of probes.md with J=2^17 formulas per block, I=J(2^9−1) non-leaves, b=2I+1 bits per block and L=λb bits per row. Alice sends the extra probe coefficients after t and before the first seed. These are part of the transcript, available even to the distinguishing circuit, and counted among her coins. The parameter q continues to count only the original public data bits.

Use all length-e words, e = 26, as classes in lexicographic order. In every class use labels 00,01,10,11 in order. There are B = 2^e classes and K = 4B = 2^28 stages. Set W = A, k₁ = 128, d₀ = 1, θ = 16, κ = 0. Use μ = 1, f = 7, C = 3^A, η = 2A+120, w = 2·3^6, m = v = 2·3^9 in every stage. For each of the degrees D=w or D=m, use the increasing polynomial basis modulo X^D + X^(D/2) + 1. This is the cyclotomic polynomial of index 3D/2. In general the order of 2 modulo 3^(t+1) is 2·3^t since the 3-adic valuation of 4−1 is one, cubing increases this valuation by exactly one by the binomial expansion, and 2 has even order. Thus the Frobenius orbit of a primitive root has the full degree. This proves irreducibility and the order fact also used for C in the condenser.

Use Γ = groups from protocol/count.py. With G groups let D(G) be cost(G) in that file. Explicitly Γ = floor((N−D(0))/(D(1)−D(0))). The length of the public random string t is q = ΓB2^r L. The initial seed length is ℓ₀ = 2s + 2m where s = 2(r+e)+2+15w. We use n = q+ℓ₀ for the number of independent input bits to the circuit after the masked messages and trial key are fixed.

The procedure emit_protocol in protocol/count.py specifies the honest circuit with inputs owned by the indicated parties. The procedure is mathematical pseudocode using finite lists, arbitrary integers and unbounded indexing throughout. Its instantiation far exceeds physical address spaces. It calls build in the same file with the exact parameters above. The builder and its gates specify all choices of wires, coins and order. The count and inequalities run separately in ordinary Python without enumerating the circuit. The valid-parameters checks in count.py apply to every stage. In particular each has Γ buckets and d = ceil(λΓ/m), and the largest output length is ℓ₀. The correctness and size lemmas in construction.md give agreement for every choice of coins, including bucket failures, and show that every public wire is a fixed coordinate of (t, probe coefficients, σ₀, msgs), with msgs the masked messages.

### Exact count

D(G) evaluates the size lemma including every coin and both parties. The grouping below explains the reductions of its sums.

* The two parties spend 2λ(3I+J) gates on the blocks in one unit. Add forest.public coins once and forest.extra gates twice per unit as proved in probes.md. All classes have equal length, so the combined routing term is e(4λ+4r+2e−1). The parents at level e−1 give a sum of 1/2 in the savings formula. The two position counts include Bob's full floor sum.
* There is one bucket per group in each stage. The four hull costs occur B times apiece. For an unordered pair of classes the one coming later checks all four earlier stages in each of its own four stages. There are 2^(2e−i−1) pairs first differing in position i, from choosing the earlier word with a zero there and an arbitrary suffix for the later word. This gives the sum called revealed.
* Each stage uses 15w tables and degree four for masks as proved in construction.md. Compaction costs λG per party. In the hash count let c = floor(sqrt(C))+1. The cost of a squared power compared to a general multiplication saves kar(m)+rec(m), applied floor(c/2) times. The coefficient of d is 2f·kar(m)+kar(m)−m. The remaining constant terms are hash0, except the output multiplication, output and offset terms. The pairs (output length, offset length) are (ℓ₀,s) for K−2 stages, (s+2m+128,s) once and (128,128) once. The factor two in D(G) applies to all these per-party stage costs.

The single ceiling depending on G is evaluated exactly. The formula for choosing Γ also works since ceil(Gx) ≤ G ceil(x) for nonnegative integers G. The computation directly checks the final comparisons

    D(Γ) ≤ N,      (650407/500000) N ≤ 5.2058232 q.

Thus it suffices to handle any distinguishing circuit of fewer than 5.2058232 q gates. Condition throughout on any good coefficient array of probes.md and hard-wire its entire public value into this circuit. Its trial key k is also fixed during the proof. The uniform-transcript lemma gives statistical distance at most 2^−108 from independent uniform (σ₀,t,msgs), by the last comparison for the permutations in count.py. In both distributions the real key is the same deterministic function σ_K of these data.

## 2. Extraction at a stage

Fix msgs. Use the definitions of state, excluded rows, sampled rows and F_j in construction.md. All bounds below hold for every j and for these fixed messages. Because μ = 1 and κ = 0, every bucket has its own slot and overflow is impossible. Fixing the compacted string therefore fixes every successful symbol for a fixed sampler and state.

Let H=q/2^21. On a uniform set of at least 2^H data strings t with the initial seed, state and excluded rows fixed, the average over a uniform input seed u of the divergence in the extraction proposition is at most 2^−105 plus the fraction of exceptional strings in that set. The proof in construction.md uses χ=λ+r+120, ν=2^19 and log M=4λ+1. Writing u₀ for the upper bound returned by probes.loss, count.py checks

    H_j = νχ·2^(2(r+e)+2) + q(4λ+1)/L + q(u₀+2^−29) + 216 < H.

The cutoff of 2^−108 in the hash lemma uses 108 ln 2 < 76. Combining that absolute error with the Markov failure contributes at most 2^−107.

For each good data string in the Markov argument, X/χ is a sum of 16-wise independent variables Z_i in [0,1], one per bucket, with mean sum d₁≥ν. This is because each summand is a function of that bucket mask at fixed data, stage state and messages. Expand the sixteenth moment of Σ_i (Z_i−E Z_i). A term with any index appearing exactly once vanishes by independence. For any repeated index with multiplicity j≥2 the absolute value of its centered moment is bounded by its variance, at most E Z_i. A surviving term has at most eight distinct indices. For each partition of the sixteen slots by equal indices into k blocks, summing over distinct assignments of bucket indices contributes at most d₁^k by dropping the distinctness restrictions for this upper bound. Count the partitions without singleton blocks by p(0,0)=1 and, taking undefined entries to be zero,

    p(n,k) = Σ_{i=2}^n binom(n−1,i−1) p(n−i,k−1).

This chooses the block containing the first slot. As 2(T+108)≤νχ and d₁≥ν, Markov on the sixteenth power gives

    Pr[X ≤ T+108] ≤ 2^16 Σ_{k=1}^8 p(16,k) ν^(k−16) < 2^−112.

Count.py evaluates the integer comparison. For example the last term uses p(16,8)=2027025.

On the complement the hash expression min(1,2^(T−X)) is at most 2^−108. Count.py checks ε′ and 152·2^T ε″ are each at most 2^−108. Together with the Markov and cutoff terms this gives at most 2^−105 plus the exceptional fraction.

We will disclose the excluded rows, and also the sampled rows for the next stage at one specified seed. There is a deterministic size bound. In each group an earlier stage can reveal switches only in one tile, while the hull of the current bucket contains at most four points. All classes have exactly one bucket per group. Hence the excluded rows together with that next sample lie in at most K+5 tiles per group, at most 2^−90 q bits by count.py. This bound does not require independence from msgs. To specify their values in a counting argument one can send the contents of rows used in successive stages up through j−1, in a fixed order without repeats. The states and the rows used at the next step are determined by the earlier seeds, and each of those used rows is excluded at j. Send the remaining excluded rows and the specified sample last. Decoding is deterministic from σ₀, msgs and that specified seed. The resulting record can be padded to floor(2^−90 q) bits. Alternatively, one may send σ₁ through σ_{j−1} first, at an extra cost of at most Kℓ₀ < 2^−90 q. We allow twice the first bound.

## 3. From timed communication to alternating extraction

We work at fixed msgs and k. Give the two simulated players independent uniform q-bit strings a and b with t = a+b. The seed σ₀ is independently uniform. Let ω denote (a,b,σ₀). The simulated output is the original circuit on (t,σ₀,msgs,k). A deterministic two-party simulation is sufficient. The players first make public some functions of their separate shares, independent of σ₀. They then receive σ₀ publicly and run a fixed schedule of K consecutive intervals of local operations and transmissions. By the end the output bit is public. In interval j designate one player as the sender for the proof, alternating from one interval to the next. Either player can actually transmit at any time.

Here is the exact sufficient property we use. With σ₀ and the receiver's share fixed, partition the sender's possible shares by

1. the public simulation transcript through the end of interval j−1, including the initial public functions, and
2. a list of sender data determined by that transcript, the sender's share and σ₀, sufficient to simulate the sender throughout interval j as a function of the incoming messages.

For interval one this list must be determined by the share and initial public functions alone. The data may omit any information the replay gets from σ₀ and the transcript. The simulation below uses a list of old local bits actually read within the interval. We require that, except on a fraction at most 2^−108 of ω, the number of possible records of these two items on this good set is at most 2^(q−0.00000085 n), for each fixed receiver and σ₀. More precisely the exceptional probability is over all ω, and the counting bound on the remaining records is uniform in the fixed values. We give the simulation achieving this in simulation.md. No exceptional point is removed from the partition.

Write Z_j(ω) for the set of differences d of sender shares that keep both items unchanged. Such a change adds d to t. The whole transcript through interval j is unchanged by replay. At j=1 the difference set is independent of σ₀. At j>1, Z_j is unchanged when the other share is varied within its previous part, meaning the part at j−1. Indeed this variation fixes the transcript through interval j−1. For fixed σ₀ every transcript prefix has a rectangular preimage in (a,b) because at each transmission the condition on the next message restricts only the transmitting share given the prefix. Thus the set of alternate sender shares compatible with this prefix is unchanged. The list in item 2 depends on the receiver only through that prefix. This proves the difference-set assertion even for gates evaluated with additive shares.

For an output seed u' of stage j refine the above partition by the values of t on the excluded rows of stage j and the sampled rows of stage j+1 at u'. Use an empty sample when j=K. Denote the resulting cell by C_{j,u'}(ω), keeping σ₀ and the receiver fixed. As in the state lemma, agreement on the excluded rows at ω ensures agreement on all earlier seeds by induction through the rows used previously. This fixes the state of stage j and, when present, the state of stage j+1. Thus the refinement really is a partition. On each cell t ranges uniformly and injectively as the sender share ranges uniformly. By Section 2 and the record bound, the probability that its size is below 2^H is at most

    2^−108 + 2^(H + 2·2^−90 q − 0.00000085 n) ≤ 2^−107.

Indeed each small cell containing a good point is specified by one of the counted records and the extra disclosures. The exceptional set only pays for the probability of bad points. This applies to every fixed u'.

### Induction with the true seed

We include the probability argument since all stages use the same public string. For a seed u define

    Q_j(ω,u,u') = 2^ℓ_j Pr[F_j(ω',u)=u' | ω' uniform in C_{j,u'}(ω)].

Here F_j takes the raw string, the state at ω' and the specified seed u. Write c = 17/16. For j<K let ψ_{j,u}(ω) = (1−c/Q_j(ω,u,F_j(ω,u)))_+. Its denominator is positive since ω itself is in the indicated cell. At j=K take ψ_{K,u}(ω) = (1−Q_K(ω,u,k))_+. Put b_j = E_{ω,u} ψ_{j,u}(ω) for independent uniform u, and a_j = E_ω ψ_{j,σ_{j−1}}(ω).

For either fixed u or u equal to the true seed, and any G(ω,u') constant on the cells for that u', conditioning separately for each u' gives

    E_ω G(ω,F_j(ω,u)) = E_{ω,u'} Q_j(ω,u,u') G(ω,u'),

with independent uniform u' on the right. This uses constancy of u on a cell. In particular for j<K, the mean of ψ equals the mean of (Q_j−c)_+ over ω,u'. For an independent u, fix the sampler part of u'. This fixes the cell given ω. The offset of u XORs exactly that many bits into the corresponding positions of F'_j. Averaging over the offset and the remaining bits of u' makes the tested value uniform on all ℓ_j bits. Thus the average excess is the divergence in Section 2. For j=K, the offset randomizes all 128 bits of the fixed k and the mean deficit is statistical distance, bounded by that divergence plus 2^−45. On large cells the additional exceptional fraction averages to at most 2^−120. Indeed for fixed receiver, initial seed and specified sampler of the next stage, the cells partition a uniform sender share, which gives uniform t. For small cells we use the bound one on the resulting divergence or distance. Hence

    b_j ≤ 2^−100 + 2^−45 [j=K].

For fixed u, ψ_{j,u} is determined by Z_j, the state of stage j and the raw values in the sample at u. In fact the state and sample specify F_j(ω,u), and the differences d in the refined cell are exactly those in Z_j vanishing on the excluded rows and the specified next sample. Evaluating F_j on a difference needs only the current sample with d added there. This proves the assertion also for the final fixed k. For j=1 none of these data depends on σ₀, so a₁=b₁. For j>1 all are constant on C_{j−1,u} by the difference-set property, state lemma and sample refinement. Applying the displayed conditioning identity to the previous stage and its true seed, then Q ≤ c+(Q−c)_+, gives

    a_j ≤ c b_j + a_{j−1},    a_K ≤ c(2^−45 + K·2^−100).

The simulation's public output is constant on each last cell. The probability of σ_K=k in that cell is at least 2^−128(1−ψ_{K,σ_{K−1}}). For either bit y and circuit output D at the fixed k we get

    Pr[D=y, σ_K=k] ≥ 2^−128 (Pr[D=y]−a_K).

Sum this bound over k for the possibly different simulations and functions D, using their common upper bound on a_K. The two choices of y bound the absolute distinguishing advantage against an independent uniform key. Average over msgs and transfer back to the real transcript at additive cost at most 2·2^−108. Average over the public coefficient arrays, paying at most another 2^−120 for bad arrays. This is below 2^−40. A predictor for any one bit can be turned into the test for equality with the corresponding candidate bit by one extra gate. The count check gives over 0.000001·N slack between the claimed threshold and 5.2058232 q, more than one gate. On an independent key this test accepts with probability 1/2, so the required prediction bound follows as well.

## 4. Reproduction and provenance

From the submission directory, with Python 3.11 and a C compiler supporting unsigned 128-bit integers, run

```sh
python3 -B protocol/rowcheck.py > /tmp/row-b
diff -u protocol/rowcheck.txt /tmp/row-b
python3 -B protocol/count.py > /tmp/count-b
diff -u protocol/expected.txt /tmp/count-b
python3 -B weights.py > /tmp/weights-b
diff -u weights.txt /tmp/weights-b
python3 -B tree/filter.py tree/design.json > /tmp/filter-b
diff -u tree/expected-filter.txt /tmp/filter-b
gcc -O3 -march=native tree/sums.c -o /tmp/sums-b
gcc -O3 -march=native tree/clusters.c -o /tmp/clusters-b
python3 -B tree/check.py /tmp/sums-b /tmp/clusters-b > /tmp/tree-b
diff -u tree/expected.txt /tmp/tree-b
```

Construction 8.6 and the generator are adapted from the starter based on Anthropic note 000088. The tree proof uses the ideas of notes 000216 and 000143 with the graded labels of Yukon submission 84b26ebc. I thank lane B for the timed additive-share simulation and the two-region method, and lane A for the finite Gaussian construction and its full equivariance induction. This instance uses lane D's public probe construction and a new short filter with the real-axis sign check in cut.md. All claims follow from the included arguments independently of any previous review.


The two types of conditional AND simulation, their weight tables and the marked-edge reservation argument are adapted from the shared text of lane A's A06, e2505b89-4a5f-4f17-a8a8-43ed02ea94c2, which returned no hosted judgment. I used the version that sends z first at type X and x first at type C. The field here uses a label correlated with the vertex innovation and 102 rounds. The branch recursion, actual supply bounds, distributions of local moves and resulting numerical rates are supplied in this package.
