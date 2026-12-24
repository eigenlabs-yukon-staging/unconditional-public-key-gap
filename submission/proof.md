# A timed simulation with two additive shares

We prove the scores **131072 and 4136/3125**. All logarithms are base two except ln. Decimal bounds are exact.

## Verification map

* **Claim 0.** Section 1 instantiates the row code and proves injectivity. The stages and size lemma in construction.md give agreement on every coin string and the exact cost D. In protocol/count.py, emit_protocol specifies the wires and cost evaluates the count without enumerating them. The integer check gives D(Γ)≤N=2^131072, with 65668 bits in N−D(Γ).
* **Claim 1, cut and codes.** The recurrence in cut.md and the pattern joins in stars.md give disagreement ≤.0791989 and bias ≤.0000009. The last line of probabilities in tree/expected.txt bounds the free stars and pairs. The short filter in cut.md uses the 67 Bernstein intervals and radius 5452 checked by tree/filter.py. The 114 cases in weights.py justify the code inequalities of simulation.md C and E.
* **Claim 1, simulation.** Section D in simulation.md counts usable incidences and the exceptions. Section E charges new linear forms separately. Split rates differ by color only at gates with two usable inputs. Their difference decreases as the number of external arguments rises above 2n. In stars.md the sum of local errors is paid by the count of potential stars, leaving P≥.03537755. Section F controls the resulting imbalance, sums the credits and proves concentration. The last tests in protocol/count.py cover every nonlinear piece type and give at least 6122·10^−12 per input bit before additive constants. Section A converts the charges to timed records.
* **Claim 1, transcript and key.** Sections 2 and 3 apply stage extraction to the records and sum the final cell inequality over every candidate key. The last advantage comparison in protocol/count.py is below 2^−40. The prediction reduction uses one more gate, covered by 5.2941008q/N≥1.323520138736>1.323520.

Each diff below has empty output on success. The tree check can take several hours. The vector-width flag is optional. Only standard output enters the comparisons.

From the submission directory, with Python 3.11 and C and C++17 compilers supporting unsigned 128-bit integers, run

```sh
python3 -B protocol/count.py > /tmp/count-b
diff -u protocol/expected.txt /tmp/count-b
python3 -B weights.py > /tmp/weights-b
diff -u weights.txt /tmp/weights-b
python3 -B tree/filter.py tree/design.json > /tmp/filter-b
diff -u tree/expected-filter.txt /tmp/filter-b
gcc -O3 -march=native -mprefer-vector-width=512 tree/sums.c -o /tmp/sums-b
g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 tree/clusters.cpp -o /tmp/clusters-b
python3 -B tree/check.py /tmp/sums-b /tmp/clusters-b > /tmp/tree-b
diff -u tree/expected.txt /tmp/tree-b
```

## 1. The honest protocol

The exponent A is 131072 and N = 2^A. Use r = 65380, interleaving λ = 4r, g = c₀ = 0, so the internal bucket parameter a equals r. The r labels are the coordinate functions in increasing index order from zero. For h = r/2 and each pair 0 ≤ i < i′ < h in lexicographic order take one formula. Its left child is a left-associated product tree of the first h coordinates in order omitting i,i′. Its right child takes the second h coordinates in order omitting h+i,h+i′. Join the two children at the root. Use the stored bits on every non-root vertex as in the base-code definition. No preliminary sums are needed. The number of leaves per formula is r−4. There are J = h(h−1)/2 formulas and I = J(r−5) internal vertices in total, b = 2I+1 raw bits per block and L = λb bits per row.

For a non-root vertex, the highest-degree product Ω in the injectivity lemma of construction.md is the square-free monomial on the leaves outside its subtree. Its support contains h−2 coordinates in one half and strictly fewer in the other. The two omitted coordinates on the fuller half identify i,i′. Taking the complement in that formula's leaf set now recovers the exact subtree. Distinct subtrees of a full binary tree have distinct leaf sets by disjointness or proper containment. Thus these nonconstant monomials are independent, the code is injective and the entropy loss is zero. No input string is exceptional.

Use all length-e words, e = 48, as classes in lexicographic order. In every class use labels 00,01,10,11 in order. There are B = 2^e classes and K = 4B = 2^50 stages. Set W = A, k₁ = 128, d₀ = 1, θ = 2, κ = 0. Use μ = 1, f = 7, C = 3^A, η = 2A+120, w = m = v = 2·3^13 in every stage. Use the increasing polynomial basis modulo X^m + X^(m/2) + 1. This is the cyclotomic polynomial of index 3^14. In general the order of 2 modulo 3^(t+1) is 2·3^t since the 3-adic valuation of 4−1 is one, cubing increases this valuation by exactly one by the binomial expansion, and 2 has even order. Thus the Frobenius orbit of a primitive root has the full degree. This proves irreducibility and the order fact also used for C in the condenser.

Use Γ = groups from protocol/count.py. With G groups let D(G) be cost(G) in that file. Explicitly Γ = floor((N−D(0))/(D(1)−D(0))). The length of the public random string t is q = ΓB2^r L. The initial seed length is ℓ₀ = 2s + 2m where s = 2(r+e)+2+w. We use n = q+ℓ₀ for the number of independent input bits to the circuit after the masked messages and trial key are fixed.

The procedure emit_protocol in protocol/count.py specifies the honest circuit with inputs owned by the indicated parties. The procedure is mathematical pseudocode using finite lists, arbitrary integers and unbounded indexing throughout. Its instantiation far exceeds physical address spaces. It calls build in the same file with the exact parameters above. The builder and its gates specify all choices of wires, coins and order. The count and inequalities run separately in ordinary Python without enumerating the circuit. The valid-parameters checks in count.py apply to every stage. In particular each has Γ buckets and d = ceil(λΓ/m), and the largest output length is ℓ₀. The correctness and size lemmas in construction.md give agreement for every choice of coins, including bucket failures, and show that every public wire is a fixed coordinate of (σ₀,t,msgs), with msgs the masked messages.

### Exact count

D(G) evaluates the size lemma including every coin and both parties. The grouping below explains the reductions of its sums.

* Each unit has pass cost 2λ(3I+J) for the two sides. All classes have equal length, so the combined routing term is e(4λ+4r+2e−1). The parents at level e−1 give a sum of 1/2 in the savings formula. The two position counts include Bob's full floor sum.
* There is one bucket per group in each stage. The four hull costs occur B times apiece. For an unordered pair of classes the one coming later checks all four earlier stages in each of its own four stages. There are 2^(2e−i−1) pairs first differing in position i, from choosing the earlier word with a zero there and an arbitrary suffix for the later word. This gives the sum called revealed.
* Each stage uses w tables and degree one for masks. Compaction costs λG per party. In the hash count let c = floor(sqrt(C))+1. The cost of a squared power compared to a general multiplication saves kar(m)+rec(m), applied floor(c/2) times. The coefficient of d is 2f·kar(m)+kar(m)−m. The remaining constant terms are hash0, except the output multiplication, output and offset terms. The pairs (output length, offset length) are (ℓ₀,s) for K−2 stages, (s+2m+128,s) once and (128,128) once. The factor two in D(G) applies to all these per-party stage costs.

The single ceiling depending on G is evaluated exactly. The formula for choosing Γ also works since ceil(Gx) ≤ G ceil(x) for nonnegative integers G. The computation directly checks the final comparisons

    D(Γ) ≤ N,      (4136/3125) N ≤ 5.2941008 q.

Thus it suffices to handle any distinguishing circuit of fewer than 5.2941008 q gates. Its trial key k will be fixed during the proof. The uniform-transcript lemma gives statistical distance at most 2^−108 from independent uniform (σ₀,t,msgs), by the last comparison for the permutations in count.py. In both distributions the real key is the same deterministic function σ_K of these data.

## 2. Extraction at a stage

Fix msgs. Use the definitions of state, excluded rows, sampled rows and F_j in construction.md. All bounds below hold for every j and for these fixed messages. Because μ = 1 and κ = 0, every bucket has its own slot and overflow is impossible. Fixing the compacted string therefore fixes every successful symbol for a fixed sampler and state.

Let H = q/2^36. On any set of at least 2^H strings t with σ₀, stage state and values in the excluded rows fixed, and with t uniform on this set, the average over a uniform input seed u of the divergence of F'_j(t,u) in the extraction proposition is at most 2^−105. We give the details of the constants. Use χ = 5r+120 and ν = 2^120. Here r+λ−χ=−120, and the row bound in construction.md gives log M < 1. Thus the checked inequalities in count.py give

    H_j ≤ νχ 2^(2(r+e)+2) + q/L + 216 < H.

The cutoff of 2^−108 in the hash lemma uses 108 ln 2 < 76. Combining that absolute error with the Markov failure contributes at most 2^−107.

For clarity, the tail expression in that proposition can be bounded directly here. For each string passing its Markov step, X/χ is a sum of pairwise independent variables in [0,1], one per bucket, with mean d₁ ≥ ν. Its variance is at most d₁. Since 2(T+108) ≤ νχ, Chebyshev gives probability at most 4/ν that X ≤ T+108. On the complement min(1,2^(T−X)) ≤ 2^−108. This replaces the entire tail sum in the proposition. The checker uses the maximum seed length and smaller final iota when bounding T, and verifies both ε' and 152·2^T ε'' are at most 2^−108 each. This gives the stated bound by the three steps of the extraction proof.

We will disclose the excluded rows, and also the sampled rows for the next stage at one specified seed. There is a deterministic size bound. In each group an earlier stage can reveal switches only in one tile, while the hull of the current bucket contains at most four points. All classes have exactly one bucket per group. Hence the excluded rows together with that next sample lie in at most K+5 tiles per group, at most 2^−100 q bits by count.py. This bound does not require independence from msgs. To specify their values in a counting argument one can send the contents of rows used in successive stages up through j−1, in a fixed order without repeats. The states and the rows used at the next step are determined by the earlier seeds, and each of those used rows is excluded at j. Send the remaining excluded rows and the specified sample last. Decoding is deterministic from σ₀, msgs and that specified seed. The resulting record can be padded to floor(2^−100 q) bits. Alternatively, one may send σ₁ through σ_{j−1} first, at an extra cost of at most Kℓ₀ < 2^−100 q. We allow twice the first bound.

## 3. From timed communication to alternating extraction

We work at fixed msgs and k. Give the two simulated players independent uniform q-bit strings a and b with t = a+b. The seed σ₀ is independently uniform. Let ω denote (a,b,σ₀). The simulated output is the original circuit on (t,σ₀,msgs,k). A deterministic two-party simulation is sufficient. The players first make public some functions of their separate shares, independent of σ₀. They then receive σ₀ publicly and run a fixed schedule of K consecutive intervals of local operations and transmissions. By the end the output bit is public. In interval j designate one player as the sender for the proof, alternating from one interval to the next. Either player can actually transmit at any time.

Here is the exact sufficient property we use. With σ₀ and the receiver's share fixed, partition the sender's possible shares by

1. the public simulation transcript through the end of interval j−1, including the initial public functions, and
2. a list of sender data determined by that transcript, the sender's share and σ₀, sufficient to simulate the sender throughout interval j as a function of the incoming messages.

For interval one this list must be determined by the share and initial public functions alone. The data may omit any information the replay gets from σ₀ and the transcript. The simulation below uses a list of old local bits actually read within the interval. We require that, except on a fraction at most 2^−108 of ω, the number of possible records of these two items on this good set is at most 2^(q−5·10^−11 n), for each fixed receiver and σ₀. More precisely the exceptional probability is over all ω, and the counting bound on the remaining records is uniform in the fixed values. We give the simulation achieving this in simulation.md. No exceptional point is removed from the partition.

Write Z_j(ω) for the set of differences d of sender shares that keep both items unchanged. Such a change adds d to t. The whole transcript through interval j is unchanged by replay. At j=1 the difference set is independent of σ₀. At j>1, Z_j is unchanged when the other share is varied within its previous part, meaning the part at j−1. Indeed this variation fixes the transcript through interval j−1. For fixed σ₀ every transcript prefix has a rectangular preimage in (a,b) because at each transmission the condition on the next message restricts only the transmitting share given the prefix. Thus the set of alternate sender shares compatible with this prefix is unchanged. The list in item 2 depends on the receiver only through that prefix. This proves the difference-set assertion even for gates evaluated with additive shares.

For an output seed u' of stage j refine the above partition by the values of t on the excluded rows of stage j and the sampled rows of stage j+1 at u'. Use an empty sample when j=K. Denote the resulting cell by C_{j,u'}(ω), keeping σ₀ and the receiver fixed. As in the state lemma, agreement on the excluded rows at ω ensures agreement on all earlier seeds by induction through the rows used previously. This fixes the state of stage j and, when present, the state of stage j+1. Thus the refinement really is a partition. On each cell t ranges uniformly and injectively as the sender share ranges uniformly. By Section 2 and the record bound, the probability that its size is below 2^H is at most

    2^−108 + 2^(H + 2·2^−100 q − 5·10^−11 n) ≤ 2^−107.

Indeed each small cell containing a good point is specified by one of the counted records and the extra disclosures. The exceptional set only pays for the probability of bad points. This applies to every fixed u'.

### Induction with the true seed

We include the probability argument since all stages use the same public string. For a seed u define

    Q_j(ω,u,u') = 2^ℓ_j Pr[F_j(ω',u)=u' | ω' uniform in C_{j,u'}(ω)].

Here F_j takes the raw string, the state at ω' and the specified seed u. Write c = 17/16. For j<K let ψ_{j,u}(ω) = (1−c/Q_j(ω,u,F_j(ω,u)))_+. Its denominator is positive since ω itself is in the indicated cell. At j=K take ψ_{K,u}(ω) = (1−Q_K(ω,u,k))_+. Put b_j = E_{ω,u} ψ_{j,u}(ω) for independent uniform u, and a_j = E_ω ψ_{j,σ_{j−1}}(ω).

For either fixed u or u equal to the true seed, and any G(ω,u') constant on the cells for that u', conditioning separately for each u' gives

    E_ω G(ω,F_j(ω,u)) = E_{ω,u'} Q_j(ω,u,u') G(ω,u'),

with independent uniform u' on the right. This uses constancy of u on a cell. In particular for j<K, the mean of ψ equals the mean of (Q_j−c)_+ over ω,u'. For an independent u, fix the sampler part of u'. This fixes the cell given ω. The offset of u XORs exactly that many bits into the corresponding positions of F'_j. Averaging over the offset and the remaining bits of u' makes the tested value uniform on all ℓ_j bits. Thus the average excess is the divergence in Section 2. For j=K, the offset randomizes all 128 bits of the fixed k and the mean deficit is statistical distance, bounded by that divergence plus 2^−45. For small cells we use the bound one on the resulting divergence or distance. Hence

    b_j ≤ 2^−100 + 2^−45 [j=K].

For fixed u, ψ_{j,u} is determined by Z_j, the state of stage j and the raw values in the sample at u. In fact the state and sample specify F_j(ω,u), and the differences d in the refined cell are exactly those in Z_j vanishing on the excluded rows and the specified next sample. Evaluating F_j on a difference needs only the current sample with d added there. This proves the assertion also for the final fixed k. For j=1 none of these data depends on σ₀, so a₁=b₁. For j>1 all are constant on C_{j−1,u} by the difference-set property, state lemma and sample refinement. Applying the displayed conditioning identity to the previous stage and its true seed, then Q ≤ c+(Q−c)_+, gives

    a_j ≤ c b_j + a_{j−1},    a_K ≤ c(2^−45 + K·2^−100).

The simulation's public output is constant on each last cell. The probability of σ_K=k in that cell is at least 2^−128(1−ψ_{K,σ_{K−1}}). For either bit y and circuit output D at the fixed k we get

    Pr[D=y, σ_K=k] ≥ 2^−128 (Pr[D=y]−a_K).

Sum this bound over k for the possibly different simulations and functions D, using their common upper bound on a_K. The two choices of y bound the absolute distinguishing advantage against an independent uniform key. Average over msgs and transfer back to the real transcript at additive cost at most 2·2^−108. This is below 2^−40. A predictor for any one bit can be turned into the test for equality with the corresponding candidate bit by one extra gate. The count check gives over 0.0000001·N slack between the claimed threshold and 5.2941008 q, more than one gate. On an independent key this test accepts with probability 1/2, so the required prediction bound follows as well.

## 4. Sources

Construction 8.6 and the code generating its gates come from the challenge starter, based on Anthropic crypto note 000088. We excerpt the relevant parts, change the extraction cutoff, and use a different instance and theorem. The cubic rule uses the proof and integer recursion of note 000216 with graded labels and the spectral construction in the last section of cut.md. The transfer proof, the forest, probability weights and rank method adapt note 000143. The sources for those two notes are in anthropics/crypto-notes commit a9d52cd52f439085d5bcb306a8c318cd258878e9, directories notes/000216-cubic-bisection-tree-bound and notes/000143-beyond-five-n-gates, under CC0-1.0 or MIT. All invoked nonstandard arguments and finite evidence are supplied locally. In particular we do not invoke a bound for sumset extractors as a bound for this protocol.


The Gaussian filter uses the rational interpolation and Bernstein approach of our earlier work with new coefficients and new verification at τ=.027. The proof uses the paired-omission construction and joint work on two regions, Gaussian realizations, interval comparisons and calibration by additional pairs. This version adds a separate ownership indicator at each port of certain AND gates. The chosen input can be shared privately or revealed to both players depending on the marking of the opposite endpoint. A change of the input code makes the benefit uniform in that input. It also gives a 26-label monotone rule specified by tables, a consecutive comparison for the last ten transitions, an integer computation indexed by the two messages on each pattern edge, and new code weights and path bounds. The tables were chosen by numerical optimization. Their properties are proved directly from the tables. The optimization is not a premise.

The scaled difference of rates and refined count of lost basis arguments use work by our team on the earlier two-incidence simulation. This version also uses the direction of the code at a gate with three selected neighbors, stronger ternary bounds, and 2^50 intervals with the corresponding replay and concentration estimates.

This variant changes the arc coefficient and the rule thresholds, increases the number of rounds to 2310, and groups equal update types before convolution on the finer grid. It uses a new finite filter and changes the split rates in accordance with the measured supplies. The latter are all rounded down before use.

This combines the team’s 2310-round certificate with a new count of pieces charging two uncovered AND arguments. Those edges increase the number of available gate pairs. The resulting improvement in the coding multiplier pays the excess cost of the same pieces. The stronger tilt uses the rank-one boost even on a chosen input.
