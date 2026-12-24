# Circuit and distribution lemmas at the chosen parameters

Here is Construction 8.6 of note 000088 specialized to the one-row units, complete classes, four labels, 16-wise independent masks and one-slot windows used here. All operations are binary unless a larger field is specified. The wire order, coordinate order and gates are fixed by emit_protocol in protocol/count.py. See proof.md for the parameter definitions and for how the local counts below are grouped.

## Row code and positions

Use the position code in probes.md. Its λ outputs at z form the symbol V(row,z), with the row's public coefficients fixed. The symbols agree whenever both the row and the position agree. All subsequent transcript and state statements hold conditionally on the coefficients, which are chosen independently of every other random input.

Alice sends the independent uniform t and σ₀. The Γ groups of t each contain 2^r tiles indexed by r-bit x, each with B consecutive rows. Each class y has one bucket per group, comprising that group's tiles. A segment of level h is an aligned interval of 2^h consecutive rows inside a tile. Each party privately chooses independent switch bits for each segment of positive level h and each prefix of length h−1. To address the row assigned to class y in a tile, start at h=e and choose at level h the half indexed by the setting for the segment and length h−1 prefix of y, plus y_h. Descend through h=1. This is a permutation of rows across classes, since each switch exchanges two paths according to its bit. Two different classes can share a switch only at levels no greater than the first differing letter.

Before the stages the parties compute and store, for each bucket and tile, their assigned row's symbol at their respective secret positions and the route's switch settings. In each bucket Alice independently chooses uniform positions z_b (one r-bit string per label b) and a uniform affine map lab from r bits to two. Her position at tile x is z_lab(x). Bob independently chooses an affine bijection perm on r bits and uses position perm(x).

For this bijection Bob adds a uniform translation after the linear map M_r. Start with M₁=1. At dimension h from 2 through r choose n_h as the first nonzero of floor((W+k₁)/h)+1 independent uniform h-bit vectors, or the last unit vector e_h on failure. Use

    M_h = M'_h M''_h diag(M_(h−1),1).

Here M'' adds a uniform linear form of the first h−1 bits to the last. M' adds (n_h+e_h) times the last bit, using instead the sum of that bit and the first nonzero coordinate's bit when n_h ends in zero. Both are involutions, and M' maps e_h to n_h. Conditional on finding nonzero vectors the linear map is uniform. Indeed after fixing the image of e_h and undoing M', a map fixing e_h is uniquely a lower-dimensional invertible block followed by such a last-coordinate shear. A union bound on failures over dimensions and buckets costs at most BΓr·2^(−W−k₁−1).

## Stages and correctness

A seed for stage j consists of an s-bit sampler π, independent hash coordinates ξ,ζ of m bits each when uniform, and an offset o of length s for j<K or 128 otherwise. Each masked message bit adds a distinct bit of its bucket mask. For bucket index β in the w-bit field, take the mask π₀ plus the first 2(r+e)+2 bits of

    Σ_(j=1)^15 π_j β^j.

Here π₀ has mask length and the other fifteen coefficients have length w each. For a uniform sampler all are independent. The bound in count.py ensures the canonical integer indices 0 through Γ−1 fit in W−e bits, and W−e≤w. Conceptually complete π₀ with independent high bits to a uniform field element, which does not change any observed mask. Evaluating the resulting polynomial at any set of at most sixteen distinct points gives independent uniform values because the square Vandermonde minor on the first powers is nonsingular. Projection to the retained bits preserves this property. No coins for the unused high bits occur in the circuit.

Track revealed switches and, for each bucket, two affine hulls X and P=perm(X), initially empty. In the stage with class y and label b exchange the following values in each bucket, masked as above.

1. Alice sends z=z_b. Bob draws a fresh uniform x*. When z is outside P and x* outside X he sends x=perm^−1(z). Otherwise he sends x=x*. The first case, called regular, is recognized by z outside P and x outside X.
2. Alice sends lab(x) if regular and an independent uniform label otherwise. In the regular case adjoin x,z to the respective hulls and take affine spans. The bucket starts active exactly when regular and the reported label equals b.
3. Descend in tile x through h=e,...,1. A previously revealed switch deactivates the bucket. When active the parties reveal this switch and each sends its own setting plus y_h. Otherwise each sends an independent uniform bit. Call these d^A_h,d^B_h. Inequality of the two bits deactivates the bucket. Continue in half d^A_h. Once inactive the bucket stays inactive.
4. If still active use the stored symbol for this tile, otherwise zero. Concatenate these values in bucket order and pad to d field elements Y_i, d=ceil(λΓ/m).

In value_or_coins and Descent.send, an irregular label or inactive switch report is implemented by adding independent uniform coins to the would-be true value. Such a sum is a fresh uniform report conditional on all previous data and the underlying choices. The program stores each party’s own half choices. Until deactivation both paths coincide, and comparisons to an earlier switch require its revealed flag. Differences after deactivation can never affect success or the record of a revealed switch.

For k from zero to f−1 take ξ_k=ξ^(2^(ηk)), J₀=2^(m−η), and

    x_k = Σ_(i<d) Y_i ξ_k^((J₀^k i) mod C).

Take the first v bits of this vector as x' and the next ℓ_j as x'', where ℓ_j is the next seed length, or 128 for j=K. The hash is x'' plus the first ℓ_j bits of (ζ x',ζ² x',...,ζ^d' x'), d'=ceil(ℓ_j/v). Add o to the prefix of this hash to get σ_j. Output σ_K.

**Correctness lemma.** With equal incoming seeds and states, both parties undo the masks correctly and agree on the reported values, hull updates, switches and active flags. On success the descent selects the same row for both, since both paths use every reported half. Alice's chosen position equals z by the label test and Bob's equals z by regularity. The two Y strings therefore agree even with failures. Induction from the public seed proves agreement on all coins. By construction only the initial strings including all probe coefficients and the masked exchange bits cross between parties. Thus all transcript wires are fixed coordinates of (t, probe coefficients, σ₀, msgs), with msgs the list of masked exchanges.

**Uniform-transcript lemma.** First replace the bijections by exactly uniform affine bijections at the cost above. Conditional on the initial strings and any prior unmasked reports, the remaining secrets are independent subject to the disclosed equations. To see this inductively, each z_b, active switch pair and fresh random replacement is used for reporting only once. For z in P the tile x is fresh. Otherwise each tile inside X is reported with probability 2^−r from x*. With the remaining probability the tile is a uniform point outside X. Indeed affine bijections preserving X pointwise act transitively outside it by extending affine bases, and the prior equations fix perm only on X. This makes x uniform and discloses exactly the new equation perm(x)=z when regular. Likewise a uniform affine label map with its values on X given takes a uniform value at the new point. All active flags and new constraints are determined by the prior reports and the new values. This proves the induction and joint uniformity. Stage masks are fixed by prior unmasked reports and the initial strings, so masking is bijective. Thus the true initial strings and msgs are within the stated statistical distance of joint uniformity.

**State lemma.** Fix msgs. Removing a trial sampler's masks determines each bucket's tile, position z and row by Alice's reported halves. Call the row sampled when the reported label matches and the two reports agree at every level, and write Samp for this set. A particular row and position prescribe all mask bits, hence have joint sampling probability p=2^(−2(r+e)−2). In the true run at the start of j exclude every row in an X tile of the stage's bucket or in a segment where the stage class's switch is already revealed. The state is the excluded set and the stage buckets' hulls. Given this state and a trial seed u, use exactly the sampled, nonexcluded rows with z outside P, the remainder contributing zeros. Write F'_j for the resulting hash and F_j for its offset version. These require only u and those sampled row bits in addition to the state. The offset does not affect the sample or F'_j.

For the actual seed these tests are exactly the success conditions, since the segments checked on success are those containing the addressed row. Hence σ_j=F_j(ω,σ_(j−1)) for the actual input ω. Previous seeds through σ_(j−2) suffice for the state, since masks and msgs determine every prior update. The first state is constant. Every earlier used row is excluded because its level-one switch was revealed and all classes share that switch. These facts still apply when a uniform input is modeled by its two shares.

## Size lemma

All local counts below hold with repeated and constant inputs as emitted. For k-bit vectors, addition costs k, controlled addition, inner product with a starting bit and equality each cost 2k, exchange costs 4k by computing the sum once and reusing it. A decoder recursively forms its half-address indicators then all pairwise products, cost decoder_gates(k) with base costs 0,1. Selecting one among 2^k bits from indicators costs 2^(k+1)−1. Tabulating a multilinear polynomial of degree ≤j at the first H binary indices costs jH per output. Split at the highest active index bit. The first 2^l values use degree j, the remaining H−2^l use degree j−1 and one addition each, with zero additions padded at a singleton as in the code.

* Per block the formula circuit spends I multiplications plus 2I stored-bit additions and J root additions. Add the per-row public coefficients and input gate costs in probes.md. At each level h there are B/2 switches per tile per party. Each costs one coin, 4r gates routing positions down and 4(λ+h−1) routing symbols and previous settings back up. Appending the setting costs nothing.
* Alice's affine label uses 2(r+1) coins per bucket. Her four positions are charged at stages. With label bits l,l' express the position as z_00 plus l and l' times the respective differences from z_00, plus ll' times the sum of all four positions. These three constant vectors cost 4r gates. For each coefficient of ll’ compute one preliminary sum of column bits, two products and their sum as in Alice.draw_positions. When i=0 the preliminary sum folds in the diagonal term x_j²=x_j. Scaling the r-bit vector gives r+4 gates in total. The two linear terms and constant cost 4r(r+1)+r more. Degree-two tabulation costs 2^(r+1)r.
* Bob uses r translation coins. In dimension h each vector uses h coins, h−1 gates for zero testing and 2h for a controlled addition into the choice in reverse order. Use one more gate for n_h+e_h, 2(h−1) for selecting the extra coordinate and h−1 coins for the shear. Applying the two involutions to h columns takes h(6h−4) gates. These terms give the full floor sum in fixed_costs. Tabulation takes 2^r r. For each sibling pair of classes each party tabulates the first polynomial and the sum, saving r per top exchange, paying r times the number of coefficient vectors for the sum. There are B/2 sibling pairs, giving exactly the saved term for the two parties.
* In a bucket-stage charge r coins for z, r for x*, 2(2r+3) for Alice's two affine label bits with random fallback, 3r²−2 for Bob's inverse by reversing all involutions after removing the translation, and 3r to select the tile. Each party selects symbols and settings by decoding r−1 bits, selecting two candidates and choosing between them. This costs decoder_gates(r−1)+(2^(r+1)+1)(λ+e). Scaling the singleton row indicator and using it costs 1+λ. Each party uses mask-length gates for sending and receiving together, two for initial activity and 5e for switch reports and updates, including one coin per level.
* Each party keeps hull pairs with repetitions. The first point is always regular. Before visits three and four, adding the difference of the last regular pair and first pair, or zero on irregularity, to each list entry costs 4r gates to form that vector and 2r per old entry to translate. Each test costs 4r+2 per resulting entry, giving per-visit costs 0, 4r+2, 14r+4, 24r+8. Regularity rules out any earlier disclosure in this bucket at this tile. For each stage of an earlier class first differing at letter i it suffices to check level i. If that stage revealed a shared switch lower down it already revealed the switch at i in the containing segment. Testing equality of tile and segment address and updating activity costs 2(r+e−i)+1 gates per party.
* Mask generation uses the fact that β↦β^(2^j) is linear over the binary field by repeated squaring. A power β^k for 1≤k≤15 is therefore a multilinear function of the bucket address bits of degree at most four after reducing powers of bits. For each sampler basis bit, sampler_columns computes its field multiples of β through β^15 using reduction modulo the specified cyclotomic polynomial. Each mask output is linear in the sampler. To get its coefficient at a chosen monomial in the address, sum its values on supports contained in that monomial. Every proper submonomial occurs an even number of times. Thus the masks method accumulates the coefficients for all ball(W−e,4) monomials from 15w two-entry tables. Making each table costs two gates, and for each monomial there is one addition per mask coordinate per table. Tabulation up to G buckets at degree j costs jG gates per coordinate. At a split G=g+h the two recursive calls cost jg+(j−1)h, and combining costs h. The base cases of degree zero and G=1 use zero and j additions per point respectively, as in the generator. Hence degree four adds 4G gates per coordinate. As a diagnostic, protocol/rowcheck.py evaluates this same circuit on a smaller field with degree four in the address, comparing its gate count and each bucket output against direct polynomial evaluation for one full and three smaller bucket counts. Each own-slot compaction uses λΓ gate additions.
* For multiplying two length-m polynomials, Karatsuba splits off a lower half of size ceil(m/2), using products on both halves and on their sums. When m is odd the last coefficient of the lower half is shared with the sum. Thus the form count kar and recombination count rec obey exactly karatsuba(m) in the program, starting at 1 and 0. Forming each input's linear forms costs kar−m by induction. The middle term needs two additions per coefficient for m−1 coefficients and combining the three terms needs m−2 further additions. Trinomial reduction and squaring each use 2m−2 additions. Starting from forms, to get the product and its forms costs kar+rec+2m−2+kar−m = mul. Adding another product before recombination costs 2kar.
* Compute the forms of the d inputs and the f field points. For each point generate powers 2 through stride, squaring for even exponents. Evaluate the polynomial by ceil(C/stride) Horner steps in the stride-th power. Each coefficient is a sum of products with smaller powers. The Horner product absorbs its coefficient before recombination for 2kar per added product, with d such terms overall per point. Moving to the next field point uses η squarings, including a final unused iteration as emitted. For the last linear map pay for two inputs' forms, d' multiplications and ℓ_j output and offset-length prefix additions. This gives hash0, hash1 and end as grouped in proof.md. Thus cost includes every gate and coin.

## Stage extraction

We give all details needed from the extraction proposition of note 000088, using the multiplicity bound of probes.md and the parameters of proof.md. For distributions on ℓ bits write D_ι(P) for the sum of positive excesses above (1+ι)2^−ℓ per point. The distance from uniform is at most ι+D_ι. Use ι=1/16 before the last stage and 2^−45 in the last. For a fixed stage put

    T_j=fm−v+ceil(log(d'/(4ι))),   ε'=C(f−1)2^−η,   ε''=C 2^((f−1)η−fm).

**Condenser.** For a finite set A of field vectors Y, the expected number of different x vectors over uniform ξ is at least (1−ε'−(|A|−1)ε'')|A|. Write J=2^(m−η) and

    D=2^m−C(f−1)J−C floor((|A|−1)/J^(f−1)).

Assume A nonempty and D positive. Define Y^(k)(X)=Σ_(i<d) Y_i^(J^k) X^((J^k i) mod C). At ξ this equals x_k^(J^k) since ξ_k^(J^k)=ξ. If there are fewer than D|A| distinct joint points (ξ,Y^(0)(ξ),...,Y^(f−1)(ξ)), linear algebra gives polynomials ψ_i of degree below D, indexed by 0≤i<|A| and not all zero, such that for every Y in A,

    Σ_i ψ_i(X) Π_(k<f) Y^(k)(X)^(i_k)

vanishes at all field points. Here the i_k are the base-J digits with unbounded last digit, i=Σ i_k J^k. Each distinct joint point gives one equation on D|A| coefficients. The displayed polynomial has degree below 2^m by the definition of D and hence is identically zero. Divide out the common gcd of the ψ_i. At a primitive C-th root θ, the powers in Y^(k) reduce so that Y^(k)(θ)=Y^(0)(θ)^(J^k). The degree of θ over the field is (2C/3)/gcd(2C/3,m) by the order proof in proof.md, at least d by count.py. Thus the distinct values Y^(0)(θ) are |A| roots of the nonzero polynomial Σ ψ_i(θ) Z^i, impossible. Divide the joint point bound by 2^m to obtain the claim.

**Hash lemma.** Suppose X is a real random variable paired with Y and E[2^X 1{Y=y}]≤1 for each y. Then averaging over independent hash seeds gives

    E D_ι(hash(Y)) ≤ E min(1,2^(T_j−X)) + ε' + 152·2^(T_j) ε'' + 2^−108.

Indeed let P be the law of Y and P_ξ the induced law of x. For b>0,

    E_ξ ||(P_ξ−b)₊||₁ ≤ E(1−b 2^X)₊ + ε' + min(1, ε''/b).

Truncating P at b removes at most the first term by the hypothesis at each y. The remainder is a mixture of measures placing b at each point of sets of size ≤ceil(1/b). Divide by b and use that the unit cube intersected with the coordinate sum bound ceil(1/b) has integral vertices, since two fractional coordinates permit opposite perturbations and one permits a single perturbation. The average mass is ≤1. Apply the condenser to each such set, counting excess as b times the number of lost distinct points, and use convexity.

Now set b₀=2^(−T_j−1), P'=min(P_ξ,b₀). Let P'' be its image under the final linear map, U uniform of the same mass. A nonzero output character with index α pulls back to the linear form α·x'' + Tr(g_α(ζ)x'), where g_α is a nonconstant polynomial of degree ≤d' by nondegeneracy of the field trace pairing on each block (pad the last block with zeros). The x'' part determines α, so each form occurs for at most d' pairs (α,ζ). Parseval, averaging over 2^v choices of ζ, gives

    E_ζ 2^(ℓ_j) ||P''−U||₂² ≤ d' 2^(fm−v) ||P'||₂² ≤ 4ι 2^(T_j) ||P'||₂².

Thus using (y−ι)₊≤y²/(4ι) on scaled deviations from U, expected divergence at fixed ξ is at most

    ||(P_ξ−b₀)₊||₁ + ||P'||₂²/(2b₀) = (1/b₀) ∫₀^b₀ ||(P_ξ−b)₊||₁ db.

Apply the excess estimate. The average of (1−b 2^X)₊ is at most min(1,2^(T_j−X)). Splitting the last term at 2^−108 b₀ and integrating gives ≤2^−108+76 ε''/b₀, proving the lemma.

**Row bound.** Fix a row's coefficients. For each row value x let mult(x) be its codeword multiplicity, the number of row values with the same full table of symbols. On erasing any k+4 positions there are at most 2^(λ(k+4)) distinct codewords agreeing with given symbols on the remaining positions, since the erased vector symbols specify the rest. We use this bound also when fewer positions are erased.

**Extraction proposition.** Let A be a set of original public strings t with fixed initial seed, state and excluded row values, with log |A|≥H_j, where p is the position sampling probability and

    χ=λ+r+120, ν=2^19, M=2^(4λ+1), H_j=νχ/p+(q/L) log M+q(u₀+2^−29)+216.

The average divergence is at most 2^−105 plus the fraction exceptional in A.

Choose t uniformly in A. Fix an ordering of rows. For each row a, let P_t(a,z) be the conditional probability of its actual symbol at z given the preceding rows. Put G_t(a,z)=0 on positions in the corresponding bucket's hull P. Else set

    G_t(a,z) = −log(2^−χ + (1−2^−χ) P_t(a,z)).

This lies between zero and min(χ,−log P_t(a,z)). Excluded rows contribute zero. For any fixed preceding rows, sum Π_z 2^(−G_t(a,z))/mult(t_a) over possible current rows. Erase the hull of at most four positions, and erase others independently with probability 2^−χ. Independently sample target symbols at each position from their conditional distributions. The sum is the expected weighted count of rows agreeing with the targets on all unerased positions. Each full codeword has combined weight at most one, even for restricted rows. With k additional erasures the number of compatible codewords is at most 2^(λ(k+4)). Taking expectation gives at most 2^(4λ)(1+2^(λ−χ))^(2^r) ≤ M by 1+x≤exp(x). Summing from last row to first gives

    Σ_(t∈A) 2^(−ΣG_t)/Π_a mult(t_a) ≤ M^(q/L).

On nonexceptional strings the multiplicity product is at most 2^(q(u₀+2^−29)) by probes.md. Therefore the fraction in A of nonexceptional strings with ΣG_t<νχ/p is at most 2^−216, in particular at most 2^−108. Call all remaining nonexceptional strings good. For exceptional strings pay their probability using the trivial bound one on the hash error.

Sum G_t over sampled rows at their addressed positions to obtain X. For fixed good t and uniform π, X/χ is a sum of 16-wise independent [0,1] variables, one per bucket, with mean at least ν by the state lemma. For fixed π the successful buckets are fixed on A and all sampled but unsuccessful contributions vanish. For a given y the event Y=y prescribes every successful symbol. Thus 2^X 1{Y=y} is bounded by the product over successful rows of the prescribed-symbol indicators divided by their actual conditional probabilities. Each factor has conditional mean at most one given earlier rows, so backwards expectation proves the hash lemma's hypothesis. Averaging it over π and using the tail and parameter calculations in Section 2 of proof.md gives the asserted divergence estimate.


## Graph reduction lemma

We only need a topological numbering, every gate reading two different nodes and every gate except the last read by another. Write q′ for the input count and q₀ for the unread count.

\subsection{The kernel}

Consider a circuit graph of size $S>q'$ in which $q_0$ inputs are not read. We first construct a directed graph $\widehat G$ that has vertices of degree three instead of fan-out. As vertices we take the gates, the inputs that are read, and one new vertex, the \emph{root}, which receives an edge from the output. The \emph{successors} of a node are the gates that read it. A node with one successor is joined to it directly. If a node has $f\ge2$ successors, we add a directed path of $f-1$ \emph{fan-out vertices} that starts at the node. There is an edge from the $i$-th of them to the $i$-th successor in the order of the gates, plus an edge from the last one to the last successor. The \emph{time} of a gate is its number. The $i$-th fan-out vertex is assigned the same time as the $i$-th successor. Times do not decrease along directed edges.

The degree is three for gates and fan-out vertices and is one for all other vertices. There are $S-q'+q_0+1$ fan-out vertices, as can be seen by comparing in-degrees and out-degrees. Add a loop at the root, ignore the directions, and delete vertices of degree one as long as there are any. The resulting graph is the $2$-core. It is a subdivision of a connected cubic multigraph $G$, the \emph{kernel} of $\widehat G$. The difference between the numbers of edges and vertices is preserved by the deletions and by the subdivisions. Therefore $G$ has
\begin{equation}\label{eq:kernel-size}
N=2(S-q'+q_0+1)
\end{equation}
vertices, one of which is the root. Apart from the added loop, every edge of $G$ corresponds to a path in $\widehat G$, which is closed if the edge is a loop. This path and the deleted trees attached to its inner vertices form a \emph{piece}. The pieces partition the edges of $\widehat G$.

There is a directed path from every vertex to the root; hence each deleted tree is a read-once formula whose output enters an inner vertex of the path of a piece. An inner vertex that is a gate (an \emph{inner gate}) has one incoming and one outgoing edge on the path. At an inner fan-out vertex, both edges on the path are outgoing. This means that the path either is directed or consists of two directed paths that start at its only inner fan-out vertex.

\subsection{Pieces with many inputs}

A random coloring of $G$ divides the inputs evenly only if no piece contains many of them. The \emph{redundancy} of a piece whose path has $k$ inner vertices is its number of inputs minus $\min(k,2)$. A circuit graph is \emph{reduced} if all pieces have redundancy $0$ or, equivalently, if every path has at most two inner vertices and every deleted tree is a single input. For a reduced circuit graph, the path of an edge $uv$ has, up to reversal, one of the forms
\[
u\to v,\qquad u\to\bullet\to v,\qquad u\to\bullet\to\bullet\to v,\qquad u\leftarrow\circ\to v,\qquad u\leftarrow\circ\to\bullet\to v,
\]
where each inner gate $\bullet$ and each inner fan-out vertex $\circ$ also receives an edge from an input.

\begin{lemma}\label{lem:reduce}
Let $A(\omega,p)$ be computable on a circuit graph of size $S>q'$, and let $s\ge1$ be an integer. Then at least one of the following holds.
\begin{enumerate}[label=\textup{(\roman*)}]
\item There is a set $J$ of inputs with $s<|J|\le4s$ such that, for each $p$, fixing the inputs in $J$ gives at most $2^{|J|-s}$ different subfunctions of $A(\cdot,p)$.
\item By appending at most $s$ gates one obtains a reduced circuit graph on which $A$ is computable and in which the same inputs are read.
\end{enumerate}
\end{lemma}

\begin{proof}
Consider $k$ consecutive inner vertices of the path of a piece, and fix the inputs of their formulas. These vertices then apply a function of one bit to the value that enters along the path, or they send two constants along it. There are at most $2^{\min(k,2)}$ possibilities. We distinguish three cases.

\emph{Some piece has at least $s+2$ inputs.} The inner vertices of its path and their formulas form a binary tree, which we root at an inner vertex next to an end of the path. Let $J$ be the set of inputs of a minimal subtree with at least $s+2$ inputs. Then $|J|\le2s+2$, and there are at most four subfunctions.

\emph{There is no such piece, and the total redundancy is at least $s$.} Choose pieces of positive redundancy until their total redundancy is at least $s$, and let $J$ be the set of their inputs. The number of inputs of each is at most three times its redundancy, so $|J|\le3(s-1)+s+1$, and (i) holds.

\emph{The total redundancy is less than $s$.} It suffices to show that a positive total redundancy can be decreased by appending a gate that reads the output and another node $v$, and passes on the value of the output. This preserves the conditions on the numbering. In $\widehat G$ it subdivides the edge into the root and the edge that takes the value of $v$ to its last successor, and joins the two new vertices.
\begin{itemize}
\item If some formula contains a gate, let $v$ be a node that its last gate reads. A path with $k$ inner vertices is replaced by three paths: two that together have $k-1$ inner vertices, and one that has two.
\item Otherwise some path has $k\ge3$ inner vertices. If one of them is a gate that is read by another of them, let $v$ be this gate. If not, they are a fan-out vertex and two gates, which are the only successors of an input $v$. In both cases the path is divided between two inner vertices.
\end{itemize}
The sum of $\min(k,2)$ over all pieces increases, and the number of inputs stays the same.
\end{proof}
