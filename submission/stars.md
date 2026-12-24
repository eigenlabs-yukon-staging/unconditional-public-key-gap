# From colors to regions

This section adapts the free stars and pairs of note 000216 and the two regions of note 000143. Use ν=.0797545, s₊=.001185, s₋=.000705, g=s₊+s₋=.001890, Δ=s₊−s₋=.000480, P₀=ν/2 and P=P₀−g. Use the cubic tree and one of the seven local rules in cut.md with η=1. A boundary vertex has exactly one neighbor of the opposite color. A pair is an edge between boundary vertices of the same color. A star is a center with three boundary neighbors, all four vertices of one color. Objects are adjacent if an edge joins their vertices.

## Probabilities for moves

Call all negative stars free. Call positive stars and pairs free if adjacent to no negative star. Call a negative pair free if adjacent to no positive star or pair. Thus two free objects of opposite colors cannot be adjacent. For each of the seven shifts, tree/expected.txt certifies free negative and positive star probabilities at least s₋ and s₊, respectively, and both free pair probabilities at least g, at a specified center or edge.
 
Here is a proof of this finite computation. In cut.md also start an upper process U at 6. By monotonicity L^k ≤ M^j ≤ U^k whenever j≥k. An arc is stable at m if both extremes equal m at k=340. For its indicator h, inclusion-exclusion in the nonnegative density D gives

    D_h(x,y) ≥ D_[L^340≥m](x,y) + D_[U^340≤m](x,y) − φ_1(x).

The second term is the lower-process tail at −m for η=−1 and reversed x,y by sign symmetry. The calculation of J at k=339 in sums.c writes lower bounds for both tails, one sign per run. It sums over triples giving outgoing value at least the required threshold. This uses exactly the increasing-function comparison in cut.md. These are bounds on δ times the densities. The start routine in clusters.c subtracts an upper bound for δφ_1(x), takes the positive part and uses the result as its table zero.

For a finite pattern on a subtree of diameter at most ten, require stability on all incoming arcs from outside the subtree. Then all its internal messages have stabilized by step 350, since dependencies move along nonbacktracking paths. For an oriented edge of the pattern look at the branch on its tail side. Store a type (m,B), where m is the outgoing message and B the set of reverse messages giving the specified pattern on this side. An incoming arc from outside starts with its stable m and B the whole alphabet. At a vertex of label l with two child types (a,A),(b,D), the new type has message Ψ_l(a,b) and reverse set

    {c : C_l(a,b,c) has the requested color,
         Ψ_l(b,c) ∈ A and Ψ_l(a,c) ∈ D}.

Omit empty reverse sets. At the joining edge require the two messages each to lie in the opposite reverse set. This test is sufficient, by the recursion from outside to inside and then back. It counts each successful labeling once for a fixed pattern. The matched messages are the actual incoming messages at time 351. The labels may also satisfy the desired color pattern without the stability condition. Omitting those cases is safe.

For each type use the D table of its branch event. Apply the D and P integral recurrences in cut.md with their lower grid bounds, now directly to nonnegative indicators. The tests of reverse sets only combine terms by addition, multiplication and selection. When combining several patterns on one branch, their types need only be exclusive for a given reverse message. Indeed the contribution with that message is a sum of the corresponding indicators. The vertex recursion expands this sum bilinearly. At the final edge each compatible pair specifies a joint pattern, and the patterns summed for any one probability are mutually exclusive.

For clarity, here are the tests in tree/patterns.py. A neighbor of a vertex of the same color can be certified interior by two further neighbors of this color, or boundary by one of each. At a negative vertex adjacent to a positive object, certify that it belongs to no star by checking both of its other neighbors are negative and cannot be centers. Each of those neighbors either has an opposite neighbor and another negative neighbor or has two further negative neighbors of whom at least one is interior and the other interior or boundary. This suffices even if the tests omit other ways of failing to be a center. For a positive vertex adjacent to a negative pair, certify absence from positive stars and pairs by the analogous test with both neighbors positive and interior, neither a center. In the program the latter test uses only the two cases with further positive neighbors. Each test uses distinct colors or distinct counts of interior and boundary neighbors. Swapping different branches gives two disjoint orders, and identical branches are used just once. This proves exclusivity. The patterns extend from each boundary vertex to its immediate neighbors and at most three steps beyond its opposite neighbor. Their diameters are at most ten.

In clusters.c, compute_slice converts δD to δP using the lower noise weights rounded down to scale 2^32. The vertex routine forms the child product grouped by the sum of both grid indices and the reverse index. It uses one label weight and one noise weight for each term of the vertex identity. The D and P tables are on scale 2^35. The final edge uses the product of two such tables with indices exchanged, shifted down by eight bits to scale 2^62 and multiplied by κ² in check.py. Missing bands and omitted tiny weights only lower the result. All bit masks use fewer than 30 types per table. The signed subtraction in start is within 64 bits as all its inputs fit 32 unsigned bits. The remaining mass arithmetic uses unsigned integers with nonnegative sums and products, so a wrap or narrowing could only reduce the certified bound. The code checks the four thresholds against rational outputs. The reproduction commands compare the resulting display with the stated lower bounds.

Give each vertex a fresh independent uniform variable on [0,1). Select each free object when the sum of its variables modulo one is below the desired rate divided by its true free probability. Use rate s₊ for a positive star, s₋ for a negative star and g for pairs of either sign. These are valid thresholds by the bounds just proved. This existence argument is only for the lower bound. Selection depends on the colors within distance six of any member, so the joint Gaussian laws needed at any edge have diameter at most 2(351+6)+1 < 720. The realization of cut.md applies. Take R=1977 as an upper bound for the total radius.

## Two regions

Partition the kernel vertices into X, C and O as specified in simulation.md and lift those markings to the tree. The marking does not enter the selection probabilities. For each sign begin with all vertices of that color.

* Add each selected object of the opposite color whose boundary vertices are in X and whose center, if present, is in C.
* Remove each selected object of this color whose boundary vertices are in C and whose center, if present, is in X.

Apply the transfer in cut.md to membership in the positive region and to nonmembership in the negative region, using the same uniform thresholds for both indicators. On O the indicators agree and remain equal, so exactly one region contains each such vertex. The two resulting regions need not be complementary elsewhere. The argument only requires equivariance under deck transformations, which preserve the marks. The probability p_v of membership in one fixed region is the same as before transfer. Write ρ for the original marginal of that color. Let c_e be the probability of disagreement of the moved membership indicators on the tree plus the slack between ν and the original tree cut probability. Hence on each edge e=uv after transfer,

    Pr[u inside and v outside] ≤ P_uv = (c_e+p_u−p_v)/2.

For both endpoints in O, p_u=p_v=ρ and c_e=ν. For general edges,

    p_v ≥ ρ−3g,   c_e ≥ 2P,   P_uv ≥ P if at least one endpoint belongs to O.

Here is a direct proof, working on the tree before transfer. At a given edge the probability that a move uses this edge internally is at most g. For two like types only the pair of the required color is possible. For two unlike types the star at each possible center has just one allowed color. The two requirements are opposite, so their rates sum to s₊+s₋=g. With an endpoint in O neither kind of move is possible across that edge. Every vertex in a moved object has an incident internal edge. The union bound on its three edges gives the marginal bound.

Fix an edge uv. For a cut on uv to disappear by a change at v, that vertex must be a boundary member of a moved object, with uv its unique cut edge. For each of the two other edges vw at v, consider the possible moves containing vw internally with v a boundary member. They consist of a pair on vw or a star centered at w, according to the types. Their total rate for this edge is at most g. Conditional on selection of any one such object, the neighbors of v other than w are exchangeable for the original colors. Indeed the selection test uses the unmarked tree, preserves the symmetry exchanging the two branches and forces v to have precisely one cut among those two edges. The fixed marks of the object decide only whether that selection leads to a move, independently of the random colors. Thus each specified vw contributes at most g/2 to the probability of losing a cut on uv by a change at v. Summing gives at most g at v, and the same estimate at u. This gives c_e≥ν−2g.

For the **directed** bound, write ν₀ for the true original probability of a cut. Each original direction has probability ν₀/2 by identical original marginals. If u is in O, only v can move, so a given directed cut is lost with probability at most g by the preceding argument. If v is in O, apply the bound at u. Hence the probability on the tree after movement of u being inside and v outside is at least ν₀/2−g. By the two marginal identity this last probability is exactly (c_e−(ν−ν₀)+p_u−p_v)/2. Adding (ν−ν₀)/2 yields P_uv≥ν/2−g=P. This lower bound concerns the coefficient P_uv from the tree. It is valid even when p_v>p_u. The actual probability on the finite graph only needs the upper bound P_uv from transfer.

Write d_v=1 for a gate or root and −1 for a fork. Let ∂O be the edges leaving O, and write ε for the sign of the chosen region (+1 or −1). Then

    (Σ d_v(p_v−ρ) + Σ(ν−c_e))/2
      ≥ (g/2)(|X|+|C|−|∂O|) − εΔ(|X|−|C|).

To see this, consider the total change in signed vertex membership minus edge disagreement before transfer. A moved boundary vertex by itself contributes 1+1−2=0, a center contributes −1−3=−4. Adjacent moved vertices have the same original color by freedom and so add a correction of 2 per shared edge. Distinct moves in a region use disjoint sets of internal edges. Pairs use like types, stars unlike types, and each star edge has only one possible center for the given original color. A center is never a boundary vertex. Thus each move gains at least two even allowing overlaps. Sum expectations over one lift of each edge and vertex, counting incidences with multiplicity. If e_AB counts edges between types A and B, there are at least |C|−2e_CC−e_CO potential centers of type C with all neighbors in X and likewise for X. For the positive region the first kind of center has move probability s₋, the second s₊. All pairs on XX and CC edges have move probability g. Dividing the gains by two gives at least

    s₋(|C|−2e_CC−e_CO) + s₊(|X|−2e_XX−e_XO) + g(e_XX+e_CC).

The cubic degree equations give 3|X|−2e_XX−e_XO = e_XC = 3|C|−2e_CC−e_CO. Substituting gives the stated expression. The other region interchanges s₋ and s₊. All conclusions also hold with s₊=s₋=g=Δ=0, P=P₀ when we make no moves.
