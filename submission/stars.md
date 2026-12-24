# From colors to regions

This section adapts the free stars and pairs of note 000216 and the two regions of note 000143. Use ν=0.0804393, s₊=0.0010261, s₋=0.0007126, g=s₊+s₋=0.0017387, Δ=s₊−s₋=0.0003135, h*=Δ/3=0.0001045, P₀=ν/2, P=P₀−g−2h*=0.03827195. Use the cubic tree and local rule in cut.md with η=1. A boundary vertex has exactly one neighbor of the opposite color. A pair is an edge between boundary vertices of the same color. A star is a center with three boundary neighbors, all four vertices of one color. Objects are adjacent if an edge joins their vertices.

## Probabilities for moves

Call all negative stars free. Call positive stars and pairs free if adjacent to no negative star. Call a negative pair free if adjacent to no positive star or pair. Thus two free objects of opposite colors cannot be adjacent. The following lower bounds for the respective events at a specified center or edge are computed in tree/expected.txt.

| Object | Probability at least |
|---|---:|
| negative star | 0.0007128 |
| positive star | 0.0010264 |
| positive pair | 0.0033856 |
| negative pair | 0.0060832 |

Use the increasing actual process L of cut.md at η=+1. For the purpose of these patterns, call an arc stable at m when L^(N−10)≥m and L^(N+1)≤m. By monotonicity this forces its message to be m at every time in the closed interval [N−10,N+1]. It says nothing about any later time. For its event indicator h, inclusion-exclusion in the nonnegative density D gives

    D_h(x,y) ≥ D_[L^(N−10)≥m](x,y) + D_[L^(N+1)≤m](x,y) − φ_1(x).

The second term is the upper tail at −m of the decreasing process U at N+1 with η=−1 and both Gaussian coordinates negated. The grid computation writes the lower tails needed for inclusion-exclusion as follows. In the first run the row of J_(N−11) supplies the outgoing lower bound for L^(N−10)≥m. In the sign-reflected run the row of J_N supplies the outgoing lower bound for U^(N+1)≥−m. Both use upper-tail indicators, which are increasing in the applicable incoming messages. They are density bounds multiplied by δ. The start routine in clusters.c subtracts the upper bound for δφ_1(x) and takes the positive part for each m.

### Bounds with unresolved exterior arcs

Here is why the remaining mass can still be used. Fix a pattern on a finite subtree of diameter at most ten. On every incoming arc from outside the subtree, keep the entire discrete message history at times N−10 through N+1 for now. These histories and the labels within the subtree are finite-label events. Expand the probability of the desired colors as a sum over labels and exterior histories giving those colors. The internal messages needed at N+1 are determined by these data. Apply the D and P integral identities and grid bounds of cut.md to each term, stopping at the D table for each exterior history. This gives a sum of nonnegative products involving the true exterior D tables at grid points. In particular the grid bound here precedes any change to these tables.

At a fixed grid pair (x,y) these exterior entries δD sum over histories to δφ_1(x). Within the constant histories m reserve the lower masses from the preceding inclusion-exclusion calculation. These histories are disjoint and the individual masses are available. The code uses scale 2^35. Write d for the upper density integer in check.py. The program also checks d−1 is at most the lower density integer. Therefore after the reservations, the remaining mass is at least

    max(0, d−1−sum of reserved integers) / 2^35.

Allocate exactly this much, in any portions from the remaining histories, to an unresolved type with message interval [−6,6]. Discard any excess. Each reserved type gets interval [m,m]. This splitting only acts on numbers at the grid points, where it is valid by distributivity in each nonnegative product. It makes no smoothness assumption about the new masses. Every exterior history represented by a type stays within its interval throughout the time window.

### Propagating the intervals

For a branch of the pattern store a type (I,B), where I is a closed integer interval bounding its outgoing message and B is an interval of acceptable reverse messages. On exterior arcs B is the full alphabet. For two branches with types ([a,A],B₁), ([b,D],B₂) and current label l, use outgoing interval

    [Ψ_l(a,b), Ψ_l(A,D)].

If it is not a singleton, the program widens its upper endpoint to 6 for a requested positive vertex, or its lower endpoint to −6 for a requested negative vertex. Either operation preserves enclosure. Accept reverse value c precisely when the following tests hold.

* For a requested positive vertex, C_l(a,b,c) is positive. For a requested negative vertex, C_l(A,D,c) is negative.
* Both Ψ_l(b,c) and Ψ_l(D,c) lie in B₁, and both Ψ_l(a,c) and Ψ_l(A,c) lie in B₂.

These intersections of monotone preimages of intervals are intervals. The code omits empty ones and checks the interval property. At the joining edge require each of the two outgoing intervals to be contained in the opposite reverse interval, tested at its endpoints.

For the time indices, assign depth zero to an exterior arc. An internal arc has depth one plus the maximum depth of the two arcs feeding it on its tail side, at most ten. By induction its computed interval contains all its messages from N−10 plus its depth through N+1. The induction uses the preceding time at the two child arcs and monotonicity of Ψ. Thus all forward inputs at both times N and N+1 are enclosed. At the joining edge both reverse tests hold at these times. More generally a branch with d internal vertices along its longest path away from the join needs accepted reverse inputs from N+2−d through N+1. This follows from the tests above applied recursively, using time one less to compute the reverse input for each child. The extrema used on the sibling branch are available throughout the required times by the diameter bound. Equivalently, for any path from one exterior arc to a tested vertex the number of internal edges traversed is at most ten, so tracing its inputs back one round per edge never goes before N−10. Hence the accepted joins certify the requested colors for every completion of the exterior interval histories.

For a given completion the distinct pattern cases below are exclusive. In particular, the recursion cannot charge one history twice by assigning incompatible reverse values to the same branch. Both would have to certify their respective colors on the actual reverse history. The aggregate tables in the code are just the sum over those cases, with the child cases expanded by distributivity. This reasoning applies also when two cases explore different depths. To bound each case, first fix its own finite subtree, carry out the preceding argument separately for that case and then sum the resulting lower bounds on disjoint color events.

For clarity, here are the tests in tree/patterns.py. A neighbor of a vertex of the same color can be certified interior by two further neighbors of this color, or boundary by one of each. At a negative vertex adjacent to a positive object, certify that it belongs to no star by checking both of its other neighbors are negative and cannot be centers. Each of those neighbors either has an opposite neighbor and another negative neighbor or has two further negative neighbors of whom at least one is interior and the other interior or boundary. This suffices even if the tests omit other ways of failing to be a center. For a positive vertex adjacent to a negative pair, certify absence from positive stars and pairs by the analogous test with both neighbors positive and interior, neither a center. In the program the latter test uses only the two cases with further positive neighbors. Each test uses distinct colors or distinct counts of interior and boundary neighbors. Swapping different branches gives two disjoint orders, and identical branches are used just once. This proves exclusivity. The patterns extend from each boundary vertex to its immediate neighbors and at most three steps beyond its opposite neighbor. Their diameters are at most ten.

In clusters.c, compute_slice converts δD to δP using the lower noise weights rounded down to scale 2^32. The vertex routine forms the child product grouped by the sum of both grid indices and the reverse index. It uses one label weight and one noise weight for each term of the vertex identity. The D and P tables are on scale 2^35. The final edge uses the product of two such tables with indices exchanged, shifted down by eight bits to scale 2^62 and multiplied by κ² in check.py. Missing bands and omitted tiny weights only lower the result. All bit masks use at most 30 types per table. The signed subtractions in start fit 64 bits since each tail fits 32 unsigned bits, d≤2^30 and each reserved entry is between zero and the actual scaled density by the lower bound proved above. There are only thirteen such entries. The remaining mass arithmetic uses unsigned integers with nonnegative sums and products, so a wrap or narrowing could only reduce the certified bound. The code checks the four thresholds against rational outputs. The reproduction commands compare the resulting display with the stated lower bounds.

Give each vertex a fresh independent uniform variable on [0,1). Select each free object when the sum of its variables modulo one is below the desired rate divided by its true free probability. Use rate s₊ for positive stars, s₋ for negative stars and g for pairs of either sign. Both free pair rates also exceed g+h*. These are valid thresholds by the bounds just proved. This existence argument is only for the lower bound. Selection depends on the colors within distance six of any member, so the joint Gaussian laws needed at any edge have diameter at most 2(162+6)+1 < 342. The realization of cut.md applies. Take R=465 as an upper bound for the total radius.

## Two regions

Partition the kernel vertices into X, C and O as specified in simulation.md and lift those markings to the tree. The marking does not enter the selection probabilities. For each sign begin with all vertices of that color.

* Add each selected object of the opposite color whose boundary vertices are in X and whose center, if present, is in C.
* Remove each selected object of this color whose boundary vertices are in C and whose center, if present, is in X.

One sign is designated the beneficiary, and 0≤h≤h* is a deterministic rate. Both are chosen in Section F of simulation.md. On each edge between two kernel gates, including AND gates and excluding the root, allow an additional move if the edge is a free pair of the nonbeneficiary color. For its modulo-one uniform use the interval immediately following the ordinary pair test, of length h divided by the free probability of this color. Thus an additional pair and an ordinary pair cannot use the same edge. Add both endpoints to the beneficiary region and remove both from the other region. All additions and removals are relative to the original color, applied by union even when several selected objects meet. A vertex in O can only move as part of an additional pair and remains exclusively owned. For the zero-move variant all rates s₊,s₋,g,Δ,h*,h are zero.

Transfer membership in the positive region and nonmembership in the negative region by the common-threshold rule in cut.md. The indicators agree on O before transfer, so agree there afterward with probability one. There is no claim of complementarity elsewhere. All choices depend on the fixed graph and the random blocks locally, equivariantly under deck transformations. The probability p_v of membership at a vertex for the player being charged is the same as on the tree before transfer. Write ρ for its original color marginal. Let μ be the original tree disagreement on an edge and let c_e be the tree disagreement after moves plus the slack ν−μ.

### Directed crossing bound before and after transfer

Fix the region and a lift of the edge with its two distinct endpoints on the tree. In this paragraph X_w is its original membership indicator and Y_w its membership after the moves, still on the tree. Since E X_u=E X_v=ρ, each direction of the original crossing has probability μ/2. Write Q_uv for the probability of crossing in direction u to v on the finite graph after transfer. Then

    Q_uv ≤ P_uv = (c_e+p_u−p_v)/2
                = Pr[Y_u=1,Y_v=0] + (ν−μ)/2.

Indeed the two directed probabilities on the tree have difference p_u−p_v and their sum is c_e−(ν−μ). The upper bound on Q_uv follows from transfer. For the negative region the event of membership at u and nonmembership at v is the reversed directed disagreement of its transferred complement indicator. All lower bounds below concern the pre-transfer expression defining P_uv.

On any given edge the total probability of moves using it internally is at most g+h. For equal eligible marks an ordinary pair of a specified color has rate g. For opposite eligible marks there are at most two possible ordinary stars, one per center, with opposite colors required, at total rate g. An additional pair has rate at most h. At O only the latter can apply. Each moved vertex uses an incident internal edge, so the probability of any movement is at most 3(g+h) and is at most 3h in O.

Fix one endpoint w of the lifted edge and consider the event that the original edge was cut and w moved. A center has no cut edges, so w had to be a boundary member of a pair or star. One of its other two incident edges is internal to that object. For a specified such edge and object, conditional on selection of that object the two other neighbors of the boundary member are interchangeable. The rooted-tree automorphism swapping those branches fixes the object pointwise, preserves the color and selection law, and swaps which of the two edges is cut. The free-object test and the auxiliary uniform sum use no marks. The marks enter only as a deterministic eligibility test on the fixed vertices of the object. They therefore cannot break this conditional symmetry even when neighboring marks differ. Exactly one of those two edges was cut. The global choice of sign and h is fixed and does not affect this exchangeability. This gives probability at most (g+h)/2 per candidate internal edge, counting each possible object separately and summing its rate. For w in O the same bound uses h/2 instead. The two candidate internal edges give

    Pr[X_u≠X_v and w moved] ≤ g+h,   and ≤ h for w in O.

A lost original disagreement requires one of its endpoints to move. A union bound over both endpoints gives c_e ≥ ν−2(g+h) ≥ 2P. On an edge with at least one endpoint in O, the original event X_u=1,X_v=0 can be lost with probability at most h+(g+h). In either orientation,

    Pr[Y_u=1,Y_v=0] ≥ μ/2−g−2h,
    P_uv ≥ μ/2−g−2h+(ν−μ)/2 ≥ P.

This proof also holds when p_v>p_u. It covers lifted loops and parallel edges, since all local counting took place on the tree.

### Gain

Write d_v=1 for a gate or root and −1 for a fork. Let ∂O be the edges leaving O, and write ε for the sign of the chosen region (+1 or −1). Set b=1 for the beneficiary and b=−1 for the other player. Let e_GG count all edges between gates, excluding the root. Then

    (Σ d_v(p_v−ρ) + Σ(ν−c_e))/2
      ≥ (g/2)(|X|+|C|−|∂O|) − εΔ(|X|−|C|) + b h e_GG.

For clarity let M_w indicate that w moves in this region. The change in edge savings, before expectation and division by two, is

    1{X_u≠X_v}−1{Y_u≠Y_v}
       = (2·1{X_u≠X_v}−1)(M_u+M_v)+2M_u M_v.

This identity holds because adjacent moved endpoints can only have the same original color. In summing expectations over a single lift per edge, the single-vertex terms regroup over the three incidences at one chosen lift per vertex by deck invariance. Both incidences of a loop are counted. The last term can be credited to any distinct internal edges of moves. The disagreement slack in c_e cancels when taking expectations. The weight of the membership term is d_v times its signed change.

First omit the additional pairs and consider the total change in signed vertex membership minus edge disagreement before transfer. A moved boundary vertex by itself contributes 1+1−2=0, a center contributes −1−3=−4. Adjacent moved vertices have the same original color by freedom and so add a correction of 2 per shared edge. Distinct moves in a region use disjoint sets of internal edges. Pairs use like types, stars unlike types, and each star edge has only one possible center for the given original color. A center is never a boundary vertex. Thus each move gains at least two even allowing overlaps. Sum expectations over one lift of each edge and vertex, counting incidences with multiplicity. If e_AB counts edges between types A and B, there are at least |C|−2e_CC−e_CO potential centers of type C with all neighbors in X and likewise for X. For the positive region the first kind of center has move probability s₋, the second s₊. All pairs on XX and CC edges have move probability g. Dividing the gains by two gives at least

    s₋(|C|−2e_CC−e_CO) + s₊(|X|−2e_XX−e_XO) + g(e_XX+e_CC).

The cubic degree equations give 3|X|−2e_XX−e_XO = e_XC = 3|C|−2e_CC−e_CO. Substituting gives the stated expression without its last term. The other region interchanges s₋ and s₊. All conclusions also hold with s₊=s₋=g=Δ=0, P=P₀ when we make no moves.

An additional pair moves two boundary gates. For the beneficiary an added boundary gate contributes zero on its own, just like an ordinary added boundary member. The shared edge earns two before division. For the other region a removed boundary gate costs two before division, so the two gates together cost at most four, and the shared edge still earns two. This edge is distinct from every other counted edge. It cannot be a star edge, since every star uses a fork. Ordinary and additional pairs on the same edge are disjoint by construction. Shared vertices do not increase the costs, and extra adjacent moved vertices have the same original color by freedom. Thus each additional pair gains at least one for the beneficiary and loses at most one for the other region. This proves the last term, including when the projected edges are loops or have coincident endpoints on the finite graph.
