# From colors to regions

This section adapts the free stars and pairs of note 000216 and the two regions of note 000143. In this section only, write ν=0.0805542, s=0.000653, P₀=ν/2 and P=P₀−2s=0.0389711. Use the cubic tree and local rule in cut.md with η=1. A boundary vertex has exactly one neighbor of the opposite color. A pair is an edge between boundary vertices of the same color. A star is a center with three boundary neighbors, all four vertices of one color. Objects are adjacent if an edge joins their vertices.

## Probabilities for moves

Call all negative stars free. Call positive stars and pairs free if adjacent to no negative star. Call a negative pair free if adjacent to no positive star or pair. Thus two free objects of opposite colors cannot be adjacent. The following lower bounds for the respective events at a specified center or edge are computed in tree/expected.txt.

| Object | Probability at least |
|---|---:|
| negative star | 0.0006532 |
| positive star | 0.0008619 |
| positive pair | 0.0029811 |
| negative pair | 0.0052981 |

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

Give each vertex a fresh independent uniform variable on [0,1). Select each free object when the sum of its variables modulo one is below the desired rate divided by its true free probability. Use rate s for stars of either sign and 2s for pairs of either sign. These are valid thresholds by the bounds just proved. This existence argument is only for the lower bound. Selection depends on the colors within distance six of any member, so the joint Gaussian laws needed at any edge have diameter at most 2(126+6)+1 < 270. The realization of cut.md applies. Take R=411 as an upper bound for the total radius.

## Two regions

Partition the kernel vertices into X, C and O as specified in simulation.md and lift those markings to the tree. The marking does not enter the selection probabilities. For each sign begin with all vertices of that color.

* Add each selected object of the opposite color whose boundary vertices are in X and whose center, if present, is in C.
* Remove each selected object of this color whose boundary vertices are in C and whose center, if present, is in X.

Apply the transfer in cut.md to membership in the positive region and to nonmembership in the negative region, using the same uniform thresholds for both indicators. On O the indicators agree and remain equal, so exactly one region contains each such vertex. The two resulting regions need not be complementary elsewhere. The argument only requires equivariance under deck transformations, which preserve the marks. The probability p_v of membership in one fixed region is the same as before transfer. Write ρ for the original marginal of that color. Let c_e be the probability of disagreement of the moved membership indicators on the tree plus the slack between ν and the original tree cut probability. Hence on each edge e=uv after transfer,

    Pr[u inside and v outside] ≤ P_uv = (c_e+p_u−p_v)/2.

For both endpoints in O, p_u=p_v=ρ and c_e=ν. For general edges,

    p_v ≥ ρ−6s,   c_e ≥ 2P,   P_uv ≥ P if at least one endpoint belongs to O.

### Directed crossing bound before and after transfer

Fix the region and a lift of the edge, with its two distinct endpoints on the tree. Let μ be the original tree disagreement probability on an edge. For the original color class of this region the marginals at both endpoints are ρ, so **each direction** of crossing has probability μ/2. Write X_w for its membership indicator and Y_w for the membership indicator after moves, still on the tree. In this paragraph X_w is unrelated to the set X of kernel vertices. Since c_e = Pr[Y_u≠Y_v]+ν−μ and p_w=E Y_w, the following is an identity:

    P_uv = Pr[Y_u=1,Y_v=0] + (ν−μ)/2.

It follows by subtracting the two directed crossing probabilities to get p_u−p_v. The post-transfer directed probability is bounded above by P_uv by the transfer lemma. The lower bound we need for P_uv concerns the displayed pre-transfer expression only.

Each edge is internal to a moved object with probability at most 2s. For equal eligible marks it can be in a single eligible pair of specified color, of rate 2s. For opposite eligible marks there are at most two choices of center for a star, each of a specified color and rate s. No object being moved meets O. Each moved vertex uses an incident internal edge, so the probability that it changes membership is at most 6s. In particular p_v≥ρ−6s.

Fix one endpoint w of the lifted edge and consider the event that the original edge was cut and w moved. A center has no cut edges, so w had to be a boundary member of a pair or star. One of its other two incident edges is internal to that object. For a specified such edge and object, conditional on selection of that object the two other neighbors of the boundary member are interchangeable. The rooted-tree automorphism swapping those branches fixes the object pointwise, preserves the color and selection law, and swaps which of the two edges is cut. The free-object test and the auxiliary uniform sum use no marks. The marks enter only as a deterministic eligibility test on the fixed vertices of the object. They therefore cannot break this conditional symmetry even when neighboring marks differ. Exactly one of those two edges was cut. This gives probability at most (2s)/2 per candidate internal edge, counting each possible object separately and summing its rate. The two candidate edges give

    Pr[X_u≠X_v and w moved] ≤ 2s.

A lost original disagreement requires one of its endpoints to move. Union over both endpoints gives c_e≥μ−4s+(ν−μ)=ν−4s=2P. To prove the stronger directional claim for an edge touching O, suppose first u∈O. Then Y_u=X_u. The event X_u=1, X_v=0 can be lost only if v moves on an originally cut edge. Its loss is at most 2s by the one-endpoint calculation. If v∈O instead, the identical bound uses w=u. In either orientation,

    Pr[Y_u=1,Y_v=0] ≥ μ/2−2s,
    P_uv ≥ μ/2−2s+(ν−μ)/2 = P.

This argument also holds if p_v exceeds ρ. It makes no deduction about P_uv from the separate lower bounds on c_e and p_v. It covers lifted loops and parallel edges since all local counting above took place on the covering tree.

### Total region gain

Write d_v=1 for a gate or root and −1 for a fork. Let ∂O be the edges leaving O. Then

    (Σ d_v(p_v−ρ) + Σ(ν−c_e))/2 ≥ s(|X|+|C|−|∂O|).

To see this, consider the total change in signed vertex membership minus edge disagreement before transfer. A moved boundary vertex by itself contributes 1+1−2=0, a center contributes −1−3=−4. Adjacent moved vertices have the same original color by freedom and so add a correction of 2 per shared edge. Distinct moves in a region use disjoint sets of internal edges. Pairs use like types, stars unlike types, and each star edge has only one possible center for the given original color. A center is never a boundary vertex. Thus each move gains at least two even allowing overlaps. Sum expectations over one lift of each edge and vertex, counting incidences with multiplicity. If e_AB counts edges between types A and B, there are at least |C|−2e_CC−e_CO potential centers of type C with all neighbors in X and likewise for X. Each has move probability s. Pairs on XX and CC edges have move probability 2s. Summing the gains and dividing by two gives the displayed formula.
