# From colors to regions

This section adapts the free stars and pairs of note 000216 and the two regions of note 000143. The rates below will be defined after the probability calculation. Use the cubic tree and local rule in cut.md with η=1. A boundary vertex has exactly one neighbor of the opposite color. A pair is an edge between boundary vertices of the same color. A star is a center with three boundary neighbors, all four vertices of one color. Objects are adjacent if an edge joins their vertices.

## Probabilities for moves

Call all negative stars free. Call positive stars and pairs free if adjacent to no negative star. Call a negative pair free if adjacent to no positive star or pair. Thus two free objects of opposite colors cannot be adjacent. The following lower bounds for the respective events at a specified center or edge are computed in tree/expected.txt.

| Object | Probability at least |
|---|---:|
| negative star | 0.0006839 |
| positive star | 0.0010359 |
| positive pair | 0.0032361 |
| negative pair | 0.0059145 |

Use the increasing actual process L of cut.md at η=+1. For the purpose of these patterns, call an arc stable at m when L^(N−10)≥m and L^(N+1)≤m. By monotonicity this forces its message to be m at every time in the closed interval [N−10,N+1]. It says nothing about any later time. For its event indicator h, inclusion-exclusion in the nonnegative density D gives

    D_h(x,y) ≥ D_[L^(N−10)≥m](x,y) + D_[L^(N+1)≤m](x,y) − φ_s(x−ay).

The second term is the upper tail at −m of the decreasing process U at N+1 with η=−1 and both Gaussian coordinates negated. The grid computation writes the lower tails needed for inclusion-exclusion as follows. In the first run the row of J_(N−11) supplies the outgoing lower bound for L^(N−10)≥m. In the sign-reflected run the row of J_N supplies the outgoing lower bound for U^(N+1)≥−m. Both use upper-tail indicators, which are increasing in the applicable incoming messages. They are density bounds multiplied by δ. The start routine in clusters.c subtracts the upper bound for δφ_s(x−ay) and takes the positive part for each m.

### Bounds with unresolved exterior arcs

Here is why the remaining mass can still be used. Fix a pattern on a finite subtree of diameter at most ten. On every incoming arc from outside the subtree, keep the entire discrete message history at times N−10 through N+1 for now. These histories and the labels within the subtree are finite-label events. Expand the probability of the desired colors as a sum over labels and exterior histories giving those colors. The internal messages needed at N+1 are determined by these data. Apply the vertex and edge integral identities and grid bounds of cut.md to each term, stopping at the D table for each exterior history. This gives a sum of nonnegative products involving the true exterior D tables at grid points. In particular the grid bound here precedes any change to these tables.

At a fixed grid pair (x,y) these exterior entries δD sum over histories to δφ_s(x−ay). Within the constant histories m reserve the lower masses from the preceding inclusion-exclusion calculation. These histories are disjoint and the individual masses are available. The code uses scale 2^35. Write d for the lower density integer in check.py. The subtraction used to form each reservation uses the separate upper bound on the same density. After reservations the remaining mass is at least

    max(0, d−sum of reserved integers) / 2^35.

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

In clusters.c, compute_slice takes a column of each child D table, with parent coordinate fixed at x. The vertex routine forms child products grouped by the sum of their coordinates. It evaluates the residual density times the conditional label probability together for each term of the vertex formula. In this pattern calculation the joint table is used even for the outer rows. The tables store δD at scale 2^35. The final edge sum of products with exchanged indices is shifted down by eight bits to scale 2^62. In check.py the factor is (1−a²)κ². Omissions only lower the sums. The signed subtractions in start fit 64 bits because each tail and density fits 32 bits and there are at most fifteen reserved masses. All remaining mass arithmetic uses unsigned nonnegative additions and products, so truncation or wraparound can only reduce a computed bound. Type masks are nonnegative, with the number of types checked in patterns.py. The four lower bounds are compared with rational thresholds.

## The two regions

Use the vertex sets X, C, O of simulation.md and the eligible ANDs with chosen incidences x, z and r. Lift the marking to the tree. The constants in the moving case are

    ν=0.0807323, P₀=ν/2, s₊=0.0010356, s₋=0.0006837,
    g=s₊+s₋=0.0017193, Δ=s₊−s₋=0.0003519,
    h=0.0026731, α=.395h/2, j=max(g,h)=0.0026731, H=17Δ/30,
    P=P₀−j−h/2−2H=0.03595768.

Take a neutral rate a in [0,H] and designate one sign as beneficiary as in simulation.md. In the zero-move variant set all rates and α, Δ, H to zero, using the same ν,P₀ and P=.98P₀.

For the region of each sign, start each vertex with membership if it has that sign. At each eligible AND v use three membership flags X',Z,R for the incidences x,z,r, initially identical. The x incidence is on an edge joining v to u in X (type X split) or C (type C split). We treat each of the following as an addition to a region, a removal, or both. Apply them relative to the original coloring by union, allowing shared vertices. The opposite colors of free objects are never adjacent.

* Ordinary stars and pairs. For each selected star whose boundary vertices are in X and center in C, add its four vertices to the opposite region. If the boundary vertices are in C and the center in X, remove them from their original region. For a selected XX pair add both vertices to the opposite region, and for a CC pair remove both from their original region.
* Split pairs. Use a selected pair on the chosen x edge of an eligible AND. At type X add u and the x incidence of v to the opposite region while retaining their original membership. At type C remove u and the x incidence of v from the original region without adding them to the opposite region. For both types, among the two other incidences at v exactly one is a cut incidence. Transfer that incidence from its original region to the other region. Thus Z and R have different owners.
* Neutral pairs. On a selected pair of the nonbeneficiary color joining two gates, excluding the root, transfer both vertices to the beneficiary from the other region. All incidences of each transferred vertex are included.

Independently mark each tree edge with probability p=0.0617000, independently of the field. On each undirected tree edge use the sum modulo one of two fresh independent uniforms attached to the two endpoint incidences. Include these three independent incidence uniforms at each vertex in its block. This gives independent edge reservations, equivariantly under tree automorphisms. A neutral pair with one or two eligible endpoints requires its own edge marked. A split requires all three edges at the eligible AND unmarked. Thus no eligible gate participates in both a split and a neutral pair. No eligible gate has more than one chosen edge. At X a neutral and split move can meet and the union convention applies. At C there is no neutral move.

Enforce the following unconditional rates for each permitted object of a specified color. Ordinary stars have rates s₊ and s₋ respectively. Ordinary pairs have rate j for either color. Split pairs have rate h for either color. Neutral pairs have rate a on the specified color only. Concretely give each tree vertex an independent uniform variable on [0,1), independent of the Gaussian inputs and reservations. Test the sum of these variables over the object modulo one against an interval starting at zero. Require freedom and the prescribed reservations. Use interval length equal to the desired rate divided by the actual free probability of the specified color and by the probability of the reservation test. These latter probabilities are one for ordinary objects, (1−p)^3 for split pairs, and p for neutral pairs with at least one eligible endpoint, one otherwise. Where an ordinary XX pair and a neutral pair compete, there is no eligible endpoint and we place the neutral interval just after the ordinary one. All intervals fit because

    h ≤ 0.0032359(1−p)^3,    H ≤ 0.0032359 p,    j+H ≤ 0.0032359.

No ordinary star edge joins two gates since C consists of forks. The internal edge of a split pair has one end in O. Thus all internal edges counted for the moves are distinct whenever selected. In fact an ordinary star center cannot be a boundary member and a star edge determines its center at a fixed coloring. These statements refer to lifts on the tree.

A test uses colors within distance six of each affected vertex. For instance, one may go from a star leaf to another leaf, across an opposite-color edge, and then three steps to check the possible centers and their leaves. At a pair the distance is smaller. Hence the joint field law needed at an edge has diameter at most 2(103+6)+1=219 < 222, within the bound in cut.md. All rules on the tree can therefore use the realization of radius at most R₀=328 including the additional steps. Tree probabilities below are those under this realization.

### Transfer to the finite kernel

At each incidence transfer positive membership and **negative nonmembership** by the common-threshold procedure of cut.md. For an exclusive incidence these two indicators are identical on the tree. They remain identical on the graph. For each player, at a type X gate X'≥Z and X'≥R. At a type C gate X'≤Z and X'≤R. For the positive player these are inclusions of the indicators used for transfer, and for the other player inclusions of their complements in reverse order. They all persist. Also the probability of Z=1,R=0 for each player cannot increase, by transfer of directed disagreements. All flags are local functions of independent uniforms on kernel vertices within distance R₀.

Fix one of the two players. Let ρ be the original marginal of its color, μ the original disagreement probability on an edge. By cut.md, |ρ−1/2|≤0.0000027 and μ≤ν. For a piece e=uv take its two endpoint incidences. Write p_u,p_v for their tree membership probabilities after the moves, unchanged on transfer. Define

    c_e = Pr[tree disagreement after moves] + ν−μ.

For each direction let Q_uv be the graph probability of membership at u and nonmembership at v. Then

    Q_uv ≤ P_uv = (c_e+p_u−p_v)/2
                = Pr[tree membership at u and nonmembership at v] + (ν−μ)/2.

Indeed the two directional probabilities differ by p_u−p_v and sum on the tree to c_e−(ν−μ). Transfer bounds each direction from above. For the negative player use the reversed direction of its complement indicator. We lower bound P_uv, which is defined using the tree, in both directions independently of the sign of p_u−p_v.

### Loss of an original cut

At a specified vertex of X or C and a specified incident internal edge, the total rate of objects that can change its membership in the fixed region via that edge is at most j+H. For like types the ordinary pair uses one color at rate j. For unlike ordinary types at most two stars can use it, one per center. Their required colors are opposite in a fixed region, and the total rate is at most g. An x edge has only one possible split pair that changes this endpoint for that region, at rate h≤j. A neutral pair adds at most H. The rates are unconditional and the classifications of endpoints are deterministic. In O the only whole-vertex moves are neutral and their internal rate per edge is at most H.

Consider such an object at an endpoint of a specified originally cut edge. The endpoint must be a boundary member and the internal edge one of the two other incident edges. For any particular candidate object, conditional on its selection, the two exterior neighbors of this boundary member are interchangeable for purposes of which edge was cut. The automorphism of the cubic tree swapping the two branches fixes the object pointwise. The Gaussian law is symmetric and the free-object test uses no marks. The fixed eligibility tests, reservation variables and uniform sum involve only the object itself and do not distinguish these branches. Exactly one exterior edge is cut. Thus for each of the two candidate internal edges we may multiply its rates by 1/2 when bounding the intersection of its selection with the original cut. This yields at most j+H in total at an X or C endpoint, and at most H from neutral moves at an O endpoint.

At an eligible AND a split pair never acts on an originally cut x edge. At either of Z,R, for a specified original direction only one original color can cause the loss. That split pair has rate h and flips the incidence in question with conditional probability 1/2 by the same interchangeability. So the extra loss is at most h/2 for a directed cut, and h for an undirected cut. The marginal changes at Z and R from split pairs alone vanish, since both original colors use equal rates and each switches the incidence with probability 1/2. Neutral moves at this gate are disjoint from these split events. Thus at every exclusive O incidence, the beneficiary marginal is at least ρ, with equality if a=0. The other marginal changes by the negative amount. At X' a split can increase or decrease membership, but at rate at most h for any given region. Everywhere p_u≥ρ−3(j+H) by the bounds per internal edge.

An original disagreement has probability μ and each original direction has probability μ/2 by equal endpoint marginals. A loss requires movement at one or both endpoints. The preceding bounds and a union bound give

    c_e ≥ ν−2(j+H) ≥ 2P,
    P_uv ≥ P₀−j−h/2−2H ≥ P                 if at least one endpoint is in O,
    P_uv ≥ P₀−h−2H ≥ 1.02P                 if both are in O.

For the middle inequality use j≥h. In the zero-move case all three follow from c_e=ν and P_uv=P₀. These statements also cover loops and multiple edges, since the calculation takes place on a single lift of an edge with its distinct endpoints.

## Gain in the sum of the piece bounds

Give each incidence i sign d_i=1 if entering its vertex and −1 if leaving, with two opposite signs for the artificial loop. The sum at a vertex is d_v=1 for a gate or the root and −1 for a fork. Let p_i count membership for the player being charged, ε be its sign, and b be +1 for the beneficiary and −1 otherwise. Recall that m counts eligible gates. We claim on the finite graph

    (Σ_i d_i(p_i−ρ) + Σ_e(ν−c_e))/2 − Σ_eligible E[charge] + Σ_type C h(x−.605)
      ≥ (g/2)(|X|+|C|−|∂O|) − εΔ(|X|−|C|)
        + 2αm + b a e_GG.

Here charge is X'−R+.585Z(1−R) at type X, and x Z(1−R) at type C, with x the actual complemented input at the fixed raw bits. The last term on the left will be supplied by the modified binary code in Section E of simulation.md. ∂O consists of the edges leaving O. The quantity e_GG counts edges between gates excluding the root. It suffices to prove this inequality for the tree expectations, one lift per term. Marginals are preserved by transfer, the c_e are defined on the tree, and the charges can only fall because the coefficients of the directed event Z=1,R=0 are nonnegative.

For a lifted edge let D be its original cut indicator and M_u,M_v the indicators that its incidences changed membership. The saving in edge disagreement is

    D − 1{final tree disagreement} = (2D−1)(M_u+M_v)+2M_u M_v.

Indeed adjacent moved vertices can only have the same original color. In expectation the left side equals ν−c_e. We sum the terms linear in M over the three incidences at a chosen lift of each vertex, using invariance under deck transformations. The last term can be credited to distinct internal edges where both incidences change, ignoring any extra nonnegative contributions. These regroupings use incidences, so a loop contributes twice at its vertex. They concern expectations and do not require a simultaneous choice of consistent lifts downstairs.

**Ordinary moves.** First count in units before division by two. A moved boundary member of the prescribed type gains one from the signed membership change and has edge term 1−2=−1. A center loses one from the signed change and three from the edge terms. Boundary vertices therefore cost zero even if shared by several moves, and centers cost four and are unique to one star. Two changed incidences on the shared edge of a pair give two, and the three such edges of a star give six. Each ordinary object gains at least two.

There are at least |C|−2e_CC−e_CO potential centers in C with all neighbors in X. There are at least |X|−2e_XX−e_XO of the other kind. For the positive region the ordinary gain after division by two is at least

    s₋(|C|−2e_CC−e_CO) + s₊(|X|−2e_XX−e_XO) + j(e_XX+e_CC).

Use 3|X|−2e_XX−e_XO=e_XC=3|C|−2e_CC−e_CO and j≥g to obtain the first two terms on the right of the claim. The negative region interchanges s₋ and s₊.

**Neutral pairs.** These act on two boundary gates with the same original color. Each added gate has zero individual cost. For the opposite region each removed gate costs two before division. The shared edge gives two in either region. An eligible gate in a neutral pair moves all flags together so its extra cost stays zero. A boundary gate in X can participate in several moves. At fixed original color it can only be added by ordinary or split moves. In the region where a neutral move removes it, those moves leave it unchanged. Counting the removal cost more than once is conservative. Thus each neutral pair gains at least one for the beneficiary and loses at most one for the opposite region after division. This gives b a e_GG.

**Type X split pairs.** Here count after division by two. First omit .585 Z(1−R) from the extra cost. At the AND the signed vertex term less the other extra cost is

    (X'+Z−R)/2 − (X'−R) = (−X'+Z+R)/2.

For the region of the original color this drops from 1/2 to zero. The one incidence flipped there was cut, returning 1/2. In the added region the displayed term stays zero. At this AND its cut incidence saves 1/2 and the x incidence, originally uncut, costs 1/2 individually. At the other endpoint u in X there is no change in the original region. For the added region it is a boundary gate with zero individual cost even if shared. Both x incidences change for the added region, earning one more on the internal edge. Consequently the split gains at least one for the added region and costs zero in the original region before the omitted ternary surcharge. There is one possible split edge per type X AND and for each region the expected gain is at least h per gate. For the surcharge either original color contributes h/2 to Pr[Z=1,R=0] by the interchangeability of the two exterior neighbors. Thus the net gain for each player is at least .415 h≥2α per type X AND.

**Type C split pairs.** At fixed raw bits, before the extra charge, use the incidence contribution (X′+Z−R)/2. A boundary C vertex removed on its own gives zero after accounting for its incident edges, with any repeated removal counted only once. For clarity the following table shows the contribution of the move relative to the original indicators, including changes of edge disagreement divided by two.

| Incidence transferred | Original region | Opposite region |
|---|---:|---:|
| Z | 0 | 1 |
| R | 1 | 0 |

For the original region the AND contribution drops by one when Z changes and stays constant when R changes. The changed cut edge returns 1/2 and the originally uncut x edge costs 1/2 when counted from the AND end alone. Both ends of x change so that the correction on that edge is one. At the opposite region the x incidence remains absent. The AND term changes by +1/2 for Z and −1/2 for R, and the cut edge returns 1/2. Each internal correction is on a distinct edge since the eligible AND has one chosen incidence. Overlaps among removals at the fork cannot decrease the sum. The freedom tests forbid opposite original colors on adjacent moved vertices.

Each region therefore gains h in expectation, before the extra charge. Directed transfer bounds Pr[Z=1,R=0] by its tree value h, since the two exterior branches are exchangeable conditional on selection and either color of the selected pair has probability h. The net contribution per type C gate is at least h(1−x), valid separately at every fixed input.

Combining this gain with h(x−.605) gives .395h=2α. The correction on an internal edge of type C is additional to any other such edge correction, since the edge is unique to its AND. The other ordinary moved vertices at C could only be removals at that boundary vertex. This completes the sum.
