# From colors to regions

We adapt the free stars and pairs of note 000216 and the two regions of note 000143, using different indicators on the three incidences at selected gates. Use the cubic tree and the local rule of cut.md with η=1. A boundary vertex has exactly one neighbor of the opposite color. A pair is an edge between boundary vertices of the same color. A star is a center with three boundary neighbors, all four vertices of one color. Two objects are adjacent if an edge joins their vertices.

## Probabilities for moves

Call all negative stars free. Call positive stars and pairs free if adjacent to no negative star. Call a negative pair free if adjacent to no positive star or pair. Thus two free objects of opposite colors cannot be adjacent. The following lower bounds for a specified center or edge are certified in tree/expected.txt.

| Free object | Probability at least |
|---|---:|
| Negative star | 0.0006415 |
| Positive star | 0.0010574 |
| Positive pair | 0.0027089 |
| Negative pair | 0.0071125 |

### Consecutive comparisons

Use the comparison processes L,U of cut.md. On any entering arc define a stable message m to mean that M^j=m at all times N−10≤j≤N, with N=2310. For fixed x,y let

    A_j(m)=D_[L^j≥m](x,y),    B_j(m)=D_[U^j≤m](x,y),    d=φ_1(x).

The second density is obtained from the lower process with η=−1 and inputs −x,−y at threshold −m. Both comparisons enclose M^j and M^(j−1). Thus a lower bound for the density of stability at m is the positive part of

    A_N(m) + B_N(m) − d
      − Σ_{j=N−9}^{N−1} [ (d−A_j(m)−B_j(m−1)) 1{m>−10}
                           + (d−A_j(m+1)−B_j(m)) 1{m<10} ].

Indeed the first line lower bounds the event L^N≥m and U^N≤m by inclusion-exclusion in D. This implies equality of the last two messages to m. Going back one step from M^j=m, the possibility M^(j−1)<m is excluded both by L^j≥m and by U^j≤m−1. These excluding events are disjoint so the first parenthesis bounds the cost of that transition. For M^(j−1)>m use the other parenthesis. The union bound suffices even when the comparisons fail at several times.

The routine write_tails in tree/sums.c uses the J_(j−1) table with the update to j, summed over all types with output at least the given threshold. This is an increasing test in the two child messages, so cut.md supplies the required lower bounds for δA and the reflected δB, including the extreme thresholds. The last ten updates write the needed tables for both signs. The routine stable in tree/clusters.cpp combines them with an upper bound for δd from tree/check.py. Each signed intermediate has magnitude below 2^40 since it sums fewer than 64 terms smaller than 2^32.

### Pattern computation

For a pattern of specified colors on a finite subtree of diameter at most ten, require stability on each entering arc from outside. Expand the incoming messages used to test any vertex color at time N back to the exterior arcs. Every nonbacktracking path involved crosses at most ten internal edges. Thus each exterior message is used at a time in [N−10,N], and the ordinary update Ψ is in force for all internal steps. The pattern can therefore be tested by static message passing on this subtree. Requiring stability only omits possibilities.

For an oriented edge of the pattern look at its tail side. For each m,n we compute the density D for the event that the outgoing message is m and the prescribed branch colors hold if the supplied reverse message is n. At an outside arc use the stable density at m independently of n. At an interior vertex sum over labels l and child messages a,b satisfying

    Ψ_l(a,b)=m,       C_l(a,b,n)=the requested color.

Use child indices (a,Ψ_l(b,n)) and (b,Ψ_l(a,n)). This is just the D vertex identity and P projections from cut.md applied to the two child events with those indices. At the final edge join (m,n) to (n,m), using the edge integral. Each outgoing message before the join is determined independently of the reverse message. Hence each successful labeling gives exactly one matched pair of messages. The recursion is valid for sums of disjoint patterns as well, by expanding the sums for each supplied reverse message. These are all nonnegative integrands, so the same grid bounds apply directly.

Here are the branch patterns in main of tree/clusters.cpp. In the child columns a choice of unequal branch numbers includes both orders. A branch number of zero stands for an entering stable arc without a prescribed vertex. Interior means all three neighbors have the vertex's color. The descriptions of interior and boundary in the table assume a same-color parent except where indicated.

| Number | Color | Child choices | Role |
|---|:---:|---|---|
| 1, 2 | +, − | (0,0) | color only |
| 3, 4 | +, − | (1,1), (2,2) respectively | interior |
| 5, 6 | +, − | (1,2) | boundary |
| 7 | − | (4,4) or (4,6) or (2,1) | cannot center a negative star |
| 8 | + | (3,3) or (3,5) | interior, cannot center a positive star |
| 9 | − | (7,7) | beside a positive parent, in no negative star |
| 10 | + | (8,8) | beside a negative parent, in no positive star or pair |
| 11, 16 | + | (1,9) | positive boundary with opposite neighbor certified |
| 12 | − | (2,10) | negative boundary with opposite neighbor certified |
| 13 | − | (6,6) | center side of a negative star |
| 14 | + | (11,11) | center side of a positive star |
| 15 | − | (2,1) | remaining leaf of a negative star |

For 7 the vertex either is a boundary vertex or has an interior neighbor, so it cannot be a center. The latter reason also applies to 8. At 9 both possible centers fail by 7, and at 10 both possible centers fail by 8 and neither neighbor is a boundary vertex. This certifies all required exclusions since the opposite-color adjacency of a star or pair must be at one of its boundary vertices. The choices in each row are disjoint by the children's colors or by the number of interior and boundary children. Reversing unequal child types gives a disjoint second order. For the two star probabilities fix the joining edge at a specified neighbor of the specified center. The four joins in order are (13,15), (14,16), (16,16) and (12,12). No additional factor for the choice of neighbor is used. The greatest heights at the two ends of a join are four and five edges, as seen by following the table to 1 or 2, so all diameters are at most ten.

All stored δD and δP tables have scale 2^38. In project the index s=x'+x''+y is restricted to [−380,380] in grid units and a child at x' uses the reverse Gaussian weight at s−x'. This weight is rounded down from scale 2^63 to 2^32, and the product sum shifted down by 32. For fixed s the stored intervals remove only leading and trailing zeros. Equal intervals with the same lower index and contents may reuse a convolution. The cache is cleared for each s and each vertex and distinguishes the child choices. Swapping indices for identical child patterns uses commutativity of convolution. In vertex the sum over x'+x'' is computed as in sums.c, with products shifted down from scale 2^76 to 2^70. The label weight, noise weight and final shift by 32 give scale 2^38 again. Skipping label weights below 2^33 on scale 2^63 and trimming grid ranges can only lower sums. For distinct child patterns both orders give equal sums by symmetry of the color and update rules and exchange of the child variables. In edge the products at exchanged coordinates are summed on scale 2^76 and shifted down by 14. The final κ² factor is applied in check.py.

The stored masses use unsigned arithmetic. For a given reverse argument the true densities summed over the disjoint events are bounded by φ_1(x), so the entries at scale 2^38 fit in 32 bits. The noise sum in project is bounded by the corresponding P integral, and the label-weighted convolution has the same density bound as in cut.md for each output type, since each term uses at most the child total and the two chosen outgoing messages specify the reverse arguments. More generally all products and sums on this branch calculation beyond stable are nonnegative. Any unsigned narrowing or wrap of such a sum could only lower its value. Reuse of a cached entry only copies an identical integer convolution result. No timing measurement enters the arithmetic. The four rational lower bounds are compared to the table above in check.py.


## The two regions

Use the vertex sets X, C, O of simulation.md and the eligible ANDs with chosen incidences x, z and r. Lift the marking to the tree. The constants for the simulation are

    ν=.0791989,    P₀=ν/2,     s₊=.0010574,    s₋=.0006415,
    g=s₊+s₋=.0016989,          Δ=s₊−s₋=.0004159,
    d=.001513,    H₀=d/3−Δ/6,    L=.0027089−H₀,    h=L+d,    U=L+2d,
    P_min=P₀−h−H₀=.03537755,    α=.205h,    β=.0044P_min.

Let R₂ count the R₀ pieces of simulation.md D that have two kernel AND input incidences. The two arguments are external and unusable as shown in simulation.md F. Thus 2R₂≤W₀. Write Λ=.00012 and u₀=min(1,2n/W₀)R₂/n, so 0≤u₀≤1. Use

    H=H₀−Λu₀,    P=P₀−h−H=P_min+Λu₀.

Here H≥Δ/2. The split rates are fixed independently of u₀. A smaller H decreases the mark probability and increases P. In all scalar lower bounds on capacity take H₀ in place of H for the mark test, so L=.0027089−H₀≤.0027089−H.

Use t=min(1,2n/W₀) after the small W₀ case of simulation.md. Put d′=td, h′=L+d′, h₊=L and h₋=L+2d′. Thus h′ is the mean of h₊ and h₋, and h₋≤U. Define α′=.205h′, β′=min(β,.045h′), and γ=α+β. All these quantities are fixed by the circuit before sampling the regions.

Take a neutral rate a in [0,H] and designate one sign as beneficiary as in simulation.md.

For the region of each sign, start each vertex with membership if it has that sign. At each eligible AND v use three membership flags X',Z,R for the incidences x,z,r, initially identical. The chosen x incidence is on an edge joining v to u in X or C, according to its type. We treat each of the following as an addition to a region, a removal, or both. Apply them relative to the original coloring by union, allowing shared vertices. The opposite colors of free objects are never adjacent.

* Ordinary stars and pairs. For each selected star whose boundary vertices are in X and center in C, add its four vertices to the opposite region. If the boundary vertices are in C and the center in X, remove them from their original region. For a selected XX pair add both vertices to the opposite region, and for a CC pair remove both from their original region.
* Split pairs. Use a selected pair on the chosen x edge of an eligible AND. For type X, add u to the opposite region and give the x incidence at v membership in both regions. For type C, remove u and the x incidence at v from their original region, leaving both in neither region. Of the other two incidences exactly one is on a cut edge, since v is a boundary vertex and the x edge is internal. Switch the incidence at v of this unique cut edge to the opposite region, keeping the remaining incidence unchanged. Thus Z and R have different owners.
* Neutral pairs. On a selected pair of the nonbeneficiary color joining two gates, excluding the root, transfer both vertices to the beneficiary from the other region. All incidences of each transferred vertex are included.

Independently mark each tree edge with probability p=H/.0027089. A neutral pair without an eligible endpoint is unrestricted. On a chosen x edge at an eligible AND v, a pair makes v a boundary member. Let e be the unique other uncut edge at v. A split on x requires e unmarked, and a neutral pair on x requires e marked. This is unambiguous since x has only one eligible endpoint. On any edge other than a chosen x, a neutral pair with at least one eligible endpoint requires its own edge marked. In particular the rule applies to e, since its endpoint v lies in O and cannot serve as the X or C neighbor of another eligible AND. The third edge at v is cut and cannot carry a pair. For example each edge can obtain a uniform by adding independent uniforms on its directed arcs modulo one. The arc uniforms are grouped with the blocks of their tails. This prevents neutral and split moves meeting at an eligible gate. No eligible AND can have two chosen x edges. At X, a neutral and a split pair may meet, with the union convention applying. A C vertex is a fork, so it cannot participate in a neutral pair.

Enforce the following unconditional rates for each permitted object of a specified color. Ordinary stars have rates s₊ and s₋ respectively. Ordinary XX and CC pairs have rate g for either color, reduced to s₊ if either endpoint has a neighbor in O. Even when both endpoints qualify the reduction applies just once. At a gate with d*(v)=2 use split rate h₊ on the positive color and h₋ on the negative color. For d*(v)=1 use h₊ for both. Write h_v for the mean of the two rates there. It equals h′ or h₊ respectively. Neutral pairs have rate a on the specified color only. Concretely give each tree vertex an independent uniform variable on [0,1), independent of the Gaussian inputs and reservations. Test the sum of these variables over the object modulo one against an interval starting at zero. Require freedom and the prescribed reservations. Use interval length equal to the desired rate divided by the actual free probability of the specified color and by the probability of the reservation test. Conditional on a permitted free object, these reservation probabilities are one for ordinary objects, 1−p for split pairs and p for restricted neutral pairs. Where an ordinary XX pair and a neutral pair compete, the endpoints are not eligible ANDs and we place the neutral interval just after the ordinary one. All intervals fit because

    h₊ ≤ .0027089(1−p),   h₋ ≤ .0071125(1−p),   H=.0027089p,   g+H≤.0027089.

No ordinary star edge joins two gates since C consists of forks. The internal edge of a split pair has one end in O. Thus all internal edges counted for the moves are distinct whenever selected. In fact an ordinary star center cannot be a boundary member and a star edge determines its center at a fixed coloring. These statements refer to lifts on the tree.

A test uses colors within distance six of each affected vertex. For instance, one may go from a star leaf to another leaf, across an opposite-color edge, and then three steps to check the possible centers and their leaves. At a pair the distance is smaller. Hence the joint field law needed at an edge has diameter at most 2(2310+6)+1=4633, within the bound in cut.md. All rules on the tree can therefore use the realization of radius at most R₀=7768 including the additional steps. Tree probabilities below are those under this realization.

### Transfer to the finite kernel

At each incidence transfer positive membership and **negative nonmembership** by the common-threshold procedure of cut.md. For an exclusive incidence these two indicators are identical on the tree. They remain identical on the graph. At each eligible AND, for each player X'≥Z and X'≥R for type X. For type C these two inequalities are reversed. For the positive player these are inclusions of the indicators used for transfer, and for the other player inclusions of their complements in reverse order. They all persist. Also the probability of Z=1,R=0 for each player cannot increase, by transfer of directed disagreements. All flags are local functions of independent uniforms on kernel vertices within distance R₀.

Fix one of the two players. Let ρ be the original marginal of its color, μ the original disagreement probability on an edge. By cut.md, |ρ−1/2|≤.0000009 and μ≤ν. For a piece e=uv take its two endpoint incidences. Write p_u,p_v for their tree membership probabilities after the moves, unchanged on transfer. Define

    c_e = Pr[tree disagreement after moves] + ν−μ.

For each direction let Q_uv be the graph probability of membership at u and nonmembership at v. Then

    Q_uv ≤ P_uv = (c_e+p_u−p_v)/2
                = Pr[tree membership at u and nonmembership at v] + (ν−μ)/2.

Indeed the two directional probabilities differ by p_u−p_v and sum on the tree to c_e−(ν−μ). Transfer bounds each direction from above. For the negative player use the reversed direction of its complement indicator. We lower bound P_uv, which is defined using the tree, in both directions independently of the sign of p_u−p_v.

### Loss of an original cut

At a specified vertex of X or C and a specified incident internal edge, the total rate of objects that can change its membership in the fixed region via that edge is at most h₋+H. For like types the ordinary pair uses one color at rate at most g. For unlike ordinary types at most two stars can use it, one per center. Their required colors are opposite in a fixed region, and the total rate is at most g. An x edge has only one possible split pair that changes this endpoint for that region, at rate at most h₋. A neutral pair adds at most H. The rates are unconditional and the classifications of endpoints are deterministic. In O the only whole-vertex moves are neutral and their internal rate per edge is at most H.

Consider such an object at an endpoint of a specified originally cut edge. The endpoint must be a boundary member and the internal edge one of the two other incident edges. For any particular candidate object, conditional on its selection, the two exterior neighbors of this boundary member are interchangeable for purposes of which edge was cut. The automorphism of the cubic tree swapping the two branches fixes the object pointwise. The Gaussian law is symmetric and the free-object test uses no marks. The mark tests for eligibility are fixed. The uniform sum uses only the object itself. Conditional on all colors each reservation test uses either no mark or a single independently sampled mark. On a chosen x edge the mark may be on a different exterior edge after the exchange, yet the chance of passing is unchanged. On any other edge the test still uses its own mark or none. Thus the probability of selection of this particular object is unchanged by the exchange. Exactly one exterior edge is cut. Thus for each of the two candidate internal edges we may multiply its rates by 1/2 when bounding the intersection of its selection with the original cut. This yields at most h₋+H in total at an X or C endpoint, and at most H from neutral moves at an O endpoint.

A split never acts on an originally cut chosen x edge at its eligible AND. At either Z or R and an original endpoint color σ, the loss from splits for a specified direction is at most h_σ/2 by exterior interchangeability. This is because only one original color contributes to that direction at that endpoint. For undirected loss the sum of the two halves is at most h. At zero neutral rate the marginal at Z or R changes from ρ by zero for d*(v)=1 and by εd′ for d*(v)=2, with ε the sign being charged. This follows by subtracting the rates of flipping away and flipping toward that sign. Neutral moves are disjoint from the splits there, so they can only increase the beneficiary marginal and reduce the other one by the same amount. On every exclusive O incidence the marginal is at least ρ−3H−d, since neutral pairs can use any of the three incident edges, each at rate at most H. At X' the split loss in marginal is at most h₋. Everywhere p_u≥ρ−3(h₋+H).

An original disagreement has probability μ and each original direction has probability μ/2 by equal endpoint marginals. A loss requires movement at one or both endpoints. By the union bound c_e≥ν−2(h₋+H)≥ν−2(U+H)=2(P−d). For a directed disagreement a neutral move can only cause loss at one specified end. Indeed it only adds to the beneficiary region and only removes from the opposite region. Thus we charge H once. On OO edges the endpoint colors of a directed cut are opposite, so charge at most (h₊+h₋)/2=h′≤h for split losses. This gives P_uv≥P on OO.

On an edge from w in X or C to O let q_w count chosen x edges at w. Fix a direction such that w has original color σ on the directed disagreement. If the edge is unchosen, then q_w of the other edges can support splits. Each of the other 2−q_w can cost at most s₊ before the factor 1/2. Indeed w must be a boundary member. An ordinary pair rate is reduced, and an ordinary star must have w as a leaf, with center and original color thus specified. Counting also the split loss at the O endpoint gives

    P_uv ≥ P₀−H−[q_w h_σ+(2−q_w)s₊+h_(−σ)]/2 ≥ P−q_w h₋/4

in either direction. Indeed h₊=L, h₋≤U and h₊+h₋≤2h. At q_w=0 use 2s₊≤L. At q_w=1 the term in brackets is at most 2h+s₊ with s₊≤h₋/2. At q_w=2 it is at most 2h+h₋. For the chosen-edge estimates when q_w≤2 we use s₊≤h and (U+s₊)/2≤(U+L)/2=h. If the edge is chosen, the O endpoint has no split loss on that edge. The nonneutral loss at w is at most [(q_w−1)h₋+(3−q_w)s₊]/2, at most h when q_w≤2 and at most h+d otherwise. Thus P_uv≥P except possibly at q_w=3, where P_uv≥P−d. In both cases each lower bound is positive.

Assign an error E_e of q_w U/10 to each unchosen edge from w to O. When q_w=3 and w is in C, use .262d on each of its three chosen edges. Take E_e=0 elsewhere. To justify the zero error for q_w=3 in X, consider a piece without an inner gate. Its only possible coded wire is an argument to the AND. Thus we need the direction from w to the AND, also on a piece with an inner fork. A split at w can only add it to a region. On this original cut the chosen AND cannot split along this edge. All neighbors of w lie in O, so no ordinary move can touch w. This leaves at most H loss and hence P_uv≥P in the required direction. Pieces with inner affine gates have an independent estimate. For q_w=3 in C the bound .262 on the saving after tilting is proved in simulation.md. These cover the possible code loss in simulation.md. The elementary rate comparisons here are checked by protocol/count.py. These arguments use a single lift per edge, so also cover loops and repeated edges.

## Gain in the sum of the piece bounds

Give each incidence i sign d_i=1 if entering its vertex and −1 if leaving, with two opposite signs for the artificial loop. The sum at a vertex is d_v=1 for a gate or the root and −1 for a fork. Let p_i denote membership probability for the player being charged, ε be its sign, and b be +1 for the beneficiary and −1 otherwise. Write m_i for the number of usable inputs at gates of class i, where i=1,2 denotes d*(v). Let M count the two-usable gates of type X. Write B₂ for the two-usable gates of rank two, and let t_v be z at those of type X, x at those of type C. Put λ_v=z on type X gates in B₂ and .585 at other type X gates. On type C gates put C_v=h_v(x−θ_v) except that C_v=0 in B₂. These bits are the true inputs including complements. We claim on the finite graph

    (Σ_i d_i(p_i−ρ) + Σ_e(ν−c_e))/2 − Σ_typeX E[X'−R+λ_v Z(1−R)]
      + Σ_typeC [C_v − E[x Z(1−R)]]
      ≥ (g/2)(|X|+|C|−|∂O|) − εΔ(|X|−|C|)
        + Σ E_e + γm₁ + α′m₂ + εd′M + b a e_GG
        + h′ Σ_{v in B₂}(.590−t_v).

The x in the second line is the fixed true input at the chosen incidence, after input complementation. The term C_v is the correction from changing its code in simulation.md. Here ∂O is the set of edges leaving O, and e_GG counts edges between two gates excluding the root. It suffices to prove this for the tree expectations, one lift per term. Marginals are preserved by transfer, the c_e are defined on the tree, and the extra costs can only fall because the directed probabilities of Z=1,R=0 do not increase.

For a lifted edge let D be its original cut indicator and M_u,M_v the indicators that its incidences changed membership. The saving in edge disagreement is

    D − 1{final tree disagreement} = (2D−1)(M_u+M_v)+2M_u M_v.

Indeed adjacent moved vertices can only have the same original color. In expectation the left side equals ν−c_e. We sum the terms linear in M over the three incidences at a chosen lift of each vertex, using invariance under deck transformations. The last term can be credited to distinct internal edges where both incidences change, ignoring any extra nonnegative contributions. These regroupings use incidences, so a loop contributes twice at its vertex. They concern expectations and do not require a simultaneous choice of consistent lifts downstairs.

**Ordinary moves.** First count in units before division by two. A moved boundary member of the prescribed type gains one from the signed membership change and has edge term 1−2=−1. A center loses one from the signed change and three from the edge terms. Boundary vertices therefore cost zero even if shared by several moves, and centers cost four and are unique to one star. Two changed incidences on the shared edge of a pair give two, and the three such edges of a star give six. Each ordinary object gains at least two.

In this paragraph only, for w in X or C write t_w for its incidence count to its own type and o_w for its incidence count to O. A loop contributes two incidences. The indicator that its neighbors have the marks needed for a star centered there satisfies

    1{t_w+o_w=0} ≥ 1−t_w−o_w + t_w 1{o_w≥1} + (o_w−1)₊.

The third term, summed over both types, counts at least one incidence for each pair with reduced rate. The star rate is at least s₋, so this pays every reduction from g to s₊. The last term also contributes at least s₋ per excess incidence. It covers the sum of E_e at w, since for q_w≤2 this sum is q_w(o_w−q_w)U/10≤(o_w−1)₊ U/10 by degree three. For q_w=3 it is at most  .786d and o_w=3. Use U/10≤s₋ and .393d≤s₋.

Consequently the positive region, after division by two, gains at least

    s₋(|C|−2e_CC−e_CO) + s₊(|X|−2e_XX−e_XO) + g(e_XX+e_CC) + Σ E_e.

Use 3|X|−2e_XX−e_XO=e_XC=3|C|−2e_CC−e_CO to get the first three terms of the claimed bound. The negative region interchanges s₋ and s₊.

**Neutral pairs.** These act on two boundary gates with the same original color. Each added gate has zero individual cost. For the opposite region each removed gate costs two before division. The shared edge gives two in either region. An eligible gate in a neutral pair moves all flags together so its extra cost stays zero. A boundary gate in X can participate in several moves. At fixed original color it can only be added by ordinary or split moves. In the region where a neutral move removes it, those moves leave it unchanged. Counting the removal cost more than once is conservative. Thus each neutral pair gains at least one for the beneficiary and loses at most one for the opposite region after division. This gives b a e_GG.

**Type X split pairs.** Here count after division by two. First omit λ_v Z(1−R) from the extra cost. At the AND the signed vertex term less the other extra cost is

    (X'+Z−R)/2 − (X'−R) = (−X'+Z+R)/2.

For the region of the original color this drops from 1/2 to zero. The one incidence flipped there was cut, returning 1/2. In the added region the displayed term stays zero. At this AND its cut incidence saves 1/2 and the x incidence, originally uncut, costs 1/2 individually. At the other endpoint u in X there is no change in the original region. For the added region it is a boundary gate with zero individual cost even if shared. Both x incidences change for the added region, earning one more on the internal edge. Consequently the split gains at least one for the added region and costs zero in the original region before the omitted ternary surcharge. For d*(v)=2 the added region of sign ε gets this gain at rate h′+εd′. For d*(v)=1 the rate is h₊. By equiprobability of switches at Z and R, the probability of Z=1,R=0 is h_v for either sign before transfer. Consequently after subtracting the surcharge we have at least .415h₊≥α+β for d*(v)=1. For d*(v)=2 we have at least 2α′+εd′ because .415h′≥2α′. On B₂ the resulting gain h′(1−z)+εd′ equals 2α′+εd′+h′(.590−z).

**Type C split pairs.** The fork u is removed in the original region, with zero individual net cost as for an ordinary removed boundary member. Count after division by two. Before the extra AND charge the vertex contribution at v is (X'+Z−R)/2. In the original region this drops by one if Z switches and is unchanged if R switches. The cut edge saves 1/2 and the x incidence at v costs 1/2. The shared x edge earns a further one since both endpoints move. The original region therefore gains zero for a Z switch or one for an R switch. In the opposite region the x incidence stays absent. Here the AND contribution changes by +1/2 for a Z switch or −1/2 for an R switch. The cut edge saves 1/2, so the two gains are one and zero respectively.

The switches are equiprobable for each initial color. Thus each sign gains h_v in expectation. The event Z=1,R=0 has probability h_v before transfer and at most h_v afterwards. Subtracting xh_v and adding C_v gives .410h₊≥α+β for a single usable input. With two it gives .410h′=2α′ outside B₂, and h′(1−x)=2α′+h′(.590−x) in B₂. This completes the gain inequality.
