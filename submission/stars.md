# From colors to regions

We adapt the free stars and pairs of note 000216 and the two regions of note 000143, using different indicators on the three incidences at selected gates. Use the cubic tree and the local rule of cut.md with η=1. A boundary vertex has exactly one neighbor of the opposite color. A pair is an edge between boundary vertices of the same color. A star is a center with three boundary neighbors, all four vertices of one color. Two objects are adjacent if an edge joins their vertices.

## Probabilities for moves

Call all negative stars free. Call positive stars and pairs free if adjacent to no negative star. Call a negative pair free if adjacent to no positive star or pair. Thus two free objects of opposite colors cannot be adjacent. The following lower bounds for a specified center or edge are certified in tree/expected.txt.

| Free object | Probability at least |
|---|---:|
| Negative star | .0006506 |
| Positive star | .001052 |
| Positive pair | .002880 |
| Negative pair | .002880 |

### Consecutive comparisons

Use the comparison processes L,U of cut.md. On any entering arc define a stable message m to mean that M^j=m at all times N−10≤j≤N, with N=2170. For fixed x,y let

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

All stored δD and δP tables have scale 2^38. In project the index s=x'+x''+y is restricted to [−350,350] in grid units and a child at x' uses the reverse Gaussian weight at s−x'. This weight is rounded down from scale 2^63 to 2^32, and the product sum shifted down by 32. For fixed s the stored intervals remove only leading and trailing zeros. Equal intervals with the same lower index and contents may reuse a convolution. The cache is cleared for each s and each vertex and distinguishes the child choices. Swapping indices for identical child patterns uses commutativity of convolution. In vertex the sum over x'+x'' is computed as in sums.c, with products shifted down from scale 2^76 to 2^70. The label weight, noise weight and final shift by 32 give scale 2^38 again. Skipping label weights below 2^33 on scale 2^63 and trimming grid ranges can only lower sums. For distinct child patterns both orders give equal sums by symmetry of the color and update rules and exchange of the child variables. In edge the products at exchanged coordinates are summed on scale 2^76 and shifted down by 14. The final κ² factor is applied in check.py.

The stored masses use unsigned arithmetic. For a given reverse argument the true densities summed over the disjoint events are bounded by φ_1(x), so the entries at scale 2^38 fit in 32 bits. The noise sum in project is bounded by the corresponding P integral, and the label-weighted convolution has the same density bound as in cut.md for each output type, since each term uses at most the child total and the two chosen outgoing messages specify the reverse arguments. More generally all products and sums on this branch calculation beyond stable are nonnegative. Any unsigned narrowing or wrap of such a sum could only lower its value. Reuse of a cached entry only copies an identical integer convolution result. No timing measurement enters the arithmetic. The four rational lower bounds are compared to the table above in check.py.

## The two regions

Use the vertex sets X, C, O of simulation.md and the eligible ANDs with chosen incidences x, z and r. Lift the marking to the tree. The constants in the moving case are

    ν=.0792211,    P₀=ν/2,     s₊=.001052,    s₋=.0006506,
    g=s₊+s₋=.0017026,          Δ=s₊−s₋=.0004014,
    h=.0014209,   α=.415h/2,   j=g+α=.00199743675,    H=.55Δ,
    P=P₀−1.5h−2H=.03703766.

Take a neutral rate a in [0,H] and designate one sign as beneficiary as in simulation.md. In the zero-move variant set all rates and α, Δ, H to zero, using the same ν,P₀ and P=.98P₀.

For the region of each sign, start each vertex with membership if it has that sign. At each eligible AND v use three membership flags X',Z,R for the incidences x,z,r, initially identical. The x incidence is on an edge joining v to u in X. We treat each of the following as an addition to a region, a removal, or both. Apply them relative to the original coloring by union, allowing shared vertices. The opposite colors of free objects are never adjacent.

* Ordinary stars and pairs. For each selected star whose boundary vertices are in X and center in C, add its four vertices to the opposite region. If the boundary vertices are in C and the center in X, remove them from their original region. For a selected XX pair add both vertices to the opposite region, and for a CC pair remove both from their original region.
* Split pairs. Use a selected pair on the chosen x edge of an eligible AND. Add u to the opposite region. At v give the x incidence membership in both regions. Of the other two incidences exactly one is on a cut edge, since v is a boundary vertex and the x edge is internal. Switch the incidence at v of this unique cut edge to the opposite region, keeping the remaining incidence unchanged. Thus Z and R have different owners.
* Neutral pairs. On a selected pair of the nonbeneficiary color joining two gates, excluding the root, transfer both vertices to the beneficiary from the other region. All incidences of each transferred vertex are included.

For the selections first reserve each eligible AND for neutral pairs with independent probability p=.31. A split pair requires its AND unreserved. A neutral pair requires all its eligible endpoints reserved. This prevents neutral and split moves meeting at an eligible gate. No eligible AND can have two chosen x edges. Outside those vertices a neutral and split pair may meet at an X vertex, where the union convention applies.

Enforce the following unconditional rates for each permitted object of a specified color. Ordinary stars have rates s₊ and s₋ respectively. An ordinary XX or CC pair has rate j for either color, except that we reduce this rate to j−s₋ if at least one of its endpoints has a neighbor in O. This reduction is made only once even if both endpoints qualify. Split pairs have rate h for either color. Neutral pairs have rate a on the specified color only. Concretely give each tree vertex an independent uniform variable on [0,1), independent of the Gaussian inputs and reservations. Test the sum of these variables over the object modulo one against an interval starting at zero. Require freedom and the prescribed reservations. Use interval length equal to the desired rate divided by the actual free probability of the specified color and by the probability of the reservation test. These latter probabilities are one for ordinary objects, 1−p for split pairs and p^i for neutral pairs with i eligible endpoints. Where an ordinary XX pair and a neutral pair compete, i=0 and we place the neutral interval just after the ordinary one. All intervals fit because

    h ≤ .002880(1−p),    H ≤ .002880 p²,    j+H ≤ .002880.

No ordinary star edge joins two gates since C consists of forks. The internal edge of a split pair has one end in O. Thus all internal edges counted for the moves are distinct whenever selected. In fact an ordinary star center cannot be a boundary member and a star edge determines its center at a fixed coloring. These statements refer to lifts on the tree.

A test uses colors within distance six of each affected vertex. For instance, one may go from a star leaf to another leaf, across an opposite-color edge, and then three steps to check the possible centers and their leaves. At a pair the distance is smaller. Hence the joint field law needed at an edge has diameter at most 2(2170+6)+1=4353, within the bound in cut.md. All rules on the tree can therefore use the realization of radius at most R₀=15656 including the additional steps. Tree probabilities below are those under this realization.

### Transfer to the finite kernel

At each incidence transfer positive membership and **negative nonmembership** by the common-threshold procedure of cut.md. For an exclusive incidence these two indicators are identical on the tree. They remain identical on the graph. At each eligible AND, for each player X'≥Z and X'≥R. For the positive player these are inclusions of the indicators used for transfer, and for the other player inclusions of their complements in reverse order. They all persist. Also the probability of Z=1,R=0 for each player cannot increase, by transfer of directed disagreements. All flags are local functions of independent uniforms on kernel vertices within distance R₀.

Fix one of the two players. Let ρ be the original marginal of its color, μ the original disagreement probability on an edge. By cut.md, |ρ−1/2|≤.0000005 and μ≤ν. For a piece e=uv take its two endpoint incidences. Write p_u,p_v for their tree membership probabilities after the moves, unchanged on transfer. Define

    c_e = Pr[tree disagreement after moves] + ν−μ.

For each direction let Q_uv be the graph probability of membership at u and nonmembership at v. Then

    Q_uv ≤ P_uv = (c_e+p_u−p_v)/2
                = Pr[tree membership at u and nonmembership at v] + (ν−μ)/2.

Indeed the two directional probabilities differ by p_u−p_v and sum on the tree to c_e−(ν−μ). Transfer bounds each direction from above. For the negative player use the reversed direction of its complement indicator. We lower bound P_uv, which is defined using the tree, in both directions independently of the sign of p_u−p_v.

### Loss of an original cut

At a specified vertex of X or C and a specified incident internal edge, the total rate of objects that can change its membership in the fixed region via that edge is at most j+H. For like types the ordinary pair uses one color at rate at most j. For unlike ordinary types at most two stars can use it, one per center. Their required colors are opposite in a fixed region, and the total rate is at most g. An x edge has only one possible split pair that changes this endpoint for that region, at rate h≤j. A neutral pair adds at most H. The rates are unconditional and the classifications of endpoints are deterministic. In O the only whole-vertex moves are neutral and their internal rate per edge is at most H.

Consider such an object at an endpoint of a specified originally cut edge. The endpoint must be a boundary member and the internal edge one of the two other incident edges. For any particular candidate object, conditional on its selection, the two exterior neighbors of this boundary member are interchangeable for purposes of which edge was cut. The automorphism of the cubic tree swapping the two branches fixes the object pointwise. The Gaussian law is symmetric and the free-object test uses no marks. The eligibility and rate for the specified object depend only on fixed graph marks and are constants in this exchange. In particular the reduced pair rate can see that a neighbor belongs to O but it never tests the color of such a neighbor or asks which neighbor supplies the cut. Swapping the random inputs on the two branches while holding every mark fixed therefore leaves this object's selection event invariant. The reservations and uniform sum involve only its own vertices. Exactly one exterior edge is cut. Thus for each of the two candidate internal edges we may multiply its rates by 1/2 when bounding the intersection of its selection with the original cut. This yields at most j+H in total at an X or C endpoint, and at most H from neutral moves at an O endpoint.

At an X or C endpoint of an edge with the other endpoint in O, improve this loss estimate to h+H. In fact a candidate internal edge between like types now has ordinary rate j−s₋. For unlike ordinary types the considered endpoint cannot be a center since one of its neighbors is in O. Thus only one star with its specified color can apply, at rate at most s₊. A candidate split edge has rate h for the considered region. The parameters satisfy s₊≤j−s₋≤h. Any additional neutral rate is at most H. The same two half-rate bounds prove the improvement.

At an eligible AND a split pair never acts on an originally cut x edge. At either of Z,R, for a specified original direction only one original color can cause the loss. That split pair has rate h and flips the incidence in question with conditional probability 1/2 by the same interchangeability. So the extra loss is at most h/2 for a directed cut, and h for an undirected cut. The marginal changes at Z and R from split pairs alone vanish, since both original colors use equal rates and each switches the incidence with probability 1/2. Neutral moves at this gate are disjoint from these split events. Thus at every exclusive O incidence, the beneficiary marginal is at least ρ, with equality if a=0. The other marginal changes by the negative amount. At X' a split can only increase a membership. Everywhere p_u≥ρ−3(j+H) by the bounds per internal edge.

An original disagreement has probability μ and each original direction has probability μ/2 by equal endpoint marginals. A loss requires movement at one or both endpoints. The preceding bounds and a union bound give

    c_e ≥ ν−2(j+H) ≥ 2P,
    P_uv ≥ P₀−1.5h−2H ≥ P                 if at least one endpoint is in O,
    P_uv ≥ P₀−h−2H ≥ 1.015P                 if both are in O.

Here j+H≤1.5h+2H and h≤j, as checked in protocol/count.py together with the last comparison. In the middle inequality the O endpoint can lose at most h/2+H while the opposite endpoint loses at most h+H. In the zero-move case all three follow from c_e=ν and P_uv=P₀. These statements also cover loops and multiple edges, since the calculation takes place on a single lift of an edge with its distinct endpoints.

## Gain in the sum of the piece bounds

Give each incidence i sign d_i=1 if entering its vertex and −1 if leaving, with two opposite signs for the artificial loop. The sum at a vertex is d_v=1 for a gate or the root and −1 for a fork. Let p_i count membership for the player being charged, ε be its sign, and b be +1 for the beneficiary and −1 otherwise. Recall that m counts eligible gates. We claim on the finite graph

    (Σ_i d_i(p_i−ρ) + Σ_e(ν−c_e))/2 − Σ_eligible E[X'−R+.585Z(1−R)]
      ≥ (g/2)(|X|+|C|−|∂O|) − εΔ(|X|−|C|)
        + α(e_XX+e_CC) + 2αm + b a e_GG.

Here ∂O is the set of edges leaving O, and e_GG counts edges between two gates excluding the root. It suffices to prove this for the tree expectations, one lift per term. Marginals are preserved by transfer, the c_e are defined on the tree, and the extra costs can only fall because the directed probabilities of Z=1,R=0 do not increase.

For a lifted edge let D be its original cut indicator and M_u,M_v the indicators that its incidences changed membership. The saving in edge disagreement is

    D − 1{final tree disagreement} = (2D−1)(M_u+M_v)+2M_u M_v.

Indeed adjacent moved vertices can only have the same original color. In expectation the left side equals ν−c_e. We sum the terms linear in M over the three incidences at a chosen lift of each vertex, using invariance under deck transformations. The last term can be credited to distinct internal edges where both incidences change, ignoring any extra nonnegative contributions. These regroupings use incidences, so a loop contributes twice at its vertex. They concern expectations and do not require a simultaneous choice of consistent lifts downstairs.

**Ordinary moves.** First count in units before division by two. A moved boundary member of the prescribed type gains one from the signed membership change and has edge term 1−2=−1. A center loses one from the signed change and three from the edge terms. Boundary vertices therefore cost zero even if shared by several moves, and centers cost four and are unique to one star. Two changed incidences on the shared edge of a pair give two, and the three such edges of a star give six. Each ordinary object gains at least two.

The pair rate reduction preserves the following star and pair bound. For a vertex v of type X or C, let t_v be the number of incident edges to its own type, counting a loop twice. Let o_v count edges to O. It can be a center of the prescribed mark precisely when t_v+o_v=0. We have

    1{t_v+o_v=0} ≥ 1−t_v−o_v + t_v 1{o_v≥1}.

The last term sums over both types to at least the number of pairs with reduced rate, since every such edge has at least one incidence in this sum. A potential center is selected at rate at least s₋ in either region. Thus the correction pays the entire reduction s₋ on each such pair. Summing the first three terms of the bound at the respective star rates and using the full j for all pairs gives for the positive region, after division by two, at least

    s₋(|C|−2e_CC−e_CO) + s₊(|X|−2e_XX−e_XO) + j(e_XX+e_CC).

Use 3|X|−2e_XX−e_XO=e_XC=3|C|−2e_CC−e_CO and j=g+α to obtain the first three terms on the right of the claim. The negative region interchanges s₋ and s₊.

**Neutral pairs.** These act on two boundary gates with the same original color. Each added gate has zero individual cost. For the opposite region each removed gate costs two before division. The shared edge gives two in either region. An eligible gate in a neutral pair moves all flags together so its extra cost stays zero. A boundary gate in X can participate in several moves. At fixed original color it can only be added by ordinary or split moves. In the region where a neutral move removes it, those moves leave it unchanged. Counting the removal cost more than once is conservative. Thus each neutral pair gains at least one for the beneficiary and loses at most one for the opposite region after division. This gives b a e_GG.

**Split pairs.** Here count after division by two. First omit .585 Z(1−R) from the extra cost. At the AND the signed vertex term less the other extra cost is

    (X'+Z−R)/2 − (X'−R) = (−X'+Z+R)/2.

For the region of the original color this drops from 1/2 to zero. The one incidence flipped there was cut, returning 1/2. In the added region the displayed term stays zero. At this AND its cut incidence saves 1/2 and the x incidence, originally uncut, costs 1/2 individually. At the other endpoint u in X there is no change in the original region. For the added region it is a boundary gate with zero individual cost even if shared. Both x incidences change for the added region, earning one more on the internal edge. Consequently the split gains at least one for the added region and costs zero in the original region before the omitted ternary surcharge. There is one possible split edge per eligible AND and for each region the expected gain is at least h per gate. For the surcharge either original color contributes h/2 to Pr[Z=1,R=0] by the interchangeability of the two exterior neighbors. Thus the net gain for each player is at least .415 h=2α per eligible AND. This proves the claim.
