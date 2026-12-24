# The timed simulation lemma

Use the notation of proof.md. In particular n = q+ℓ₀, n ≥ 2^385, ℓ₀ < 2^−150 q, and there are K = 2^28 intervals. Fix msgs and k. The circuit is now a Boolean function of the n raw bits (σ₀,t), computed by fewer than 5.2058232 q gates. Each raw bit is the sum over the binary field of two shares. For t we have the two independent q-bit strings of the players, and for σ₀ we use the public split (σ₀,0) after the initial announcements. Here “public” refers only to the two simulated players.

We prove the record property in Section 3 of proof.md for this circuit. We charge messages by nonnegative real lengths. For each fixed receiver share and public seed, the messages from the other player can be coded conditionally on the history so that at every choice the sum of 2^(−length) over possible symbols is at most one. No integral lengths are needed. At any fixed stopping position, transcripts of directional length at most l have cardinality at most 2^l, by multiplying the conditional weights along the tree of histories. The receiver's own messages are determined by its share, the seed and the earlier history. All schedules below are fixed independently of the raw bits. Codes are used for counting only. Actual messages have a fixed alphabet of at most four symbols.

## A. Time intervals and two easy cases

Suppose that initial announcements depend only on separate shares of t. Suppose the later schedule consists of at most 200n operations, each using at most 16 old bits, including private input bits or earlier register values. Public seed bits and the public history can be used freely. Divide the schedule into K intervals with at most ceil(200n/K) operations each, allowing empty intervals. The replay list of Section 3 consists of the sender's old local bits entering the interval, listed by slot. The positions are fixed. Within the interval, the replay computes any new local bits as they are used and has access to incoming transmissions. The first list depends only on the initial share and announcements since the later computation has not begun. Every list has length at most 16 ceil(200n/K) < 0.000012 n. Thus it suffices for each player's total length including initial announcements and output to be at most q−0.000014 n outside an exceptional set of probability 2^−108. The bound applies to prefixes as well. Including the list leaves over 0.00000085 n of margin, as needed in Section 3. The small-set case has no list and uses a separate direct count. We always make the output public by adding at most one bit per player.

**A small set with few subfunctions.** Suppose some set J of at most n/4 raw bits gives at most 2^(|J|−0.000001 n) different subfunctions by fixing it. Initially assign J to player A and the remaining bits to B by announcing each non-owner's shares of t in these coordinates. Use B as the designated sender in odd intervals. In interval 1, A alone announces the index of the subfunction on fixing J, serialized as a fixed-width binary string. We count the number of distinct indices directly. In the final even interval B alone announces the output by applying it. These two local computations can be arbitrarily large as the designated sender does nothing in each. All replay lists are empty. With B fixed there are at most 2^(n−|J|)·2^(|J|−0.000001 n) records of A before the output. With A fixed there are at most 2^|J| records of B before that output since the subfunction index is determined by A and the initial announcements. Since there is no replay list and n−q is negligible, even including the output this gives the required margin of 0.00000085 n. More formally ℓ₀ < 2^−150 q throughout.

**Normal form and graph.** At fixed msgs,k remove nonessential gates by absorbing one-input functions at their uses, eliminate unused gates, and retain a possible free complement on the output. If the output depends on at most one input use the small-set case on unused inputs. Otherwise all remaining gates depend on both arguments and read distinct nodes. Pad to between 5.2058232 n and 5.2058232 n+2 gates by pairs of successive XORs with a raw bit. Each such pair preserves the output and each gate reads different nodes. Use a topological gate order and apply the graph reduction lemma in construction.md with s₀ = ceil(0.000001 n). Its first alternative is the small-set case. Otherwise the graph is reduced with S ≤ 5.2058252 n gates. At most s₀ appended gates may now be inessential. These are affine projections. Throughout the simulation a gate can absorb a complement of either argument or of its output.

Use the expanded graph with binary forks, root and cubic kernel from construction.md. Let n₀ be the number of unread inputs. The kernel has 2(S−n+n₀+1) vertices and 3(S−n+n₀+1) edges, including the artificial root loop. Each other edge represents a piece with at most two inner vertices. Inner gates have a single-use raw input each. An inner fork has one raw input serving just the two outgoing branches. The possible paths are exactly those listed in the graph reduction lemma. We shall give each player both a direction-dependent count and a schedule on this graph.

## B. Linear forms and the forest of nonlinear gates

Every gate is affine or computes a product yz plus a constant, where y,z are its two incoming bits with possible complements. Call the latter an AND. Fix a topological order. Expand affine operations until each AND argument is a constant plus a linear form of the n raw inputs plus a sum of earlier AND values. Let F be the dimension of the span of the linear forms of all AND arguments. If F ≤ 0.99999 n, both players initially announce the values on their shares of t of a basis of the forms restricted to t and also the linear part of the output. Once σ₀ is public these values determine all the ANDs and the output. There are at most F+1 announcement bits per player and no further private data in any interval. The empty replay lists leave more than the required 0.00000085 n of margin even with the output. So assume F > 0.99999 n. Since all linear forms vanish on the unread coordinates, F ≤ n−n₀. Hence n₀ < 0.00001 n and the kernel has fewer than 13n pieces.

Direct wires between AND gates form a binary forest because an AND in the expanded graph has only one outgoing edge. Cut it into trees by repeatedly detaching a minimal remaining rooted subtree with at least ceil(sqrt(n)) gates, keeping every subtree of that size that is already a component as a finished tree. Fewer than 6 sqrt(n) edges need to be deleted and every resulting tree has at most 2 ceil(sqrt(n)) gates. Its last gate is called the top. Each other AND is a child of its successor. An argument is external if it is not from a child, including an argument on a detached wire. Let W₀ be the number of external arguments.

If W₀ ≤ 2·0.99999 n, distribute the trees between two owners greedily assigning each to the lighter side by number of external arguments. A tree has at most 2 ceil(sqrt(n))+1 external arguments. Each side gets at most W₀/2 + 2 ceil(sqrt(n)) of them. Evaluate affine gates and forks on the shares separately, putting each constant on one side. For an external argument of an AND each non-owner sends its share to the owner. Internal arguments are already available to the owner. The owner computes the AND and takes its output as its own share, with the opposite share zero. Send both output shares at the end. Here we use a shorter schedule to obtain the record property with no exceptions. There are fewer than 6n gates and 6n forks. Charge two local evaluations per gate or fork and at most two sends per gate, counting a send and its receipt separately. Even allowing another 2n steps for raw inputs and four for publishing the output gives fewer than 51n operations. Each local evaluation needs only that gate’s argument shares and received bits, so the bound of 16 old bits per operation still holds. Divide this schedule as in A, now with at most ceil(51n/K) operations per interval. The replay list costs at most 16 ceil(51n/K)<0.0000031 n. The directional transcript costs at most 0.99999 n + 2 ceil(sqrt(n))+1, since one sends only on the external arguments of trees assigned to the other player and for the final output. Together these lengths are below q−0.00000085 n. Assume from now on W₀ > 2·0.99999 n.

## C. A code for a uniform input

We assign weights to the actual bits on directed wires of the expanded graph. They will be used separately or in pairs as subprobabilities. A subprobability for a pair of arguments can be factored into a marginal on the first and a conditional on the second. We use length l = −log(probability), saving 1−l on that wire. The default is probability 1/2. The codes are chosen before drawing a graph coloring.

The ordinary rank of an AND is the increment, 0, 1 or 2, in the span dimension of the linear forms seen at ANDs in the chosen order. It sums to F. For rank one take y to have a new linear form. If z also has a new form, replace z by z+y+1 in the analysis. This preserves yz, and the bit on the second edge can be coded using the first. Now the form of z is in the earlier span. Arguments from children have zero linear part, so y is external in positive rank. At rank two both are external. For ordinary ranks the product π = yz has conditional mean π̄ = π, z/2 or 1/4 respectively, given the earlier forms, by independence of new linear forms of a uniform raw input.

One special choice simplifies the order in which codes can be used. Call a raw input special at a kernel AND u if its only readers are u and an inner AND on the other branch of an inner fork. If both arguments at u are special, assign **effective rank two** to u regardless of ordinary rank, with π̄ = 1/4. Both arguments here are external, distinct raw bits up to complements. The raw input pairs at these exceptional-rank vertices are disjoint since the only other reader of a special input is an inner gate. Their products are therefore independent with mean 1/4. This change does not change the span or the ordinary ranks anywhere else. Everywhere below rank means effective rank unless specified. The sum of ranks is at least F.

Use k₀=1.035170, λ₀=1.01799 and γ=1.003464 as local code constants. Define w(x)=w₀^(1−x)w₁^x. The weight pairs (w₀,w₁) depend on the rank, number of children and status of an AND.

| Rank | Children | Child | Top |
|---|---:|---|---|
| 0 | 0 | (1.206275, .802696) | (1.26795, .73205) |
| 0 | 1 | (1.206275, .802696) | (1.20327, .79673) |
| 0 | 2 | (1.206275, .802696) | (1.15, .85) |
| 1 | 1 | (1.206275, .802696) | (1.25996, .74004) |
| 1 | 0 | (1.340533, .631334) | (1.30, .70) |
| 2 | 0 | (1.340533, .631334) | (1.30237, .69763) |

Put Y_y=k₀ for an external argument. For a child argument use γ times the child's weight evaluated at its own product, reversing the entries if needed to account for a complement. Define Z_z in the same way. A transformed rank-one z is external whenever it was changed.

* Rank zero has joint weight Y_y Z_z /(4 w(yz)). The first edge uses its marginal (the sum over z) and the second uses the ratio of the joint to that marginal. Order the arguments so a special input is first if present. There cannot be two special inputs at a rank-zero gate.
* Rank one uses 1/2 on y and k₀ λ₀ Z_z /(2 w(z/2)) on z. Use this order if z was transformed. Otherwise the two weights can be used in either order.
* Rank two uses 1/2 on both.

At a top whose successor is no AND the outgoing weight is w(π)/2, with one modification. For an inner AND that is such a top use w(π̄)/2. This last factor will be used only inside a joint code in E, where its normalization is proved. To define this exception we can fix the pieces in D ahead of time. Where the rank-one rule allows either order, make the choices in E, likewise at rank zero subject to the special-input rule.

There is at most one assignment per wire. The 62 oriented cases in weights.py cover both orders and all complements. They check the subprobability bounds for the incoming wires and ordinary outgoing top codes, and at rank two that (k₀ λ₀)^2 ≤ w(1/4). The rank-one square root is bounded by dyadic rationals on both sides. Each individual weight is in [1/16,1]. The two incoming savings total at least log(λ₀^rank Y_y Z_z / w(π̄)). An ordinary outgoing top code supplies credit log w(π). A child supplies the same credit plus log γ via the argument of its parent. At a detached top the missing credit is at most one bit. At the modified inner tops the denominator cancels exactly.

Let T count the trees after detachment. Each tree with j ANDs has j+1 external arguments and j−1 child links. Thus there are W₀−T ANDs and W₀−2T child links. Summing gives savings at least

    W₀ log k₀ + F log λ₀ + (W₀−2T) log γ − 6 sqrt(n) + Σ (π−π̄) log(w₁/w₀),

where the modified inner tops are omitted in the sum. This omission is deterministic. They have a fresh single-use argument and are never effective-rank exceptions. The terms at ordinary gates are bounded martingale differences with range at most two by the filtration of linear forms. Put zero in this martingale at omitted gates and at effective-rank exceptions. The sum for exceptional gates separately consists of independent centered variables with range at most two by disjointness. Both sums have fewer than 6n terms. Hoeffding's inequality, in its conditional form for the martingale, bounds each probability of falling below −.00001 n by exp(−10^−10 n/12). Their union has probability below 2^−120. No independence between sums is used.

Since log(k₀² λ₀)>.1254, log k₀>.0498 and log γ>.00498 by weights.py, outside this exception the total is at least

    (.99999·.1254 − .00002)n − 6 sqrt(n) + .0498 w n + .00498 (W₀−2T),

using the scalar w=(W₀−2n)₊/n here and below. This probability refers to uniform independent (σ₀,t) at fixed msgs,k. Each weight depends on the true wire values alone, independently of their decomposition into shares.

## D. Which vertices must have a single owner

On a directed piece write u for its upstream kernel endpoint and v for its downstream endpoint. With an inner fork write u for the endpoint on the branch without an inner gate. If neither branch has such a gate we can choose either orientation. Loops have both endpoints equal.

We call a wire coded if it is assigned one of the non-default code rules in C. A direct edge can of course have only one code. If a wire entering an AND has an input in its linear part not present at any earlier AND or the other argument, the wire has the default probability. Indeed it is fresh at positive rank and can be taken as y, with the other argument already known modulo earlier forms in the rank-one case. The effective-rank exception also gives the default. In particular a single-use raw input to an inner AND is uncoded. All the input stems into inner forks and affine gates are uncoded as well.

We first reserve a small number of pieces on which no savings will be needed. Discard the codes of every piece containing an inner projection or any detached wire. There are at most s₀+6 sqrt(n) such pieces. Consider pieces with two essential inner gates, the second nonlinear. The two single-use inputs together induce at most three functions on the upstream bit. Indeed fixing the second input one way makes the result constant, and the other way gives at most two functions. Different such pairs use disjoint inputs. If there are at least ceil(0.00001 n) such pieces, take exactly this many pairs as J. The number of subfunctions is at most three to that power, because each induced one-bit function can be substituted into the circuit. Since 3^5 < 2^8, this is the small-set case of A. Otherwise discard the codes on those pieces too. The number b_d of discarded pieces is at most .000012 n. At most three path wires per such piece have lost their savings, each losing at most one. No code on an input stem is lost. Write t_e for the sum of 1−l on retained wires of a piece e, and take zero for the artificial root loop. On the good inputs of C,

    Σ t_e ≥ .12530 n + .04975 w n + .00495 (W₀−2T).

Call the remaining pieces containing an inner AND nonlinear pieces. There are J of them. Such an AND comes first along the path and is the only inner AND of its piece. It may be followed by one essential affine gate on a directed path. Let O consist of all kernel ANDs, the root and both endpoints of all nonlinear and discarded pieces. Put all other gates in X and all remaining forks in C. Letters X and C here denote vertex sets. For each nonlinear piece let l_e be the number of endpoint incidences which are neither AND nor root, counting multiplicity.

For disjoint vertex types A and B let e_AB count the edges between them. For A=B count internal edges once each. Loops count as single edges with two incidences. Then

    |O| ≤ W₀−T−J + Σ l_e + 2 b_d + 1,
    e_OO ≥ W₀−2T − Σ(2−l_e) − 3 b_d + J.

The sums here are over nonlinear pieces. Indeed the J inner ANDs need no kernel vertices. Direct links between kernel ANDs give distinct OO edges. A link touching an inner AND must be one of the path wires of its piece. For a nonlinear piece it must abut an AND endpoint, so there are at most 2−l_e such links. For a discarded piece there are at most three. Each nonlinear piece itself gives one further OO edge distinct from the direct ones. Put

    δ=e_OO−[W₀−2T−Σ(2−l_e)−3b_d+J] ≥ 0.

The degree sum in O now gives

    |X|+|C|−|∂O| = 2(S−n+n₀+1)−4|O|+2e_OO
                 ≥ 2(S−n−W₀) + Σ(2−2l_e) − 14 b_d − 4 + 2δ.

**Eligible gates.** Denote the total number of inner gates by I. A kernel AND with an input incidence having opposite endpoint in X chooses one such incidence x. This is type X. Among the other kernel ANDs choose an input x with opposite endpoint in C, if there is such an input whose piece has no inner gate and whose other argument z is not special. This is type C. Both choices are deterministic, using fixed tie breaks. In each case let z denote the remaining argument and r the output. The x input cannot be special because the opposite endpoint is not an inner AND and its piece is neither discarded nor nonlinear. For type C neither input is special. Let m count all eligible ANDs of both types, and Z₀ the number of nondiscarded pieces containing one or more inner gates, all of them affine.

Let J count the retained nonlinear pieces, b_d the discarded pieces, and δ the slack in the OO-edge bound in Section D. Then

    2m ≥ W₀−3δ−Σ(1+1{ℓ_e>0})−6b_d−Z₀.

Here is a count of the uncovered external arguments. An AND in the kernel has at most two inputs. On pieces from X a kernel AND is eligible. On pieces from C the same holds except for an affine piece with inner gates or the special-input exception on the other branch. An affine piece can lose at most one such argument, since one endpoint is C. Charge any missed C argument due to the special exception to the piece containing the corresponding inner AND. At most one such exception comes from a retained nonlinear piece. At most two come from a discarded piece.

Write a_e=2−ℓ_e. A retained nonlinear piece can use f_e≤a_e forest links touching its inner AND. A discarded piece can use at most three links touching inner ANDs. Let L_d count the latter and let B₀ count forest links directly connecting kernel ANDs. We have W₀−2T=B₀+Σ f_e+L_d. The number R₀ of OO edges other than these direct links and the retained nonlinear pieces satisfies

    δ=R₀+Σ(a_e−f_e)+(3b_d−L_d).

These R₀ edges cover at most 2R₀ remaining kernel arguments. Direct links have no external argument. The discarded pieces additionally have at most four inner arguments per piece, plus the two special exceptions already noted.

On a retained nonlinear piece let u_e be the number of input incidences of kernel ANDs on that piece. We have u_e≤a_e, and the number of relevant external arguments is at most 2+u_e−f_e before the special exception, since there is one inner AND with two arguments. If a_e>f_e the bound including an exception is ≤3+(a_e−f_e)≤1+3(a_e−f_e). If a_e=f_e there is no such exception, because the branch carrying the unmodified fork input to a kernel AND is not a link to the inner AND. At equality the count is at most two. If also ℓ_e=0, there must be two direct links touching this inner AND, so one endpoint is upstream and u_e≤1. This reduces the bound to one. Summing proves the estimate.

## E. Routing with two regions

Use the regions in stars.md with its constants P₀, P, ν, s₊, s₋, g, Δ, j, α, h and H. For W₀>4.4n use its zero-move variant. In the moving case F below fixes the neutral rate and beneficiary. Each player has a region. At ordinary vertices this means a single membership flag for that player. At an eligible AND there are three flags X', Z and R for the x, z and r incidences, respectively. These flags concern ownership and are distinct from the values on their wires. At each incidence in O ownership is exclusive except at X'. For type X, X'≥Z,R and the two players can both have membership at X'. For type C, X'≤Z,R and both can lack membership at X'. Both facts follow from stars.md. In every piece calculation use the endpoint flags for its particular incidences.

For that player put one credit on every raw input share it keeps, including formal shares of the seed, and on every unread coordinate. Deduct its charges on later messages up to the final output announcement. Write H* for this net credit. Initial announcements send each player's share on the t coordinates it does not keep. Thus total transmitted length including output is at most n−H*+1.

Here is the share convention. At an exclusively owned vertex, the owner has the actual bit and the other share is set to zero. At a vertex in both regions, the players use additive shares. At a vertex in neither region, both know the actual value and may use its public split (value,0). At affine gates apply the map separately to shares with its constant on just one side. At forks copy the shares. For a wire leaving a player's region that player sends its share. The receiver knows the other share and can reconstruct the true value. This gives precisely the available inputs required in all four membership cases at the receiving vertex, using the indicated resplitting if the value is known to both. A player whose region contains neither endpoint need not know the other player's share. In particular a coded wire can use a probability on the actual bit, since for the fixed receiver's data and prior history its received share determines that bit injectively. The assignments to a raw input below prescribe the same membership convention, with every unkept share revealed in the initial announcements. Kernel ANDs outside the eligible set are exclusively owned and evaluated there. A complemented share is obtained by flipping the designated share, or by flipping the actual bit when its owner has reconstructed it.

**Type X ANDs.** Here x,z refer to the input bits with complements absorbed, so the gate computes xz up to an output complement. Arrange the incoming codes so z can always be delivered first. At rank zero take z first since x cannot be special. At rank one if z is fresh take it as the first fresh argument, changing x if needed. If z is old it has a weight independent of x. Rank two uses fair weights. Deliver z to the Z owner. If X' is exclusive then Z and R have that same owner and we can deliver x there and compute the gate. If X' is shared, neither player exits on the x incidence, so computing the two local shares of x needs no conditional code on this incidence. In fact the inner vertices on such a piece, if any, are all assigned to both by the union rule below, except that a raw fork with no inner gate takes the marks of the opposite endpoint. In that fork case its shares also require no final transmission to the shared incidence.

If X' is shared and Z=R, the player outside R sends its x share at unit length to the common owner. If Z and R have different owners, X' must be shared. The Z owner sends one of three symbols to the R owner, giving z and only in case z=1 the Z owner's x share. This tells the recipient the unary function of its own x share giving the AND output. The uniform three-symbol code has length log 3≤1.585 since 3^200<2^317. The R owner now holds the result and takes the other share to be zero. Thus in both directions the extra cost at this gate is bounded by

    X'−R + .585 Z(1−R).

Indeed it is zero if X' is exclusive, one for the extra sender in the equal-owner case, and 1.585 for the sender in the unequal-owner case. We charge this polynomial in the flags separately from the pieces below.

**Type C ANDs.** For the given region the extra AND charge at a type C gate is x Z(1−R), where x denotes the actual bit after any input complement. Indeed if Z and R have the same owner, this owner can evaluate the gate since it also has x. If the owners differ, X′=0 for both players, so both know x. The Z owner gives z to the R owner at unit length if x=1 and sends nothing if x=0. This choice is known to both sides before the operation and needs no additional flag. The deterministic schedule allows an empty transmission. This also proves the local replay and rectangularity conditions. For concentration, group the bounded charge with the chosen piece exactly as with type X.

Use the original code at every other incidence. At a type C gate let x be first at rank zero. At rank one with x fresh take it as the fresh argument, transforming the other if needed. At rank one with x old, the other argument is fresh and the binary weight for x is itself independent of the fresh bit. This respects the special-input rule, since neither argument can be special. Indeed x has a C endpoint and the other argument was required to be nonspecial. Here x is an external argument, since a kernel fork is different from a direct child AND. Thus the original probabilities p₀,p₁ for the actual x sum to at most one with p₁≤.598 and p₀,p₁≥1/16, by the 62-case check. Any dependent code for z is unchanged. In particular the tilt does not affect the marginal used on an inner path elsewhere.

Set t=h/P≤.08 and replace the two probabilities by

    p′ᵢ=pᵢ 2^{t(i−.605)},     i=0,1.

Their sum is at most one by convexity in t and the endpoint inequalities. At t=.08 use 1+.598(2^.08−1)≤2^.0484, as checked by exact powers in protocol/count.py. The actual choice of the symbol and the map from a share to the decoded bit are unchanged. At worst the length has increased by .0484. In fact the above external weights are at least .401, so the original bound of four on individual lengths still suffices. Where the original piece interpolates via P/P_uv, interpolate the new subprobabilities in exactly the same way. The expected gain at fixed x is therefore the old piece estimate plus P·t(x−.605). This change is per incidence and uses the k=0 formula of Section E. When the piece contains an inner fork, orient it toward the AND and place the fork with the C endpoint. The C endpoint has no incoming code of its own on that path. All availability arguments are as for an ordinary k=0 wire. In particular the receiver knows its own share, so a transmitted share still determines the actual x for fixed receiver data.

The altered probability is used only in the transmission on that x piece. Keep the unmodified weights in the martingale and in t_e throughout. The extra h(x−.605) is credited in the inequality of stars.md. When all moves are off h=0 and there is no change of probabilities.

Write k for the number of inner gates, f for the indicator of an inner fork and ι=2f−1. Each piece has d=k+f raw inputs. We will obtain on every good raw input an expected contribution to H* apart from that extra credit and the separately charged eligible-gate costs of at least

    (ι p_u + p_v − c_e)/2 + k r_e + P(t_e + b_e) + (6.4Δ+α) [essential affine inner gates only, k≥1].

Here r_e equals p_u for discarded pieces, p_v for nonlinear pieces and ρ otherwise. The last bonus applies only to nondiscarded pieces. Use b_e=0 except on nonlinear pieces where we take the following bonuses.

| l_e | k=1 | k=2 |
|---:|---:|---:|
| 0 | .010 | .150 |
| 1 | .115 | .165 |
| 2 | .248 | .248 |

Expectations in this formula are over the regions, at fixed raw bits. The simulation choices are independent of raw inputs and use their values only when performing the prescribed operations.

**1. No inner gate.** For an inner fork, at most one path wire is coded. If both ends are ANDs, the earlier reads a fresh input unique at that step, since its only other use is at the later gate. If only one is an AND, the other wire is uncoded. Orient the path toward v on the coded wire, breaking ties arbitrarily. Give the inner fork and its input the same memberships as u. On both this path and a direct wire the only transmission from the specified player is at an exit from u to v. Every chosen type C x wire is treated as coded for transmission on this piece, even when its original weights were (1/2,1/2). This overrides the default unit-length rule. For an inner fork on that piece the C endpoint has the fork's memberships and the other branch enters the AND. In either topology use the altered probabilities p′ above to compute l on this x wire, while t_e continues to use the original ones. This adds h(x−.605) to the piece estimate as stated above. For all remaining uncoded wires use length one. If coded then at least one endpoint belongs to O. Use length

    1 − (1−l) P/P_uv,

where l is the length assigned in Section C, with the explicit replacement l=−log₂ p′ₓ on a chosen type C x wire. Since P_uv≥P this is nonnegative and gives a valid code by Hölder's inequality interpolating between the fair binary code and the assigned code. The expected input credit is f p_u. Since the actual exit probability Q_uv is at most P_uv, the expected cost is at most P_uv−P t_e on an ordinary piece, and at most P_uv−P t_e−h(x−.605) on a chosen type C x piece. Indeed the saving in the latter case is t_e+t(x−.605) before interpolation, with Pt=h. This proves the formula including the separate correction counted in stars.md.

**2. Essential affine inner gates only.** Give every inner vertex and input of the piece the union of the memberships at u and v. Use unit lengths. Each player gets d credits when present at one or both ends. It pays nothing unless present at exactly one end. In that case it pays one at most, and on a directed path pays zero when present only at v. Thus the expected contribution is at least

    (ι p_u + p_v)/2 + k(p_u+p_v)/2.

Indeed in the mixed cases the right side before averaging is (k±1)/2 on a directed path and (k+1)/2 on a fork path. For directed paths only a top AND output entering the first affine gate can be coded. The final wire has a fresh single-use coordinate. For a fork the final wire also has that fresh input if u is an AND. If u is affine the single-use coordinate still appears nowhere else before v. The raw fork bit z entering u, if u is an AND, is fresh there. Any other occurrence in the earlier linear forms or the other argument must pass through the inner affine gate with its own single-use input x, hence occurs as z+x. Thus no fork-path wire is coded in this case. We have t_e≤log(1.30237)<.4. By c_e/2≥P, p_v,p_u≥ρ−3(j+H) and 6(j+H)+6.4Δ+α<.6P this proves the claimed contribution.

**3. Endpoints with exclusive ownership.** Every remaining piece has both endpoints in O. Neither endpoint incidence can be X', since its opposite endpoint belongs to O. Exactly one player owns each endpoint incidence. Their marginals may differ. Write Q_uv for the actual probability that u is owned by the specified player and v by the other. Thus Q_uv−Q_vu=p_u−p_v and Q_uv≤P_uv as in stars.md. If the owners agree, assign all d inputs to that owner and do everything there. On a discarded piece with different owners give all d inputs to the owner of u and transmit just the final bit at unit length to v. Its expected contribution is at least

    (k+f)p_u−Q_uv ≥ (k+f)p_u−P_uv = (ι p_u+p_v−c_e)/2 + k p_u.

Now consider a nonlinear piece with different owners. On a fork path put the fork input with u. Let x be the single-use raw input of the inner AND. Let z be the bit entering the inner AND along the path, available at u's side. Keep the two shares x_A,x_B of x private, writing A for the side of u and B for the side of v in this paragraph. If there is a subsequent affine inner gate put it and its single-use input with B. Its last wire into v is uncoded by freshness.

A sends B a symbol giving z and, only when z makes the gate depend on x, the bit x_A. This is a three-symbol alphabet. It represents the unary function that maps x_B to the gate output r₁, which B can now evaluate. Charge the symbol using a probability p(z)·p'(r₁). Here p' is the probability on the outgoing wire of the inner AND. Normally p is the probability on the wire bringing z into that AND. There is one additional possibility on a fork path, detailed next. For every fixed B share and prior history the symbols inject into pairs (z,r₁). In the nonconstant branch the two values of x_A produce opposite outputs, and in the constant branch there is only one symbol. We verify the joint subprobability bound below, including the modified top case. The charge is a function of the raw bits alone, even though the symbol can depend on the split.

On a fork path the wire bringing z into u may itself be coded. If u is affine this cannot happen. If u is an AND, the earlier of u and the inner AND has the raw fork input fresh, so at most one of these two wires is coded. If it is the wire into u, use its probability for p instead. It is available without knowing u's other argument. Indeed the inner AND has already appeared in the rank order, so z is in the earlier span at u. At rank one z is the unchanged, old argument and its code does not depend on the fresh one. At rank zero it is first by the special-input ordering. If u has two special inputs its effective rank is two. This is the reason for the effective-rank convention.

Here is a precise way to schedule the messages. Initial allocations restore every single-owner input and form all needed shares. Then evaluate the kernel in a topological order inherited from the expanded graph. Perform the computation in each piece as its endpoint needs the result. For a piece with an inner fork, the raw value or its required shares at the fork are ready from the start, so the branch into u can be used earlier or later. If the other branch uses that input jointly in a symbol, its sender already has the input. At a type X AND finish z, then x, then the extra transmission. At a type C AND finish x, then z, then the optional transmission. In the latter case the fixed slot for the optional operation records the empty symbol when x=0. Both parties already know x whenever that choice arises. At a receiving AND deliver the first argument before the second in its code order. A local argument needs no communication. The only conditional rules are at a second incoming wire, or the change of variable at rank one. When using such a rule the first argument is available to the receiver. At a type X gate the only possible conditional rule is on x, and if it is used the X' incidence is exclusive so that the same receiver has z. At a type C gate a conditional rule can instead be on z, including the rank-one transformation of z by x. The Z owner knows x before receiving z. Indeed X'≤Z and Z is exclusive, so the x incidence is either exclusive with that same owner or absent in both regions, in which case both know x. The conditional probabilities are used for fixed receiver data and history only. The sender transmits the actual prescribed share and need not know the probability or apply the change of variable. For fixed x, replacing z by z+x+1 is a bijection on the possible decoded values of z. In case 3, if the inner AND is followed by an affine gate then p' is a modified top factor. Otherwise the result r₁ is the argument delivered to v. The incoming probability p at the inner AND is independent of x since x is fresh on its separate single-use wire. In particular no conditional probability at an undelivered later gate is needed. When one of a pair of codes is discarded the underlying wire is still locally available or delivered as before. This also justifies the code order if the fixed receiver's other inputs have crossed in the opposite direction at previous operations.

**Ternary lengths.** For the inner AND let z=0 be the constant branch, accounting for any input complement. Its rank is one or two since x is fresh and single-use. In the following estimates the ordered pairs for children include γ as appropriate. All the numerical inequalities are checked in weights.py.

If the inner AND is a top, it cannot feed another AND directly since detached wires have been discarded. The factor p' is the modified w(π̄)/2. At rank one z is old. The conditional mean is z/2 and the substituted fork code cannot occur, since then the inner AND would have read the fresh fork input before u and had rank two. Consequently the product weight on each symbol with value z is exactly k₀λ₀Z_z/4. The sum over the three symbols is k₀λ₀(Z₀+2Z₁)/4, at most .876, or .819 for an external input. At rank two p'=w(1/4)/2≤.5571. Here p=1/2 except for a possible substituted external marginal at rank zero or unchanged rank-one argument, whose entries are between .401 and .598 and sum to at most one. Thus the weight sum is at most .5571·(2−.401)≤.891, or .5571·1.5≤.836 without substitution. In all top cases the maximum individual product is at most .356.

If the inner AND is a child, its successor is v and k=1. When it has its own child, the inner rank is one, p≤.722, and the inner weight pair is (1.206275,.802696), for which p'≤.695. Otherwise .401≤p≤.598 including any substituted external marginal or old argument. The inner weight pair in this case is (1.340533,.631334), for which p'≤.766. The maxima on p' apply even for a conditional probability in the fixed history at v. An argument from a child has zero linear part, so it cannot be changed by the rank-one transformation. In the constant branch the product omits one output. In the other branch the two p' weights sum to at most one. Since p≥.25 in both cases, the sum over symbols is at most 1−.25(1−.766)<.942, and the maximum product is below .502. Without a child of its own these bounds improve to .907 and .459.

Thus k=2 always uses the top bounds. If l_e=2 both endpoints are neither AND nor root. The inner AND is then a top with external z and no substitution. It has sum at most .836. If l_e=1 and the inner AND is a child, u cannot be an AND, so the improved child bounds apply. In summary for each entry of the bonus table, multiplying the weights by 2^b_e preserves total mass at most one and each boosted product is at most 2^(−.98). In checking this, the top bounds .891 and .356 are also below the relevant k=1 child bounds for l_e=0,1. The verification uses integer powers and upper endpoints for all real quantities.

On this piece the weights making up t_e are exactly the two factors just used, ignoring defaults. So the length is 2−b with b=t_e+b_e≤1.02. The stronger directed estimate for OO gives P_uv≥1.02P. Interpolate with length two by using length 2−bP/P_uv, a valid conditional code by Hölder since 0<P/P_uv≤1. Its length is at least one. When the two endpoints have different owners the sender keeps the f fork input if present and one share of x. The receiver keeps a share of x and any subsequent affine input. Including also same-owner cases, the expected contribution is at least

    (f+1)p_u + (k−1)p_v + Q_vu − (2−bP/P_uv)Q_uv
      = f p_u + k p_v − (1−bP/P_uv)Q_uv
      ≥ f p_u + k p_v − P_uv + bP
      = (ι p_u+p_v−c_e)/2 + k p_v + bP.

The first line uses that the credit for x comes from owning u or owning v but not u. The inequality uses Q_uv≤P_uv, since 1−bP/P_uv≥0 even if b is negative. For the artificial root loop take ι=−1 and zero credit, which suffices as well.

To make explicit the relation of this calculation to the direct pieces, the expected cost term on a direct or fork-only exit is Q_uv[1−(1−l)P/P_uv]. The bracket is nonnegative even for negative saving and Q_uv≤P_uv. Its upper bound is thus P_uv−P(1−l). An uncoded crossing has the same inequality with zero saving, whether or not the opposite incidence is exclusive.

Every fixed pair of regions specifies a deterministic schedule independent of the shares. For an explicit bound, allow two local operations per expanded gate or fork, two for each raw input restoration, plus separate operations for forming and receiving each transmission. There are fewer than 6n gates and 6n forks. A kernel piece has at most three path wires and at most two transmissions per wire, including the possible ternary message replacing two wire values and counted as one transmission. In fact only one exit per player is needed on each piece, so even allowing two per player per piece and two operations for each gives fewer than 200n operations including the root, output and at most two more operations per eligible gate for its extra symbol. Each can be implemented reading fewer than 16 old bits because only the two argument shares, at most two private inputs and the crossing symbols are needed. The simulation never computes the probability of a symbol.

## F. Adding up

Every unread input gives one credit. The signed sum of the piece endpoint terms ι p_u+p_v uses +1 on each incidence entering a vertex and −1 on each one leaving it. Indeed a piece with an inner fork enters both endpoints. At ordinary vertices this gives d_v p_v with d_v=1 for a gate or the root and −1 for a fork, with the artificial loop cancelling. At eligible ANDs it gives E[X'+Z−R]. By D, the signed count at the original constant marginal ρ gives 2ρ(n−n₀−I). Add the kρ terms from the inner gates and divide the endpoint terms by two. The initial total including the cut charge and unread inputs is

    n₀ + ρ(n−n₀) − 3P₀(S−n+n₀+1).

Stars.md bounds the changes to the signed endpoint and cut terms, including the extra costs and type C code corrections at eligible gates. To those gains we add the code and affine savings of E as well as the remaining Σ k(r_e−ρ) from inner gates.

**Choice of neutral rate.** Suppose W₀≤4.4n. Put D₀=T−(W₀−2n) and D₁=|X|−|C|. Then |D₀|≤2.4n since 0≤T≤W₀/2 and W₀>1.99998n. Let e_GG be the number of edges joining two gates of the kernel, excluding the root. The difference between numbers of gates and forks is 2(n−n₀−I)−1. Subtract their degree sums. All gate-fork edges cancel and the root contributes just one non-loop edge. Hence e_GG≥3(n−n₀−I)−2.

For the counting error let Z be the number of nondiscarded pieces with one or more inner gates and only affine inner gates. If the discarded pieces have J_d inner ANDs, then W₀−T−J−J_d ANDs are in the kernel. Starting from Σ d_v=2(n−n₀−I), omit these ANDs, the root, and the remaining members of O. There are at most Σ l_e+2b_d of the latter. Thus

    |D₁−D₀| ≤ 2n₀+1+6b_d+4Z+Σ(2k−1+l_e).

Here and below sums in the error estimate are over nonlinear pieces. Indeed 2I−J−J_d contributes at most 4 per discarded piece, at most 4 per affine piece and exactly 2k−1 per nonlinear piece. This proves the inequality even with adjacent locked pieces.

Make the beneficiary the sign of D₁, breaking ties toward the positive region. Write ε=1 or −1 for the region being charged. For the beneficiary only, consider

    L(a) = a e_GG + Σ k(r_e−ρ),      0≤a≤H.

Here a is the neutral rate. Every endpoint used by r_e in a nonlinear or discarded piece is in O on an exclusive incidence. As proved in stars.md its marginal equals ρ at a=0 and is at least ρ for the beneficiary throughout. The marginals depend continuously on a, since each indicator uses finitely many comparisons with atomless uniform variables and the marks and other rules are fixed. Thus L(0)=0 and L(H)≥H e_GG. Choose a deterministic a with L(a)=min(Δ|D₁|, H e_GG) by continuity. The other player receives exactly −L(a) from the same terms by exclusivity.

This offsets the term −εΔD₁ of stars.md up to

    (Δ|D₁|−H e_GG)₊ ≤ Δ(|D₁−D₀| + (|D₀|−17 e_GG/30)₊).
If D₀≥0 then D₀≤1.00002n and e_GG≥3(n−n₀−I)−2. Since n₀+I≤n, the second term in parentheses is at most 1.2(n₀+I)+2. If D₀<0 count direct forest links between kernel ANDs to obtain e_GG≥W₀−2T−2J−3b_d. Indeed at most two links per retained nonlinear piece and three per discarded piece can touch inner ANDs. Combining half this bound with 1/15 of the degree bound gives

    −D₀−17e_GG/30 ≤ W₀/2−2n−n/5+J+(n₀+I)/5+1.5b_d+2/15
                     ≤ 1.2(n₀+I)+1.5b_d+2.

Here W₀≤4.4n and J≤I. Adding the two error bounds and counting at most two inner gates per discarded or affine piece, the overall shortfall is at most
    Δ(5n₀+6+11b_d+6.4Z+Σ(3.2k−1+l_e)).

**Sum.** Substitute the two counts in D into the gains in stars.md. We have g≥3α to cover the loss on δ. Each affine piece counted by Z=Z₀ supplies 6.4Δ+α as needed. For nonlinear pieces we have

    g(1−l_e) + P b_e ≥ α(1+1{l_e>0}) + Δ(3.2k−1+l_e),

checked in all six cases by protocol/count.py. Drop the nonnegative term .00495P(W₀−2T) from the coding bound. This gives

    E H* ≥ n₀ + ρ(n−n₀) − 3P₀(S−n+n₀+1)
          + g(S−n−W₀−7b_d−2)
          + P [.12530 n + .04975 w n]
          + α(W₀−6b_d) − Δ(5n₀+6+11b_d)
         > .000029 n.

Indeed g≥α so we can use W₀≤(2+w)n, leaving the nonnegative w coefficient .04975P+α−g. Use 1−ρ−3P₀>5Δ, ρ≥.4999973, b_d≤.000012 n and 5.2058232 n≤S≤5.2058252 n. The count gives over .000031 n before constants of absolute value below 2.

For W₀>4.4n make no moves. Use the original marginals with ν unchanged and P=.98P₀. Drop the nonnegative bonuses. This gives the plain case in protocol/count.py, again allowing for the additive constant,

    E H* ≥ n₀ + ρ(n−n₀) − 3P₀(S−n+n₀+1) + P(.12530+2.4·.04975)n > .000029 n.

For concentration, fix the raw input and shares. Group the extra cost at each eligible AND with its selected x piece. Each such piece has at most one eligible end since the other is in X or C. Every contribution has range length below 32, since it has at most two input credits, at most eight bits of piece charges and at most 1.585 extra. The grouping introduces only flags at an endpoint of the same piece. A vertex uniform influences only pieces incident to a vertex within distance R=328. The cubic ball contains at most 3·2^R−2 vertices by counting nonbacktracking walks. Thus each independent variable enters ≤ D = 2^(R+4) contributions. For nonnegative bounded factors f_e on such variables,

    E product f_e ≤ product (E f_e^D)^(1/D).

To see this, integrate one variable at a time applying Hölder with exponent D to the at most D affected factors, padding with ones. Replacing these by their conditional D-norms adds no dependency and their Dth powers cancel the prior roots at successive integrations. This proves the inequality by iteration. Apply it to exponentials of centered negative contributions and use Hoeffding's lemma on each factor. For fewer than 13n pieces the lower-tail probability at deviation 0.00001 n is at most

    exp(−2·(0.00001 n)^2/(D · 13n · 32^2)) < 2^−120

since n ≥ 2^385. This bound also follows by optimizing the exponential parameter in the bound exp(z² D · 13n · 32²/8).

Averaging first over the raw input and the random regions and then selecting a single pair of regions, the total failure probability in either direction, including C, is at most 3·2^−120 < 2^−108. This pair is fixed at msgs,k before any share or seed is drawn. On all good points each length is at most n−0.000019 n+1 ≤ q−0.000014 n. Section A proves the required record property. The simulation places no restriction on the algorithm, depth, memory, ordering or fan-out of the original distinguishing circuit.