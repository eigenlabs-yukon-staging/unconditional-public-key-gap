# The timed simulation lemma

Use the notation of proof.md. In particular n = q+ℓ₀, n ≥ 2^7870, ℓ₀ < 2^−150 q, and there are K = 2^50 intervals. Fix msgs and k. The circuit is now a Boolean function of the n raw bits (σ₀,t), computed by fewer than 5.2941008 q gates. Each raw bit is the sum over the binary field of two shares. For t we have the two independent q-bit strings of the players, and for σ₀ we use the public split (σ₀,0) after the initial announcements. Here “public” refers only to the two simulated players.

We prove the record property in Section 3 of proof.md for this circuit. We charge messages by nonnegative real lengths. For each fixed receiver share and public seed, the messages from the other player can be coded conditionally on the history so that at every choice the sum of 2^(−length) over possible symbols is at most one. No integral lengths are needed. At any fixed stopping position, transcripts of directional length at most l have cardinality at most 2^l, by multiplying the conditional weights along the tree of histories. The receiver's own messages are determined by its share, the seed and the earlier history. All schedules below are fixed independently of the raw bits. Codes are used for counting only. Actual messages have a fixed alphabet of at most four symbols.

## A. Time intervals and two easy cases

Suppose that initial announcements depend only on separate shares of t. Suppose the later schedule consists of at most 200n operations, each using at most 16 old bits, including private input bits or earlier register values. Public seed bits and the public history can be used freely. Divide the schedule into K intervals with at most ceil(200n/K) operations each, allowing empty intervals. The replay list of Section 3 consists of the sender's old local bits entering the interval, listed by slot. The positions are fixed. Within the interval, the replay computes any new local bits as they are used and has access to incoming transmissions. The first list depends only on the initial share and announcements since the later computation has not begun. Every list has length below 3·10^−12 n. Thus it suffices for each player's total length including initial announcements and output to be at most q−10^−10 n outside an exceptional set of probability 2^−108. The bound applies to prefixes as well. We always make the output public by adding at most one bit per player.

**A small set with few subfunctions.** Suppose some set J of at most n/4 raw bits gives at most 2^(|J|−10^−10 n) different subfunctions by fixing it. Initially assign J to player A and the remaining bits to B by announcing each non-owner's shares of t in these coordinates. Use B as the designated sender in odd intervals. In interval 1, A alone announces the index of the subfunction on fixing J, serialized as a fixed-width binary string. We count the number of distinct indices directly. In the final even interval B alone announces the output by applying it. These two local computations can be arbitrarily large as the designated sender does nothing in each. All replay lists are empty. With B fixed there are at most 2^(n−|J|)·2^(|J|−10^−10 n) records of A before the output. With A fixed there are at most 2^|J| records of B before that output since the subfunction index is determined by A and the initial announcements. This suffices since n−q is negligible compared with the slack. More formally ℓ₀ < 2^−150 q throughout.

**Normal form and graph.** At fixed msgs,k remove nonessential gates by absorbing one-input functions at their uses, eliminate unused gates, and retain a possible free complement on the output. If the output depends on at most one input use the small-set case on unused inputs. Otherwise all remaining gates depend on both arguments and read distinct nodes. Pad to between 5.2941008 n and 5.2941008 n+2 gates by pairs of successive XORs with a raw bit. Each such pair preserves the output and each gate reads different nodes. Use a topological gate order and apply the graph reduction lemma in construction.md with s₀ = ceil(10^−10 n). Its first alternative is the small-set case. Otherwise the graph is reduced with S ≤ 5.2941008002 n gates. At most s₀ appended gates may now be inessential. These are affine projections. Throughout the simulation a gate can absorb a complement of either argument or of its output.

Use the expanded graph with binary forks, root and cubic kernel from construction.md. Let n₀ be the number of unread inputs. The kernel has 2(S−n+n₀+1) vertices and 3(S−n+n₀+1) edges, including the artificial root loop. Each other edge represents a piece with at most two inner vertices. Inner gates have a single-use raw input each. An inner fork has one raw input serving just the two outgoing branches. The possible paths are exactly those listed in the graph reduction lemma. We shall give each player both a direction-dependent count and a schedule on this graph.

## B. Linear forms and the forest of nonlinear gates

Every gate is affine or computes a product yz plus a constant, where y,z are its two incoming bits with possible complements. Call the latter an AND. Fix a topological order. Expand affine operations until each AND argument is a constant plus a linear form of the n raw inputs plus a sum of earlier AND values. Let F be the dimension of the span of the linear forms of all AND arguments. If F ≤ 0.999999999 n, both players initially announce the values on their shares of t of a basis of the forms restricted to t and also the linear part of the output. Once σ₀ is public these values determine all the ANDs and the output. There are at most F+1 announcement bits per player and no further private data in any interval. So assume F > 0.999999999 n. Since all linear forms vanish on the unread coordinates, F ≤ n−n₀. Hence n₀ < 10^−9 n and the kernel has fewer than 13n pieces.

Direct wires between AND gates form a binary forest because an AND in the expanded graph has only one outgoing edge. Cut it into trees by repeatedly detaching a minimal remaining rooted subtree with at least ceil(sqrt(n)) gates, keeping every subtree of that size that is already a component as a finished tree. Fewer than 6 sqrt(n) edges need to be deleted and every resulting tree has at most 2 ceil(sqrt(n)) gates. Its last gate is called the top. Each other AND is a child of its successor. An argument is external if it is not from a child, including an argument on a detached wire. Let W₀ be the number of external arguments.

If W₀ ≤ 2·0.999999999 n, distribute the trees between two owners greedily assigning each to the lighter side by number of external arguments. A tree has at most 2 ceil(sqrt(n))+1 external arguments. Each side gets at most W₀/2 + 2 ceil(sqrt(n)) of them. Evaluate affine gates and forks on the shares separately, putting each constant on one side. For an external argument of an AND each non-owner sends its share to the owner. Internal arguments are already available to the owner. The owner computes the AND and takes its output as its own share, with the opposite share zero. Send both output shares at the end. This is within the budget of A above, with no exceptions. Indeed there are fewer than 6n gates and 6n forks and at most two one-bit sends per gate, and each local evaluation uses just the two argument shares and any received bits. Assume from now on W₀ > 2·0.999999999 n.

## C. A code for a uniform input

We assign weights to the actual bits on directed wires of the expanded graph. They will be used separately or in pairs as subprobabilities. A subprobability for a pair of arguments can be factored into a marginal on the first and a conditional on the second. We use length l = −log(probability), saving 1−l on that wire. The default is probability 1/2. The codes are chosen before drawing a graph coloring.

The ordinary rank of an AND is the increment, 0, 1 or 2, in the span dimension of the linear forms seen at ANDs in the chosen order. It sums to F. For rank one take y to have a new linear form. If z also has a new form, replace z by z+y+1 in the analysis. This preserves yz, and the bit on the second edge can be coded using the first. Now the form of z is in the earlier span. Arguments from children have zero linear part, so y is external in positive rank. At rank two both are external. For ordinary ranks the product π = yz has conditional mean π̄ = π, z/2 or 1/4 respectively, given the earlier forms, by independence of new linear forms of a uniform raw input.

One special choice simplifies the order in which codes can be used. Call a raw input special at a kernel AND u if its only readers are u and an inner AND on the other branch of an inner fork. If both arguments at u are special, assign **effective rank two** to u regardless of ordinary rank, with π̄ = 1/4. Both arguments here are external, distinct raw bits up to complements. The raw input pairs at these exceptional-rank vertices are disjoint since the only other reader of a special input is an inner gate. Their products are therefore independent with mean 1/4. This change does not change the span or the ordinary ranks anywhere else. Everywhere below rank means effective rank unless specified. The sum of ranks is at least F.

Use k₀=1.03527 and λ₀=1.01957 as local code constants. Define w(x)=w₀^(1−x)w₁^x. The weight pairs (w₀,w₁) depend on the rank, number of children and status of an AND.

| Rank | Children | Child | Top |
|---|---:|---|---|
| 0 | 0 | (1.19059, .82946) | (1.26795, .73205) |
| 0 | 1 | (1.19059, .82946) | (1.19385, .80615) |
| 0 | 2 | (1.19059, .82946) | (1.15, .85) |
| 1 | 1 | (1.19059, .82946) | (1.25834, .74166) |
| 1 | 0 | (1.30087, .68981) | (1.30, .70) |
| 2 | 0 | (1.35755, .61596) | (1.30237, .69763) |

Put Y_y=k₀ for an external argument. For a child argument use the child's weight evaluated at its own product, reversing the entries if needed to account for a complement. Define Z_z in the same way. A transformed rank-one z is external whenever it was changed.

* Rank zero has joint weight Y_y Z_z /(4 w(yz)). The first edge uses its marginal (the sum over z) and the second uses the ratio of the joint to that marginal. Order the arguments so a special input is first if present. There cannot be two special inputs at a rank-zero gate.
* Rank one uses 1/2 on y and k₀ λ₀ Z_z /(2 w(z/2)) on z. Use this order if z was transformed. Otherwise the two weights can be used in either order.
* Rank two uses 1/2 on both.

At a top whose successor is no AND the outgoing weight is w(π)/2, with one modification. For an inner AND that is such a top use w(π̄)/2. This last factor will be used only inside a joint code in E, where its normalization is proved. To define this exception we can fix the pieces in D ahead of time. Where the rank-one rule allows either order, make the choices in E, likewise at rank zero subject to the special-input rule.

There is at most one assignment per wire. The 114 oriented cases in weights.py cover both orders and all complements. They check the subprobability bounds for the incoming wires and ordinary outgoing top codes, and at rank two that (k₀ λ₀)^2 ≤ w(1/4). The rank-one square root is bounded by dyadic rationals on both sides. Each individual weight is in [1/16,1]. The two incoming savings total at least log(λ₀^rank Y_y Z_z / w(π̄)). An ordinary outgoing top code supplies credit log w(π). A child supplies the same credit via the argument of its parent. At a detached top the missing credit is at most one bit. At the modified inner tops the denominator cancels exactly.

Let T count the trees after detachment. Each tree with j ANDs has j+1 external arguments and j−1 child links. Thus there are W₀−T ANDs and W₀−2T child links. Summing gives savings at least

    W₀ log k₀ + F log λ₀ − 6 sqrt(n) + Σ (π−π̄) log(w₁/w₀),

where the modified inner tops are omitted in the sum. This omission is deterministic. They have a fresh single-use argument and are never effective-rank exceptions. The terms at ordinary gates are bounded martingale differences with range at most two by the filtration of linear forms. Put zero in this martingale at omitted gates and at effective-rank exceptions. The sum for exceptional gates separately consists of independent centered variables with range at most two by disjointness. Both sums have fewer than 6n terms. Hoeffding's inequality, in its conditional form for the martingale, bounds each probability of falling below −10^−9 n by exp(−10^−18 n/12). Their union has probability below 2^−120. No independence between sums is used.

Since log(k₀² λ₀)>.12797 and log k₀>.0499 by weights.py, outside this exception the total is at least

    (0.999999999·.12797 − 2·10^−9)n − 6 sqrt(n) + .04975 w n,

using the scalar w=(W₀−2n)₊/n here and below. This probability refers to uniform independent (σ₀,t) at fixed msgs,k. Each weight depends on the true wire values alone, independently of their decomposition into shares.

## D. Which vertices must have a single owner

On a directed piece write u for its upstream kernel endpoint and v for its downstream endpoint. With an inner fork write u for the endpoint on the branch without an inner gate. If neither branch has such a gate we can choose either orientation. Loops have both endpoints equal.

We call a wire coded if it is assigned one of the non-default code rules in C. A direct edge can of course have only one code. If a wire entering an AND has an input in its linear part not present at any earlier AND or the other argument, the wire has the default probability. Indeed it is fresh at positive rank and can be taken as y, with the other argument already known modulo earlier forms in the rank-one case. The effective-rank exception also gives the default. In particular a single-use raw input to an inner AND is uncoded. All the input stems into inner forks and affine gates are uncoded as well.

We first reserve a small number of pieces on which no savings will be needed. Discard the codes of every piece containing an inner projection or any detached wire. There are at most s₀+6 sqrt(n) such pieces. Consider pieces with two essential inner gates, the second nonlinear. The two single-use inputs together induce at most three functions on the upstream bit. Indeed fixing the second input one way makes the result constant, and the other way gives at most two functions. Different such pairs use disjoint inputs. If there are at least ceil(10^−9 n) such pieces, take exactly this many pairs as J. The number of subfunctions is at most three to that power, because each induced one-bit function can be substituted into the circuit. Since 3^5 < 2^8, this is the small-set case of A. Otherwise discard the codes on those pieces too. The number b_d of discarded pieces is at most 1.2·10^−9 n. At most three path wires per such piece have lost their savings, each losing at most one. No code on an input stem is lost. Write t_e for the sum of 1−l on retained wires of a piece e, and take zero for the artificial root loop. On the good inputs of C,

    Σ t_e ≥ .12796999 n + .04975 w n.

Call the remaining pieces containing an inner AND nonlinear pieces. There are J of them. Such an AND comes first along the path and is the only inner AND of its piece. It may be followed by one essential affine gate on a directed path. Let O consist of all kernel ANDs, the root and both endpoints of all nonlinear and discarded pieces. Put all other gates in X and all remaining forks in C. Letters X and C here denote vertex sets. For each nonlinear piece let l_e be the number of endpoint incidences which are neither AND nor root, counting multiplicity.

For disjoint vertex types A and B let e_AB count the edges between them. For A=B count internal edges once each. Loops count as single edges with two incidences. Then

    |O| ≤ W₀−T−J + Σ l_e + 2 b_d + 1,
    e_OO ≥ W₀−2T − Σ(2−l_e) − 3 b_d + J.

The sums here are over nonlinear pieces. Indeed the J inner ANDs need no kernel vertices. Direct links between kernel ANDs give distinct OO edges. A link touching an inner AND must be one of the path wires of its piece. For a nonlinear piece it must abut an AND endpoint, so there are at most 2−l_e such links. For a discarded piece there are at most three. Each nonlinear piece itself gives one further OO edge distinct from the direct ones. Put

    δ=e_OO−[W₀−2T−Σ(2−l_e)−3b_d+J] ≥ 0.

The degree sum in O now gives

    |X|+|C|−|∂O| = 2(S−n+n₀+1)−4|O|+2e_OO
                 ≥ 2(S−n−W₀) + Σ(2−2l_e) − 14 b_d − 4 + 2δ.

**Eligible gates.** Call an input incidence of a kernel AND v usable when its opposite endpoint belongs to X. Also count it as usable when the opposite endpoint belongs to C, the piece has no inner gate and the other input of v is not special as defined in C. Let d*(v) count these usable inputs, and m be their sum over all kernel ANDs. At each gate with d*(v)>0 choose one usable input. Prefer a usable input from C, calling the gate type C in that case. Among such inputs at rank one prefer an input with a new linear form if possible. If no usable C input exists choose an X input and call the gate type X. Thus both input pieces of a type X gate with two usable inputs have opposite endpoints in X. All remaining ties are deterministic. The gates making a choice are called eligible. Write x for the chosen input, z for the other one and r for the result, absorbing input complements. The chosen piece can have an inner fork. It cannot be nonlinear or discarded since its opposite endpoint is outside O, so x is never a special input.

Let I count all inner gates and Z₀ count nondiscarded pieces with at least one inner gate but only affine inner gates. The signed kernel count, +1 for gates and the root, −1 for forks, is 2(n−n₀−I). Indeed there are S−I kernel gates and S−n+n₀+1−(n−n₀−I) kernel forks, since each read input enters one inner vertex. We will use

    m ≥ W₀−3δ−Σ(1+1{l_e>0})−6b_d−Z₀.

Every usable incidence gives one external argument. We count the remaining external arguments, including those at gates with just one usable input. At a kernel AND an argument from X is always usable. On an edge to C a failure is possible if the piece has an inner affine gate, accounting for at most Z₀ arguments since C is a fork. It is also possible when the other input is special. Charge such a failure to the piece with the inner AND reading that special raw bit. This costs at most one per retained nonlinear piece and at most two per discarded piece.

On a nonlinear piece put a_e=2−l_e and let f_e count the undetached forest links on the piece touching its inner AND. Then f_e≤a_e. Let L_d count forest links touching inner ANDs on discarded pieces. If B₀ counts forest links directly joining kernel ANDs then W₀−2T=B₀+Σ f_e+L_d. The number R₀ of OO edges besides the B₀ links and J retained nonlinear pieces satisfies

    δ = R₀ + Σ(a_e−f_e) + (3b_d−L_d).

The R₀ edges cover at most 2R₀ uncovered kernel arguments. The B₀ links are internal to trees. The discarded pieces additionally have at most four inner arguments each, which together with the two special exceptions gives at most 6b_d.

On a retained nonlinear piece let u_e count the incidences entering kernel ANDs. This accounts for at most 2+u_e−f_e external arguments before any special exception, using the two inputs of the inner AND. If f_e<a_e we get at most 3+(a_e−f_e) including the special exception, hence at most 1+3(a_e−f_e). If f_e=a_e no such exception can occur, because the unmodified raw branch at an inner fork cannot give a forest link to the inner AND. The count is then at most two. When also l_e=0 there have to be two links to this inner AND, hence one upstream kernel AND contributes an output and u_e≤1. This gives at most one uncovered argument in that case. Summing proves the bound including pieces with a root endpoint.

## E. Routing with two regions

Use the regions of stars.md with the rates and constants defined there. Section F specifies the neutral rate and beneficiary. Write γ=α+β where α=.205h and β=.0044P_min. The scaled quantities d′,h′,α′,β′ are in stars.md. Throughout E and F the drift cap is d=.001513.

**Credit for new forms.** At every AND choose a basis of its new linear forms among its external arguments modulo the earlier span. Use an arbitrary deterministic choice. Write F_i for the number of basis arguments that are usable at gates with d*(v)=i, and F_miss for the number that are not usable. By ordinary ranks, F₁+F₂+F_miss=F. At a gate with d*(v)=2 both inputs are external and neither can be special. Let B₁ and B₂ be the sets of these gates of ranks one and two respectively. Thus F₂=|B₁|+2|B₂|.

For gates in B₁ multiply both code probabilities on the old argument (after any rank-one change of variable) by 1.00316. The exact bounds in weights.py give a sum at most one, each entry at most .598 and log(1.00316)≥.0044. The old argument here must be on a direct or fork-only piece. A last essential affine inner gate introduces a single-use coordinate new even given the other argument, so at rank one it cannot occur on the old or transformed argument wire. A nonlinear or discarded piece has both endpoints in O, which precludes usability. No special input or inner product code requires the boost. At a type C gate the boost can apply to the chosen argument x itself. In that case x is an old form with its own independent weight and z is fresh. Apply the boost before the tilt. In the piece estimates use t_e including this extra saving. This adds at least .0044|B₁| to the lower bound in D without changing the martingale in C.

For v in B₂ let t_v be the true bit z on a type X gate and x on a type C gate. Both new forms are independent and fair conditional on the earlier forms. Thus the t_v−1/2 terms, with zero at all other ANDs, form martingale differences with range at most one. Hoeffding's inequality with fewer than 6n terms gives

    Σ_{v in B₂}(.590−t_v) ≥ .090|B₂| − 10^−9 n

except with probability at most exp(−2·10^−18 n/6)<2^−120. Include this additional exception in the good-input test.

Each player has a region. At ordinary vertices this means a single membership flag for that player. At an eligible AND there are three flags X', Z and R for the x, z and r incidences, respectively. These flags concern ownership and are distinct from the values on their wires. At each incidence in O ownership is exclusive except at X'. For a type X gate either player's flags satisfy X'≥Z,R. At type C they satisfy X'≤Z,R. Elsewhere either, both or neither may be members. In every piece calculation use the endpoint flags for its particular incidences. For instance, p_u is the marginal membership of the charged player at u on that piece.

For that player put one credit on every raw input share it keeps, including formal shares of the seed, and on every unread coordinate. Deduct its charges on later messages up to the final output announcement. Write H* for this net credit. Initial announcements send each player's share on the t coordinates it does not keep. Thus total transmitted length including output is at most n−H*+1.

Here is the share convention. At an exclusively owned vertex, the owner has the actual bit and the other share is set to zero. At a vertex in both regions, the players use additive shares. At a vertex in neither region, both know the actual value and may use its public split (value,0). At affine gates apply the map separately to shares with its constant on just one side. At forks copy the shares. For a wire leaving a player's region that player sends its share. The receiver knows the other share and can reconstruct the true value. This gives precisely the available inputs required in all four membership cases at the receiving vertex, using the indicated resplitting if the value is known to both. A player whose region contains neither endpoint need not know the other player's share. In particular a coded wire can use a probability on the actual bit, since for the fixed receiver's data and prior history its received share determines that bit injectively. The assignments to a raw input below prescribe the same membership convention, with every unkept share revealed in the initial announcements. Kernel ANDs outside the eligible set are exclusively owned and evaluated there. A complemented share is obtained by flipping the designated share, or by flipping the actual bit when its owner has reconstructed it.

**Type X ANDs.** Here x,z refer to the input bits with complements absorbed, so the gate computes xz up to an output complement. Arrange the incoming codes so z can always be delivered first. At rank zero take z first since x cannot be special. At rank one if z is fresh take it as the first fresh argument, changing x if needed. If z is old it has a weight independent of x. Rank two uses fair weights. Deliver z to the Z owner. If X' is exclusive then Z and R have that same owner and we can deliver x there and compute the gate. If X' is shared, neither player exits on the x incidence, so computing the two local shares of x needs no conditional code on this incidence. In fact the inner vertices on such a piece, if any, are all assigned to both by the union rule below, except that a raw fork with no inner gate takes the marks of the opposite endpoint. In that fork case its shares also require no final transmission to the shared incidence.

If X' is shared and Z=R, the player outside R sends its x share at unit length to the common owner. If Z and R have different owners, X' must be shared. The Z owner sends one of three symbols to the R owner, giving z and only in case z=1 the Z owner's x share. This tells the recipient the unary function of its own x share giving the AND output. Outside B₂ use the uniform three-symbol code with length log 3≤1.585 since 3^200<2^317. In B₂ assign probability 1/2 to the symbol for z=0 and 1/4 to each remaining symbol. Write λ_v=.585 in the first case and λ_v=z in the second. The R owner now holds the result and takes the other share to be zero. Thus in both directions the extra cost at this gate is bounded by

    X'−R + λ_v Z(1−R).

Indeed it is zero if X' is exclusive, one for the extra sender in the equal-owner case, and at most 1+λ_v for the sender in the unequal-owner case. We charge this polynomial in the flags separately from the pieces below.

**Type C ANDs.** Here arrange to deliver x first. This is possible at rank zero since z was chosen to be nonspecial. At rank one if x is fresh, take it as the first fresh argument and transform z if necessary. Otherwise x is the old argument with its own weight independent of z. At rank two the fair weights suffice. An X' membership must agree with the Z and R owner if it exists, and both players know x when neither has membership. Thus the Z owner always has x when needed to decode z. If Z and R have different owners then X' is empty and both know x. The Z owner sends z at unit length only if x=1. If x=0 both players know that this slot is empty and the R owner can evaluate the constant output. The receiver's data and prior history already determine this decision. This preserves both the conditional codes and fixed schedule. The extra cost is x Z(1−R).

For v in B₂ keep the original fair code on x. Otherwise use the following tilt. The original weights p₀,p₁ on the chosen x wire sum to at most one. This is an external argument since the other endpoint is a fork. Before any boost the first rank-zero marginal on an external argument is at most .57735 in either position and at least .420. The same bounds hold for an old external argument at rank one, since its sibling is fresh and hence external as well. The remaining cases have fair weights. Therefore after any boost we have .420≤pᵢ≤p_max=.57735·1.00316. Set θ_v=.590 for every gate using the tilt. For z₀=h_v/P≤.12 use for transmission of that input the new weights

    p'ᵢ = pᵢ 2^{z₀(i−θ_v)},    i=0,1.

The sum is convex in z₀. At zero it is at most one. At .12 use 1+p_max(2^.12−1)≤1.05029≤2^.0708, verified by integer powers in weights.py.

Thus this is a valid code, independent of z. Lengths remain below four. Keep the original accounting of Section C including its martingale bound. On these chosen pieces only, the new code will contribute the separate correction C_v=h_v(x−θ_v) in the nominal estimate (C_v=0 in B₂), added in stars.md.

Write k for the number of inner gates, f for the indicator of an inner fork and ι=2f−1. Each piece has k+f raw inputs. On a chosen type C piece subtract its C_v correction from the contribution for now and count it in stars.md instead. We will obtain on every good raw input a remaining expected contribution to H* of at least

    (ι p_u + p_v − c_e)/2 + k r_e + P(t_e + b_e) − E_e + (2d+γ) [essential affine inner gates only, k≥1].

Here r_e equals p_u for discarded pieces, p_v for nonlinear pieces and ρ otherwise. The last bonus applies only to nondiscarded pieces. Use b_e=0 except on nonlinear pieces where we take the following bonuses. Increase .028 to .145 when a_e−f_e≥1 in the notation of D.

| l_e | k=1 | k=2 |
|---:|---:|---:|
| 0 | .028 | .180 |
| 1 | .145 | .183 |
| 2 | .248 | .248 |

Expectations in this formula are over the regions, at fixed raw bits. The simulation choices are independent of raw inputs and use their values only when performing the prescribed operations.

**1. No inner gate.** For an inner fork, at most one path wire is coded. If both ends are ANDs, the earlier reads a fresh input unique at that step, since its only other use is at the later gate. If only one is an AND, the other wire is uncoded. Orient the path toward v on the coded wire, breaking ties arbitrarily. Give the inner fork and its input the same memberships as u. On both this path and a direct wire the only transmission from the specified player is at an exit from u to v. Use length one if uncoded. If coded then at least one endpoint belongs to O. Use L_e=min(P,P_uv) and length

    1 − (1−l) L_e/P_uv,

where l is the assigned length in C. Since P_uv≥L_e>0 this is nonnegative and gives a valid code by Hölder's inequality interpolating between the fair binary code and the code of C. The expected input credit is f p_u. On a chosen type C piece the fork endpoint has no code of its own. Use the direction toward the AND, placing any inner fork and its input with the C endpoint. Use the prescribed tilt even when the original weight was the default. Write s for the saving after the change of code on this piece. Then Ps=P t_e+C_v there and Ps=P t_e elsewhere. The expected cost is at most P_uv−L_e s.

Whenever L_e<P the piece joins a vertex of X or C to O. A coded argument on this piece must be external and have weight at most .640, or the wire is an ordinary top output with weight at most 1.30237/2. Even after a tilt, .598·2^(.12·.410)<.640. On a chosen C piece this also gives s≤log(2p_max)+.0492≤.262 by the powers in weights.py. Thus s≤log(1.30237)<.4. The directional deficits in stars.md now imply (P−L_e)s≤E_e on both chosen and unchosen edges. This proves the piece estimate.

**2. Essential affine inner gates only.** Give every inner vertex and input of the piece the union of the memberships at u and v. Use unit lengths. Each player gets k+f credits when present at one or both ends. It pays nothing unless present at exactly one end. In that case it pays one at most, and on a directed path pays zero when present only at v. Thus the expected contribution is at least

    (ι p_u + p_v)/2 + k(p_u+p_v)/2.

Indeed in the mixed cases the right side before averaging is (k±1)/2 on a directed path and (k+1)/2 on a fork path. For directed paths only a top AND output entering the first affine gate can be coded. The final wire has a fresh single-use coordinate. For a fork the final wire also has that fresh input if u is an AND. If u is affine the single-use coordinate still appears nowhere else before v. The raw fork bit z entering u, if u is an AND, is fresh there. Any other occurrence in the earlier linear forms or the other argument must pass through the inner affine gate with its own single-use input x, hence occurs as z+x. Thus no fork-path wire is coded in this case. We have t_e≤log(1.30237)<.4 by fifth powers. The bound c_e/2≥P−d is given in stars.md. On such affine pieces each endpoint has membership probability at least ρ−J₀ where J₀=max(2U+g,3H,d+3H). Indeed a fork in C cannot be neutral. It loses at most U along each of its two other edges, and at most g by ordinary moves on this edge since the edge cannot be a chosen type C input. A gate in X can lose membership by neutral moves of rate at most 3H, or as a star center with all neighbors in C at rate at most s₊, in which case there are no neutral moves at the gate. Exclusive O incidences lose at most 3H+d by the indicated bounds on their marginals. A chosen X input only gains from the split. This covers all endpoints including an eligible AND.

For an uncoded piece use k≤2 and

    P−d ≥ 2J₀+2d+γ.

For a coded piece u is a top AND with an exclusive output incidence and p_u≥ρ−3H−d. Use instead

    .6P−d ≥ J₀+3H+d+2d+γ.

Both inequalities are checked by protocol/count.py. They also hold when a nonzero bonus is only partly needed.

**3. Endpoints with exclusive ownership.** Every remaining piece has both endpoints in O. Neither endpoint incidence can be X', since its opposite endpoint belongs to O. Exactly one player owns each endpoint incidence. Their marginals may differ. Write Q_uv for the actual probability that u is owned by the specified player and v by the other. Thus Q_uv−Q_vu=p_u−p_v and Q_uv≤P_uv as in stars.md. If the owners agree, assign all k+f inputs to that owner and do everything there. On a discarded piece with different owners give all k+f inputs to the owner of u and transmit just the final bit at unit length to v. Its expected contribution is at least

    (k+f)p_u−Q_uv ≥ (k+f)p_u−P_uv = (ι p_u+p_v−c_e)/2 + k p_u.

Now consider a nonlinear piece with different owners. On a fork path put the fork input with u. Let x be the single-use raw input of the inner AND. Let z be the bit entering the inner AND along the path, available at u's side. Keep the two shares x_A,x_B of x private, writing A for the side of u and B for the side of v in this paragraph. If there is a subsequent affine inner gate put it and its single-use input with B. Its last wire into v is uncoded by freshness.

A sends B a symbol giving z and, only when z makes the gate depend on x, the bit x_A. This is a three-symbol alphabet. It represents the unary function that maps x_B to the gate output r₁, which B can now evaluate. Charge the symbol using a probability p(z)·p'(r₁). Here p' is the probability on the outgoing wire of the inner AND. Normally p is the probability on the wire bringing z into that AND. There is one additional possibility on a fork path, detailed next. For every fixed B share and prior history the symbols inject into pairs (z,r₁). In the nonconstant branch the two values of x_A produce opposite outputs, and in the constant branch there is only one symbol. We verify the joint subprobability bound below, including the modified top case. The charge is a function of the raw bits alone, even though the symbol can depend on the split.

On a fork path the wire bringing z into u may itself be coded. If u is affine this cannot happen. If u is an AND, the earlier of u and the inner AND has the raw fork input fresh, so at most one of these two wires is coded. If it is the wire into u, use its probability for p instead. It is available without knowing u's other argument. Indeed the inner AND has already appeared in the rank order, so z is in the earlier span at u. At rank one z is the unchanged, old argument and its code does not depend on the fresh one. At rank zero it is first by the special-input ordering. If u has two special inputs its effective rank is two. This is the reason for the effective-rank convention.

Here is a precise way to schedule the messages. Initial allocations restore every single-owner input and form all needed shares. Then evaluate the kernel in a topological order inherited from the expanded graph. Perform the computation in each piece as its endpoint needs the result. For a piece with an inner fork, the raw value or its required shares at the fork are ready from the start, so the branch into u can be used earlier or later. If the other branch uses that input jointly in a symbol, its sender already has the input. At a type X AND use z then x. At a type C AND use x then z. Perform the extra transmission last. At a receiving AND deliver the first argument before the second in its code order. A local argument needs no communication. The only conditional rules are at a second incoming wire, or the change of variable at rank one. When using such a rule the first argument is available to the receiver. At type X the only possible conditional rule is on x, and its receiver has z. At type C it is on z, and its owner has x. In case 3, if the inner AND is followed by an affine gate then p' is a modified top factor. Otherwise the result r₁ is the argument delivered to v. The incoming probability p at the inner AND is independent of x since x is fresh on its separate single-use wire. In particular no conditional probability at an undelivered later gate is needed. When one of a pair of codes is discarded the underlying wire is still locally available or delivered as before. This also justifies the code order if the fixed receiver's other inputs have crossed in the opposite direction at previous operations.

**Ternary lengths.** For the inner AND let z=0 be the constant branch, accounting for any input complement. Its rank is one or two since x is fresh and single-use. In the following estimates complements are allowed on either wire. All the numerical inequalities are checked in weights.py.

If the inner AND is a top, it cannot feed another AND directly since detached wires have been discarded. The factor p' is the modified w(π̄)/2. At rank one z is old. The conditional mean is z/2 and the substituted fork code cannot occur, since then the inner AND would have read the fresh fork input before u and had rank two. Consequently the product weight on each symbol with value z is exactly k₀λ₀Z_z/4. The sum over the three symbols is k₀λ₀(Z₀+2Z₁)/4, at most .880, or .820 for an external input. At rank two p'=w(1/4)/2≤.5571. Here p=1/2 except for a possible substituted external marginal at rank zero or unchanged rank-one argument, whose entries are between .420 and .57735 and sum to at most one. A substituted external weight here is unboosted because the raw input is special at u, precluding two usable inputs. Thus the weight sum is at most .5571·(2−.420)≤.8803, or .5571·1.5≤.836 without substitution. In all top cases the maximum individual product is at most .360. For these bounds both the maximum entry and the largest weighted sum Z₀+2Z₁ over the three possible child pairs and both orders are attained using (1.35755,.61596), as also checked by weights.py.

If the inner AND is a child, its successor is v and k=1. When it has its own child, the inner rank is one, p≤.72098, and the inner weight pair is (1.19059,.82946), for which p'≤.68008. Otherwise .420≤p≤.57735 including any substituted external marginal or old argument. The inner weight pair in this case is (1.30087,.68981) or (1.35755,.61596), both with p'≤.766. The maxima on p' apply even for a conditional probability in the fixed history at v. An argument from a child has zero linear part, so it cannot be changed by the rank-one transformation. In the constant branch the product omits one output. In the other branch the two p' weights sum to at most one. Since p≥.25 in both cases, the sum over symbols is at most 1−.25(1−.766)<.942, and the maximum product is at most .49034. Without a child of its own these bounds improve to .902 and .443.

Thus k=2 always uses the top bounds. If l_e=2 both endpoints are neither AND nor root. The inner AND is then a top with external z and no substitution. It has sum at most .836. If l_e=1 and the inner AND is a child, u cannot be an AND, so the improved child bounds apply. For l_e=0 and a_e−f_e≥1, a child with its own child is impossible because those two links would give f_e=2. Hence the improved bounds apply there as well. In summary for each entry of the bonus table, multiplying the weights by 2^b_e preserves total mass at most one and each boosted product is at most 1/2. In checking this, the top bounds .8803 and .360 are also below the relevant k=1 child bounds for l_e=0,1. The verification uses integer powers and upper endpoints for all real quantities.

On this piece the weights making up t_e are exactly the two factors just used, ignoring defaults. So the length is 2−b with b=t_e+b_e≤1. The directed estimate for OO gives P_uv≥P. Interpolate with length two by using length 2−bP/P_uv, a valid conditional code by Hölder since 0<P/P_uv≤1. Its length is at least one. When the two endpoints have different owners the sender keeps the f fork input if present and one share of x. The receiver keeps a share of x and any subsequent affine input. Including also same-owner cases, the expected contribution is at least

    (f+1)p_u + (k−1)p_v + Q_vu − (2−bP/P_uv)Q_uv
      = f p_u + k p_v − (1−bP/P_uv)Q_uv
      ≥ f p_u + k p_v − P_uv + bP
      = (ι p_u+p_v−c_e)/2 + k p_v + bP.

The first line uses that the credit for x comes from owning u or owning v but not u. The inequality uses Q_uv≤P_uv, since 1−bP/P_uv≥0 even if b is negative. For the artificial root loop take ι=−1 and zero credit, which suffices as well.

To make explicit the relation of this calculation to the direct pieces, with any code change incorporated in the length, the expected cost term on a direct or fork-only exit is Q_uv[1−(1−l)L_e/P_uv]. The bracket is nonnegative even for negative saving and Q_uv≤P_uv. Its upper bound is thus P_uv−L_e(1−l). An uncoded crossing has the same inequality with zero saving, whether or not the opposite incidence is exclusive.

Every fixed pair of regions specifies a deterministic schedule independent of the shares. For an explicit bound, allow two local operations per expanded gate or fork, two for each raw input restoration, plus separate operations for forming and receiving each transmission. There are fewer than 6n gates and 6n forks. A kernel piece has at most three path wires and at most two transmissions per wire, including the possible ternary message replacing two wire values and counted as one transmission. In fact only one exit per player is needed on each piece, so even allowing two per player per piece and two operations for each gives fewer than 200n operations including the root, output and at most two more operations per eligible gate for its extra symbol. Each can be implemented reading fewer than 16 old bits because only the two argument shares, at most two private inputs and the crossing symbols are needed. The simulation never computes the probability of a symbol.

## F. Adding up

Every unread input gives one credit. The signed sum of the piece endpoint terms ι p_u+p_v uses +1 on each incidence entering a vertex and −1 on each one leaving it. Indeed a piece with an inner fork enters both endpoints. At ordinary vertices this gives d_v p_v with d_v=1 for a gate or the root and −1 for a fork, with the artificial loop cancelling. At eligible ANDs it gives E[X'+Z−R]. By D, the signed count at the original constant marginal ρ gives 2ρ(n−n₀−I). Add the kρ terms from the inner gates and divide the endpoint terms by two. The initial total including the cut charge and unread inputs is

    n₀ + ρ(n−n₀) − 3P₀(S−n+n₀+1).

Stars.md bounds the changes to the signed endpoint and cut terms, including extra AND costs and the C_v corrections at type C. To those gains we add the code and affine savings of E as well as the remaining Σ k(r_e−ρ) from inner gates.

**Choice of neutral rate.** Use the upper drift d=.001513 and actual drift d′=td from stars.md. Write D₀=T−(W₀−2n), D₁=|X|−|C| and M for the number of two-usable type X gates. Let e_GG be the number of edges joining two gates of the kernel, excluding the root. The difference between numbers of gates and forks is 2(n−n₀−I)−1. Subtract their degree sums. All gate-fork edges cancel and the root contributes just one non-loop edge. Hence e_GG≥3(n−n₀−I)−2.

If the discarded pieces have J_d inner ANDs, then W₀−T−J−J_d ANDs are in the kernel. Starting from Σ d_v=2(n−n₀−I), omit these ANDs, the root, and the remaining members of O. There are at most Σ l_e+2b_d of the latter. Thus

    |D₁−D₀| ≤ 2n₀+1+6b_d+4Z₀+Σ(2k−1+l_e).

Here and below sums in the error estimate are over nonlinear pieces. Indeed 2I−J−J_d contributes at most 4 per discarded piece, at most 4 per affine piece and exactly 2k−1 per nonlinear piece. This proves the inequality even with adjacent locked pieces.

Let Q=ΔD₁−d′M. Make the beneficiary the sign of Q, breaking ties toward the positive region. For this player consider

    L(a) = a e_GG + Σ k(r_e(a)−r_e(0)),      0≤a≤H.

Here a is the neutral rate. All the relevant endpoints of nonlinear or discarded pieces lie in O on exclusive incidences. The other pieces have r_e=ρ. At each relevant incidence neutral motion is disjoint from eligible splits and can only increase the beneficiary marginal compared with its value at a=0. The other region changes by the opposite amount. Because the indicators use finitely many comparisons with atomless uniform variables, their marginals vary continuously. Thus L(0)=0 and L(H)≥H e_GG. Choose a deterministic a with L(a)=min(|Q|,H e_GG).

In nonlinear pieces the downstream endpoint cannot be a two-usable AND, since its incoming piece is nonlinear. Thus r_e(0)=ρ there. Discarded pieces may have an upstream two-usable gate, costing at most 2d b_d since k≤2 and |r_e(0)−ρ|≤d. After offsetting −εQ from stars.md, the further shortfall is at most (|Q|−H e_GG)₊.

The R₂ pieces of stars.md have two input incidences, hence an inner fork and two kernel AND endpoints, allowing coincident endpoints. They contribute two external arguments each. They are OO pieces and neither argument is usable. None is a direct forest link. At the M type X gates counted above the 2M input pieces each join two gates with the other endpoint in X, so all are distinct and disjoint from those R₂ pieces and the direct links. Thus W₀≥2M+2R₂. Put m₀=tM, with t=min(1,2n/W₀), so m₀≤(1−u₀)n.

At least W₀−2T−2J−3b_d direct forest links join kernel ANDs, by D. Counting them in addition to the edges just identified gives a second independent bound

    e_GG ≥ W₀−2T−2J−3b_d + 2M + R₂
         ≥ 4m₀ + 3u₀n − 2T − 2J − 3b_d.

We show that H e_GG covers the main part of |ΔD₀−d m₀|. On the positive side, T≤W₀/2 implies D₀≤2n−W₀/2≤(1+10^−9)n. Use the degree bound with weight (1+10^−9)Δ/3≤H to obtain a shortfall at most (d−2Δ)(n₀+I+2/3), using d≥(3+10^−9)Δ.

For the opposite side use the second edge bound with weight Δ/2 and the degree bound with weight H−Δ/2≥0. Then

    H e_GG ≥ 2Δm₀ + 1.5Δu₀n − ΔT − ΔJ − 1.5Δ b_d
             + (d−2Δ−3Λu₀)(n−n₀−I−2/3).

Since n−m₀≥u₀n and d−Δ/2≥3Λ, this is at least d m₀−ΔT−ΔJ−1.5Δb_d−(d−2Δ)(n₀+I+2/3). Also −D₀≤wn−T. Adding the error Δ|D₁−D₀| gives

    (|Q|−H e_GG)₊ ≤ Δ|D₁−D₀| + Δwn + ΔJ + 1.5Δb_d + (d−2Δ)(n₀+I+2/3)
      ≤ Δwn + (2Δ+d)n₀ + Δ + 2d/3 + (6Δ+2d)b_d + 2d Z₀
        + Σ[l_e Δ+kd].

Indeed I uses at most two gates per affine or discarded piece. For each retained nonlinear piece the payment is (2k−1+l_e)Δ+Δ+(d−2Δ)k. We rounded up the terms for unread inputs and discarded pieces.

**Sum.** Combine the gains in stars.md with the piece bounds in E. The terms Σ E_e cancel. At one-usable gates the payment γ covers α′ per usable argument and β′ per usable basis argument. At two-usable gates use the α′ payment, the extra .0044P|B₁| on old arguments, and h′ times the centered estimate for B₂. Since .0044P≥.0044P_min≥β′ and .090h′≥2β′ these provide

    α′m + β′(F₁+F₂) − 10^−9 hn
    ≥ α′W₀ + β′F − α′(W₀−m) − β′F_miss − 10^−9 hn.

The drift decreases with increasing W₀. In fact α′W₀ = αW₀ − .205 d w n exactly. Since β≤.045h, the function min(β,.045(L+td)) is concave in t with endpoint values min(β,.045L) and β. We have 1−t≤w/2 and (1−10^−9)n<F≤n. Thus

    β′F ≥ (1−10^−9)βn − max(0,β−.045L) w n/2.

For the missing arguments use δ=R₀+Σ(a_e−f_e)+(3b_d−L_d) from D. A missing argument costs at most γ, and costs at most α when it does not belong to the chosen basis. An R₀ piece contributes at most two missing kernel arguments. When it contributes two it has an inner fork. If there is no inner gate, the two arguments use the same raw bit up to complementation, so at most one can be chosen as a basis increment. Put c₂=2α+β−g>0. Since g≥γ, the cost of uncovered kernel arguments on R₀ is at most gR₀+c₂R₂ except for up to one extra β for each R₂ piece with an inner gate.

In the latter case the R₀ piece is either affine or discarded. An affine R₀ piece cannot require a payment for an unusable C incidence, since both endpoints are in O. Charge the extra β to the γ reserved for the affine piece. On any other affine piece γ suffices for the possible C failure. Thus 2d+γ suffices for the drift error and these costs on each affine piece. On a discarded R₀ piece with both an inner fork and a gate there is at most one inner gate. The discarded allowance of 6γ covers two inner arguments, two special exceptions and the extra β. On all other discarded pieces it covers the four possible inner arguments and two special exceptions. The special exceptions are counted on the pieces giving rise to the special raw bits, as in D. Ignore the nonnegative g(3b_d−L_d).

On nonlinear pieces put r=a_e−f_e. The count including a possible special exception is at most N_r=3+r when r>0 and N_r=1+1{l_e>0} otherwise. For all 0≤r≤2−l_e, the exact checker gives

    g(1−l_e+r) + P b_e ≥ γ N_r + l_e Δ+kd.

The extra cost satisfies c₂R₂≤c₂u₀n+c₂wn/2. Indeed for W₀>2n use R₂≤W₀/2 to bound (1−t)R₂, and otherwise t=1. On the other hand, P=P_min+Λu₀ multiplies the whole summed code lower bound from D. This gives at least .12796999Λu₀n of additional gain, which pays c₂u₀n by the check in protocol/count.py. Only the aggregate code saving is used here. Individual terms may be negative.

The remaining terms give, writing ε₀=10^−9,

    E H* ≥ n₀ + ρ(n−n₀) − 3P₀(S−n+n₀+1)
          + g(S−n−W₀−7b_d−2) + αW₀
          + P_min [.12796999 n + .04975 w n] + (1−ε₀)βn − ε₀hn
          − Δwn − (2Δ+d)n₀ − Δ − 2d/3 − (6γ+6Δ+4d)b_d
          − [.205d + max(0,β−.045L)/2 + c₂/2] w n.

Since g≥α, use W₀≤2n+wn. Now .04975P_min+.205L−g≥Δ+max(0,β−.045L)/2+c₂/2 covers the w term. Use 1−ρ−3P₀>2Δ+d, ρ≥.4999991, b_d≤1.2·10^−9 n, S≤5.2941008002 n in the cost and S≥5.2941008 n in the gain. The checker gives over 4ε₀ n before the additive costs 3P₀+2g+Δ+2d/3. Thus E H*>3ε₀ n.

For concentration, fix the raw input and shares. Group the extra cost at each eligible AND with its selected x piece. Each such piece has at most one eligible end since the other lies in X or C. Every contribution has range length below 32, since it has at most two input credits, at most eight bits of piece charges and at most two extra. The grouping introduces only flags at an endpoint of the same piece. A vertex uniform influences only pieces incident to a vertex within distance R=7768. The cubic ball contains at most 3·2^R−2 vertices by counting nonbacktracking walks. Thus each independent variable enters ≤ D = 2^(R+4) contributions. For nonnegative bounded factors f_e on such variables,

    E product f_e ≤ product (E f_e^D)^(1/D).

To see this, integrate one variable at a time applying Hölder with exponent D to the at most D affected factors, padding with ones. Replacing these by their conditional D-norms adds no dependency and their Dth powers cancel the prior roots at successive integrations. This proves the inequality by iteration. Apply it to exponentials of centered negative contributions and use Hoeffding's lemma on each factor. For fewer than 13n pieces the lower-tail probability at deviation 10^−9 n is at most

    exp(−2·(10^−9 n)^2/(D · 13n · 32^2)) < 2^−120

since n ≥ 2^7870 and D=2^7772. This bound also follows by optimizing the exponential parameter in the bound exp(z² D · 13n · 32²/8).

Averaging first over the raw input and the random regions and then selecting a single pair of regions, the total failure probability in either direction, including C and the new rank-two test, is at most 4·2^−120 < 2^−108. This pair is fixed at msgs,k before any share or seed is drawn. On all good points each length is at most n−2·10^−9 n+1 ≤ q−10^−10 n. Section A proves the required record property. The simulation places no restriction on the algorithm, depth, memory, ordering or fan-out of the original distinguishing circuit.
