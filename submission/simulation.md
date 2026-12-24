# The timed simulation lemma

Use the notation of proof.md. In particular n = q+ℓ₀, n ≥ 2^6996, ℓ₀ < 2^−150 q, and there are K = 2^32 intervals. Fix msgs and k. The circuit is now a Boolean function of the n raw bits (σ₀,t), computed by fewer than 5.289002 q gates. Each raw bit is the sum over the binary field of two shares. For t we have the two independent q-bit strings of the players, and for σ₀ we use the public split (σ₀,0) after the initial announcements. Here “public” refers only to the two simulated players.

We prove the record property in Section 3 of proof.md for this circuit. We charge messages by nonnegative real lengths. For each fixed receiver share and public seed, the messages from the other player can be coded conditionally on the history so that at every choice the sum of 2^(−length) over possible symbols is at most one. No integral lengths are needed. At any fixed stopping position, transcripts of directional length at most l have cardinality at most 2^l, by multiplying the conditional weights along the tree of histories. The receiver's own messages are determined by its share, the seed and the earlier history. All schedules below are fixed independently of the raw bits. Codes are used for counting only. Actual messages have a fixed alphabet of at most four symbols.

## A. Time intervals and two easy cases

Suppose that initial announcements depend only on separate shares of t. Suppose the later schedule consists of at most 200n operations, each using at most 16 old bits, including private input bits or earlier register values. Public seed bits and the public history can be used freely. Divide the schedule into K intervals with at most ceil(200n/K) operations each, allowing empty intervals. The replay list of Section 3 consists of the sender's old local bits entering the interval, listed by slot. The positions are fixed. Within the interval, the replay computes any new local bits as they are used and has access to incoming transmissions. The first list depends only on the initial share and announcements since the later computation has not begun. Every list has length below 0.0000008 n. Thus it suffices for each player's total length including initial announcements and output to be at most q−0.000001 n outside an exceptional set of probability 2^−108. The bound applies to prefixes as well. We always make the output public by adding at most one bit per player.

**A small set with few subfunctions.** Suppose some set J of at most n/4 raw bits gives at most 2^(|J|−0.000001 n) different subfunctions by fixing it. Initially assign J to player A and the remaining bits to B by announcing each non-owner's shares of t in these coordinates. Use B as the designated sender in odd intervals. In interval 1, A alone announces the index of the subfunction on fixing J, serialized as a fixed-width binary string. We count the number of distinct indices directly. In the final even interval B alone announces the output by applying it. These two local computations can be arbitrarily large as the designated sender does nothing in each. All replay lists are empty. With B fixed there are at most 2^(n−|J|)·2^(|J|−0.000001 n) records of A before the output. With A fixed there are at most 2^|J| records of B before that output since the subfunction index is determined by A and the initial announcements. This suffices since n−q is negligible compared with the slack. More formally ℓ₀ < 2^−150 q throughout.

**Normal form and graph.** At fixed msgs,k remove nonessential gates by absorbing one-input functions at their uses, eliminate unused gates, and retain a possible free complement on the output. If the output depends on at most one input use the small-set case on unused inputs. Otherwise all remaining gates depend on both arguments and read distinct nodes. Pad to between 5.289002 n and 5.289002 n+2 gates by pairs of successive XORs with a raw bit. Each such pair preserves the output and each gate reads different nodes. Use a topological gate order and apply the graph reduction lemma in construction.md with s₀ = ceil(0.000001 n). Its first alternative is the small-set case. Otherwise the graph is reduced with S ≤ 5.289004 n gates. At most s₀ appended gates may now be inessential. These are affine projections. Throughout the simulation a gate can absorb a complement of either argument or of its output.

Use the expanded graph with binary forks, root and cubic kernel from construction.md. Let n₀ be the number of unread inputs. The kernel has 2(S−n+n₀+1) vertices and 3(S−n+n₀+1) edges, including the artificial root loop. Each other edge represents a piece with at most two inner vertices. Inner gates have a single-use raw input each. An inner fork has one raw input serving just the two outgoing branches. The possible paths are exactly those listed in the graph reduction lemma. We shall give each player both a direction-dependent count and a schedule on this graph.

## B. Linear forms and the forest of nonlinear gates

Every gate is affine or computes a product yz plus a constant, where y,z are its two incoming bits with possible complements. Call the latter an AND. Fix a topological order. Expand affine operations until each AND argument is a constant plus a linear form of the n raw inputs plus a sum of earlier AND values. Let F be the dimension of the span of the linear forms of all AND arguments. If F ≤ 0.99999 n, both players initially announce the values on their shares of t of a basis of the forms restricted to t and also the linear part of the output. Once σ₀ is public these values determine all the ANDs and the output. There are at most F+1 announcement bits per player and no further private data in any interval. So assume F > 0.99999 n. Since all linear forms vanish on the unread coordinates, F ≤ n−n₀. Hence n₀ < 0.00001 n and the kernel has fewer than 13n pieces.

Direct wires between AND gates form a binary forest because an AND in the expanded graph has only one outgoing edge. Cut it into trees by repeatedly detaching a minimal remaining rooted subtree with at least ceil(sqrt(n)) gates, keeping every subtree of that size that is already a component as a finished tree. Fewer than 6 sqrt(n) edges need to be deleted and every resulting tree has at most 2 ceil(sqrt(n)) gates. Its last gate is called the top. Each other AND is a child of its successor. An argument is external if it is not from a child, including an argument on a detached wire. Let W₀ be the number of external arguments.

If W₀ ≤ 2·0.99999 n, distribute the trees between two owners greedily assigning each to the lighter side by number of external arguments. A tree has at most 2 ceil(sqrt(n))+1 external arguments. Each side gets at most W₀/2 + 2 ceil(sqrt(n)) of them. Evaluate affine gates and forks on the shares separately, putting each constant on one side. For an external argument of an AND each non-owner sends its share to the owner. Internal arguments are already available to the owner. The owner computes the AND and takes its output as its own share, with the opposite share zero. Send both output shares at the end. This is within the budget of A above, with no exceptions. Indeed there are fewer than 6n gates and 6n forks and at most two one-bit sends per gate, and each local evaluation uses just the two argument shares and any received bits. Assume from now on W₀ > 2·0.99999 n.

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
| 1 | 0 | (1.35755, .61596) | (1.30, .70) |
| 2 | 0 | (1.35755, .61596) | (1.30237, .69763) |

Put Y_y=k₀ for an external argument. For a child argument use the child's weight evaluated at its own product, reversing the entries if needed to account for a complement. Define Z_z in the same way. A transformed rank-one z is external whenever it was changed.

* Rank zero has joint weight Y_y Z_z /(4 w(yz)). The first edge uses its marginal (the sum over z) and the second uses the ratio of the joint to that marginal. Order the arguments so a special input is first if present. There cannot be two special inputs at a rank-zero gate.
* Rank one uses 1/2 on y and k₀ λ₀ Z_z /(2 w(z/2)) on z. Use this order if z was transformed. Otherwise the two weights can be used in either order.
* Rank two uses 1/2 on both.

At a top whose successor is no AND the outgoing weight is w(π)/2, with one modification. For an inner AND that is such a top use w(π̄)/2. This last factor will be used only inside a joint code in E, where its normalization is proved. To define this exception we can fix the pieces in D ahead of time. Where the rank-one rule allows either order, make the choices in E, likewise at rank zero subject to the special-input rule.

There is at most one assignment per wire. The 62 oriented cases in weights.py cover both orders and all complements. They check the subprobability bounds for the incoming wires and ordinary outgoing top codes, and at rank two that (k₀ λ₀)^2 ≤ w(1/4). The rank-one square root is bounded by dyadic rationals on both sides. Each individual weight is in [1/16,1]. The two incoming savings total at least log(λ₀^rank Y_y Z_z / w(π̄)). An ordinary outgoing top code supplies credit log w(π). A child supplies the same credit via the argument of its parent. At a detached top the missing credit is at most one bit. At the modified inner tops the denominator cancels exactly.

Let T count the trees after detachment. Each tree with j ANDs has j+1 external arguments and j−1 child links. Thus there are W₀−T ANDs and W₀−2T child links. Summing gives savings at least

    W₀ log k₀ + F log λ₀ − 6 sqrt(n) + Σ (π−π̄) log(w₁/w₀),

where the modified inner tops are omitted in the sum. This omission is deterministic. They have a fresh single-use argument and are never effective-rank exceptions. The terms at ordinary gates are bounded martingale differences with range at most two by the filtration of linear forms. Put zero in this martingale at omitted gates and at effective-rank exceptions. The sum for exceptional gates separately consists of independent centered variables with range at most two by disjointness. Both sums have fewer than 6n terms. Hoeffding's inequality, in its conditional form for the martingale, bounds each probability of falling below −.00001 n by exp(−10^−10 n/12). Their union has probability below 2^−120. No independence between sums is used.

Since log(k₀² λ₀)>.1279 and log k₀>.0499 by weights.py, outside this exception the total is at least

    (.99999·.1279 − .00002)n − 6 sqrt(n) + .0499 w n,

using the scalar w=(W₀−2n)₊/n here and below. This probability refers to uniform independent (σ₀,t) at fixed msgs,k. Each weight depends on the true wire values alone, independently of their decomposition into shares.

## D. Which vertices must have a single owner

On a directed piece write u for its upstream kernel endpoint and v for its downstream endpoint. With an inner fork write u for the endpoint on the branch without an inner gate. If neither branch has such a gate we can choose either orientation. Loops have both endpoints equal.

We call a wire coded if it is assigned one of the non-default code rules in C. A direct edge can of course have only one code. If a wire entering an AND has an input in its linear part not present at any earlier AND or the other argument, the wire has the default probability. Indeed it is fresh at positive rank and can be taken as y, with the other argument already known modulo earlier forms in the rank-one case. The effective-rank exception also gives the default. In particular a single-use raw input to an inner AND is uncoded. All the input stems into inner forks and affine gates are uncoded as well.

We first reserve a small number of pieces on which no savings will be needed. Discard the codes of every piece containing an inner projection or any detached wire. There are at most s₀+6 sqrt(n) such pieces. Consider pieces with two essential inner gates, the second nonlinear. The two single-use inputs together induce at most three functions on the upstream bit. Indeed fixing the second input one way makes the result constant, and the other way gives at most two functions. Different such pairs use disjoint inputs. If there are at least ceil(0.00001 n) such pieces, take exactly this many pairs as J. The number of subfunctions is at most three to that power, because each induced one-bit function can be substituted into the circuit. Since 3^5 < 2^8, this is the small-set case of A. Otherwise discard the codes on those pieces too. The number b_d of discarded pieces is at most .000012 n. At most three path wires per such piece have lost their savings, each losing at most one. No code on an input stem is lost. Write t_e for the sum of 1−l on retained wires of a piece e, and take zero for the artificial root loop. On the good inputs of C,

    Σ t_e ≥ .1278 n + .0499 w n.

Call the remaining pieces containing an inner AND nonlinear pieces. There are J of them. Such an AND comes first along the path and is the only inner AND of its piece. It may be followed by one essential affine gate on a directed path. Let O consist of all kernel ANDs, the root and both endpoints of all nonlinear and discarded pieces. Put all other gates in X and all remaining forks in C. Letters X and C here denote vertex sets. For each nonlinear piece let l_e be the number of endpoint incidences which are neither AND nor root, counting multiplicity.

For disjoint vertex types A and B let e_AB count the edges between them. For A=B count internal edges once each. Loops count as single edges with two incidences. Then

    |O| ≤ W₀−T−J + Σ l_e + 2 b_d + 1,
    e_OO ≥ W₀−2T − Σ(2−l_e) − 3 b_d + J.

The sums here are over nonlinear pieces. Indeed the J inner ANDs need no kernel vertices. Direct links between kernel ANDs give distinct OO edges. A link touching an inner AND must be one of the path wires of its piece. For a nonlinear piece it must abut an AND endpoint, so there are at most 2−l_e such links. For a discarded piece there are at most three. Each nonlinear piece itself gives one further OO edge distinct from the direct ones. Put

    δ=e_OO−[W₀−2T−Σ(2−l_e)−3b_d+J] ≥ 0.

The degree sum in O now gives

    |X|+|C|−|∂O| = 2(S−n+n₀+1)−4|O|+2e_OO
                 ≥ 2(S−n−W₀) + Σ(2−2l_e) − 14 b_d − 4 + 2δ.

**Eligible gates.** Call an input incidence of a kernel AND v usable when its opposite endpoint belongs to X. Also count it as usable when the opposite endpoint belongs to C, the piece has no inner gate and the other input of v is not special as defined in C. Let d*(v) count these usable inputs, and m be their sum over all kernel ANDs. At each gate with d*(v)>0 choose one usable input. Prefer one from X and call the gate type X in that case. Otherwise call it type C. For type C at rank one choose an input with a new linear form if possible. This is always possible at rank one with d*(v)=2. All remaining ties are deterministic. The gates making a choice are called eligible. Write x for the chosen input, z for the other one and r for the result, absorbing input complements. The chosen piece can have an inner fork. It cannot be nonlinear or discarded since its opposite endpoint is outside O, so x is never a special input.

Let I count all inner gates and Z₀ count nondiscarded pieces with at least one inner gate but only affine inner gates. The signed kernel count, +1 for gates and the root, −1 for forks, is 2(n−n₀−I). Indeed there are S−I kernel gates and S−n+n₀+1−(n−n₀−I) kernel forks, since each read input enters one inner vertex. We will use

    m ≥ W₀−3δ−Σ(1+1{l_e>0})−6b_d−Z₀.

Every usable incidence gives one external argument. We count the remaining external arguments, including those at gates with just one usable input. At a kernel AND an argument from X is always usable. On an edge to C a failure is possible if the piece has an inner affine gate, accounting for at most Z₀ arguments since C is a fork. It is also possible when the other input is special. Charge such a failure to the piece with the inner AND reading that special raw bit. This costs at most one per retained nonlinear piece and at most two per discarded piece.

On a nonlinear piece put a_e=2−l_e and let f_e count the undetached forest links on the piece touching its inner AND. Then f_e≤a_e. Let L_d count forest links touching inner ANDs on discarded pieces. If B₀ counts forest links directly joining kernel ANDs then W₀−2T=B₀+Σ f_e+L_d. The number R₀ of OO edges besides the B₀ links and J retained nonlinear pieces satisfies

    δ = R₀ + Σ(a_e−f_e) + (3b_d−L_d).

The R₀ edges cover at most 2R₀ uncovered kernel arguments. The B₀ links are internal to trees. The discarded pieces additionally have at most four inner arguments each, which together with the two special exceptions gives at most 6b_d.

On a retained nonlinear piece let u_e count the incidences entering kernel ANDs. This accounts for at most 2+u_e−f_e external arguments before any special exception, using the two inputs of the inner AND. If f_e<a_e we get at most 3+(a_e−f_e) including the special exception, hence at most 1+3(a_e−f_e). If f_e=a_e no such exception can occur, because the unmodified raw branch at an inner fork cannot give a forest link to the inner AND. The count is then at most two. When also l_e=0 there have to be two links to this inner AND, hence one upstream kernel AND contributes an output and u_e≤1. This gives at most one uncovered argument in that case. Summing proves the bound including pieces with a root endpoint.

## E. Routing with two regions

Use the regions in stars.md with its constants P₀, P, ν, s₊, s₋, g, Δ, j, α, h and H. For W₀>4.4n use its zero-move variant. In the moving case F below fixes the neutral rate and beneficiary. Each player has a region. At ordinary vertices this means a single membership flag for that player. At an eligible AND there are three flags X', Z and R for the x, z and r incidences, respectively. These flags concern ownership and are distinct from the values on their wires. At each incidence in O ownership is exclusive except at X'. For a type X gate either player's flags satisfy X'≥Z,R. At type C they satisfy X'≤Z,R. Elsewhere either, both or neither may be members. In every piece calculation use the endpoint flags for its particular incidences. For instance, p_u is the marginal membership of the charged player at u on that piece.

For that player put one credit on every raw input share it keeps, including formal shares of the seed, and on every unread coordinate. Deduct its charges on later messages up to the final output announcement. Write H* for this net credit. Initial announcements send each player's share on the t coordinates it does not keep. Thus total transmitted length including output is at most n−H*+1.

Here is the share convention. At an exclusively owned vertex, the owner has the actual bit and the other share is set to zero. At a vertex in both regions, the players use additive shares. At a vertex in neither region, both know the actual value and may use its public split (value,0). At affine gates apply the map separately to shares with its constant on just one side. At forks copy the shares. For a wire leaving a player's region that player sends its share. The receiver knows the other share and can reconstruct the true value. This gives precisely the available inputs required in all four membership cases at the receiving vertex, using the indicated resplitting if the value is known to both. A player whose region contains neither endpoint need not know the other player's share. In particular a coded wire can use a probability on the actual bit, since for the fixed receiver's data and prior history its received share determines that bit injectively. The assignments to a raw input below prescribe the same membership convention, with every unkept share revealed in the initial announcements. Kernel ANDs outside the eligible set are exclusively owned and evaluated there. A complemented share is obtained by flipping the designated share, or by flipping the actual bit when its owner has reconstructed it.

**Type X ANDs.** Here x,z refer to the input bits with complements absorbed, so the gate computes xz up to an output complement. Arrange the incoming codes so z can always be delivered first. At rank zero take z first since x cannot be special. At rank one if z is fresh take it as the first fresh argument, changing x if needed. If z is old it has a weight independent of x. Rank two uses fair weights. Deliver z to the Z owner. If X' is exclusive then Z and R have that same owner and we can deliver x there and compute the gate. If X' is shared, neither player exits on the x incidence, so computing the two local shares of x needs no conditional code on this incidence. In fact the inner vertices on such a piece, if any, are all assigned to both by the union rule below, except that a raw fork with no inner gate takes the marks of the opposite endpoint. In that fork case its shares also require no final transmission to the shared incidence.

If X' is shared and Z=R, the player outside R sends its x share at unit length to the common owner. If Z and R have different owners, X' must be shared. The Z owner sends one of three symbols to the R owner, giving z and only in case z=1 the Z owner's x share. This tells the recipient the unary function of its own x share giving the AND output. The uniform three-symbol code has length log 3≤1.585 since 3^200<2^317. The R owner now holds the result and takes the other share to be zero. Thus in both directions the extra cost at this gate is bounded by

    X'−R + .585 Z(1−R).

Indeed it is zero if X' is exclusive, one for the extra sender in the equal-owner case, and 1.585 for the sender in the unequal-owner case. We charge this polynomial in the flags separately from the pieces below.

**Type C ANDs.** Here arrange to deliver x first. This is possible at rank zero since z was chosen to be nonspecial. At rank one if x is fresh, take it as the first fresh argument and transform z if necessary. Otherwise x is the old argument with its own weight independent of z. At rank two the fair weights suffice. An X' membership must agree with the Z and R owner if it exists, and both players know x when neither has membership. Thus the Z owner always has x when needed to decode z. If Z and R have different owners then X' is empty and both know x. The Z owner sends z at unit length only if x=1. If x=0 both players know that this slot is empty and the R owner can evaluate the constant output. The receiver's data and prior history already determine this decision. This preserves both the conditional codes and fixed schedule. The extra cost is x Z(1−R).

The original weights p₀,p₁ on the chosen x wire sum to at most one. This is an external argument since the other endpoint is a fork. By the external first-marginal and old-argument checks or the default at rank two, p₁≤.598 and p₀,p₁≥.401. When d*(v)=2 we have p₁≤.57735. Indeed, at rank one we chose a new linear form, so its weights are fair as at rank two. At rank zero the first marginal on an external argument satisfies the sharper bound by weights.py. Set θ_v=.585 when d*(v)=2 and .61 when d*(v)=1. For t=h/P≤.09 use for transmission of that input the new weights

    p'ᵢ = pᵢ 2^{t(i−θ_v)},    i=0,1.

The sum is convex in t. At zero it is at most one. For d*(v)=1 use 1+.598(2^.1−1)≤2^.061 at .1. For d*(v)=2 use 1+.57735(2^.09−1)≤2^.05265 at .09. Both comparisons are verified by powers in weights.py. Thus this is a valid code, independent of z. Lengths remain below four. Keep the original accounting of Section C including its martingale bound. On these chosen pieces only, the new code will contribute the separate correction h(x−θ_v) in expectation, added in stars.md. At zero move rates there is no change.

Write k for the number of inner gates, f for the indicator of an inner fork and ι=2f−1. Each piece has d=k+f raw inputs. On a chosen type C piece subtract its h(x−θ_v) correction from the contribution for now and count it in stars.md instead. We will obtain on every good raw input a remaining expected contribution to H* of at least

    (ι p_u + p_v − c_e)/2 + k r_e + P(t_e + b_e) − E_e + (7Δ+α) [essential affine inner gates only, k≥1].

Here r_e equals p_u for discarded pieces, p_v for nonlinear pieces and ρ otherwise. The last bonus applies only to nondiscarded pieces. Use b_e=0 except on nonlinear pieces where we take the following bonuses.

| l_e | k=1 | k=2 |
|---:|---:|---:|
| 0 | 0 | .150 |
| 1 | .115 | .165 |
| 2 | .248 | .248 |

Expectations in this formula are over the regions, at fixed raw bits. The simulation choices are independent of raw inputs and use their values only when performing the prescribed operations.

**1. No inner gate.** For an inner fork, at most one path wire is coded. If both ends are ANDs, the earlier reads a fresh input unique at that step, since its only other use is at the later gate. If only one is an AND, the other wire is uncoded. Orient the path toward v on the coded wire, breaking ties arbitrarily. Give the inner fork and its input the same memberships as u. On both this path and a direct wire the only transmission from the specified player is at an exit from u to v. Use length one if uncoded. If coded then at least one endpoint belongs to O. Use L_e=min(P,P_uv) and length

    1 − (1−l) L_e/P_uv,

where l is the assigned length in C. Since P_uv≥L_e>0 this is nonnegative and gives a valid code by Hölder's inequality interpolating between the fair binary code and the code of C. The expected input credit is f p_u and the expected cost is at most P_uv−L_e t_e. When L_e<P we have an unchosen edge from X or C to O, and P−L_e≤q_w h/4 by stars.md. Its coded argument at an AND is external, with weight at most .640, or the credited wire is a top output with weight at most 1.30237/2. Thus t_e≤log(1.30237)<.4, and (P−L_e)t_e≤E_e. This proves the formula. At a chosen type C piece L_e=P and the fork endpoint has no code of its own. Use the direction toward the AND, placing any inner fork and its raw input with the C endpoint. Use the new weights above even when the original weight was the default. Interpolation with the fair code remains valid. Hence the same bound on cost holds with the further subtraction h(x−θ_v), since the saving changes by t(x−θ_v) and the coefficient of the saving is P.

**2. Essential affine inner gates only.** Give every inner vertex and input of the piece the union of the memberships at u and v. Use unit lengths. Each player gets d credits when present at one or both ends. It pays nothing unless present at exactly one end. In that case it pays one at most, and on a directed path pays zero when present only at v. Thus the expected contribution is at least

    (ι p_u + p_v)/2 + k(p_u+p_v)/2.

Indeed in the mixed cases the right side before averaging is (k±1)/2 on a directed path and (k+1)/2 on a fork path. For directed paths only a top AND output entering the first affine gate can be coded. The final wire has a fresh single-use coordinate. For a fork the final wire also has that fresh input if u is an AND. If u is affine the single-use coordinate still appears nowhere else before v. The raw fork bit z entering u, if u is an AND, is fresh there. Any other occurrence in the earlier linear forms or the other argument must pass through the inner affine gate with its own single-use input x, hence occurs as z+x. Thus no fork-path wire is coded in this case. We have t_e≤log(1.30237)<.4 by fifth powers. By c_e/2≥P, p_v,p_u≥ρ−3(j+H) and 6(j+H)+7Δ+α<.6P this proves the claimed contribution.

**3. Endpoints with exclusive ownership.** Every remaining piece has both endpoints in O. Neither endpoint incidence can be X', since its opposite endpoint belongs to O. Exactly one player owns each endpoint incidence. Their marginals may differ. Write Q_uv for the actual probability that u is owned by the specified player and v by the other. Thus Q_uv−Q_vu=p_u−p_v and Q_uv≤P_uv as in stars.md. If the owners agree, assign all d inputs to that owner and do everything there. On a discarded piece with different owners give all d inputs to the owner of u and transmit just the final bit at unit length to v. Its expected contribution is at least

    (k+f)p_u−Q_uv ≥ (k+f)p_u−P_uv = (ι p_u+p_v−c_e)/2 + k p_u.

Now consider a nonlinear piece with different owners. On a fork path put the fork input with u. Let x be the single-use raw input of the inner AND. Let z be the bit entering the inner AND along the path, available at u's side. Keep the two shares x_A,x_B of x private, writing A for the side of u and B for the side of v in this paragraph. If there is a subsequent affine inner gate put it and its single-use input with B. Its last wire into v is uncoded by freshness.

A sends B a symbol giving z and, only when z makes the gate depend on x, the bit x_A. This is a three-symbol alphabet. It represents the unary function that maps x_B to the gate output r₁, which B can now evaluate. Charge the symbol using a probability p(z)·p'(r₁). Here p' is the probability on the outgoing wire of the inner AND. Normally p is the probability on the wire bringing z into that AND. There is one additional possibility on a fork path, detailed next. For every fixed B share and prior history the symbols inject into pairs (z,r₁). In the nonconstant branch the two values of x_A produce opposite outputs, and in the constant branch there is only one symbol. We verify the joint subprobability bound below, including the modified top case. The charge is a function of the raw bits alone, even though the symbol can depend on the split.

On a fork path the wire bringing z into u may itself be coded. If u is affine this cannot happen. If u is an AND, the earlier of u and the inner AND has the raw fork input fresh, so at most one of these two wires is coded. If it is the wire into u, use its probability for p instead. It is available without knowing u's other argument. Indeed the inner AND has already appeared in the rank order, so z is in the earlier span at u. At rank one z is the unchanged, old argument and its code does not depend on the fresh one. At rank zero it is first by the special-input ordering. If u has two special inputs its effective rank is two. This is the reason for the effective-rank convention.

Here is a precise way to schedule the messages. Initial allocations restore every single-owner input and form all needed shares. Then evaluate the kernel in a topological order inherited from the expanded graph. Perform the computation in each piece as its endpoint needs the result. For a piece with an inner fork, the raw value or its required shares at the fork are ready from the start, so the branch into u can be used earlier or later. If the other branch uses that input jointly in a symbol, its sender already has the input. At a type X AND use z then x. At a type C AND use x then z. Perform the extra transmission last. At a receiving AND deliver the first argument before the second in its code order. A local argument needs no communication. The only conditional rules are at a second incoming wire, or the change of variable at rank one. When using such a rule the first argument is available to the receiver. At type X the only possible conditional rule is on x, and its receiver has z. At type C it is on z, and its owner has x. In case 3, if the inner AND is followed by an affine gate then p' is a modified top factor. Otherwise the result r₁ is the argument delivered to v. The incoming probability p at the inner AND is independent of x since x is fresh on its separate single-use wire. In particular no conditional probability at an undelivered later gate is needed. When one of a pair of codes is discarded the underlying wire is still locally available or delivered as before. This also justifies the code order if the fixed receiver's other inputs have crossed in the opposite direction at previous operations.

**Ternary lengths.** For the inner AND let z=0 be the constant branch, accounting for any input complement. Its rank is one or two since x is fresh and single-use. In the following estimates complements are allowed on either wire. All the numerical inequalities are checked in weights.py.

If the inner AND is a top, it cannot feed another AND directly since detached wires have been discarded. The factor p' is the modified w(π̄)/2. At rank one z is old. The conditional mean is z/2 and the substituted fork code cannot occur, since then the inner AND would have read the fresh fork input before u and had rank two. Consequently the product weight on each symbol with value z is exactly k₀λ₀Z_z/4. The sum over the three symbols is k₀λ₀(Z₀+2Z₁)/4, at most .880, or .820 for an external input. At rank two p'=w(1/4)/2≤.5571. Here p=1/2 except for a possible substituted external marginal at rank zero or unchanged rank-one argument, whose entries are between .401 and .598 and sum to at most one. Thus the weight sum is at most .5571·(2−.401)≤.891, or .5571·1.5≤.836 without substitution. In all top cases the maximum individual product is at most .360.

If the inner AND is a child, its successor is v and k=1. When it has its own child, the inner rank is one, p≤.721, and the inner weight pair is (1.19059,.82946), for which p'≤.682. Otherwise .401≤p≤.598 including any substituted external marginal or old argument. The inner weight pair in this case is (1.35755,.61596), for which p'≤.766. The maxima on p' apply even for a conditional probability in the fixed history at v. An argument from a child has zero linear part, so it cannot be changed by the rank-one transformation. In the constant branch the product omits one output. In the other branch the two p' weights sum to at most one. Since p≥.25 in both cases, the sum over symbols is at most 1−.25(1−.766)<.942, and the maximum product is below .492. Without a child of its own these bounds improve to .907 and .459.

Thus k=2 always uses the top bounds. If l_e=2 both endpoints are neither AND nor root. The inner AND is then a top with external z and no substitution. It has sum at most .836. If l_e=1 and the inner AND is a child, u cannot be an AND, so the improved child bounds apply. In summary for each entry of the bonus table, multiplying the weights by 2^b_e preserves total mass at most one and each boosted product is at most 1/2. In checking this, the top bounds .891 and .360 are also below the relevant k=1 child bounds for l_e=0,1. The verification uses integer powers and upper endpoints for all real quantities.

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

Stars.md bounds the changes to the signed endpoint and cut terms, including extra AND costs and the h(x−θ_v) corrections at type C. To those gains we add the code and affine savings of E as well as the remaining Σ k(r_e−ρ) from inner gates.

**Choice of neutral rate.** Suppose W₀≤4.4n. Put D₀=T−(W₀−2n) and D₁=|X|−|C|. Then |D₀|≤2.4n since 0≤T≤W₀/2 and W₀>1.99998n. Let e_GG be the number of edges joining two gates of the kernel, excluding the root. The difference between numbers of gates and forks is 2(n−n₀−I)−1. Subtract their degree sums. All gate-fork edges cancel and the root contributes just one non-loop edge. Hence e_GG≥3(n−n₀−I)−2.

If the discarded pieces have J_d inner ANDs, then W₀−T−J−J_d ANDs are in the kernel. Starting from Σ d_v=2(n−n₀−I), omit these ANDs, the root, and the remaining members of O. There are at most Σ l_e+2b_d of the latter. Thus

    |D₁−D₀| ≤ 2n₀+1+6b_d+4Z₀+Σ(2k−1+l_e).

Here and below sums in the error estimate are over nonlinear pieces. Indeed 2I−J−J_d contributes at most 4 per discarded piece, at most 4 per affine piece and exactly 2k−1 per nonlinear piece. This proves the inequality even with adjacent locked pieces.

Make the beneficiary the sign of D₁, breaking ties toward the positive region. Write ε=1 or −1 for the region being charged. For the beneficiary only, consider

    L(a) = a e_GG + Σ k(r_e−ρ),      0≤a≤H.

Here a is the neutral rate. Every endpoint used by r_e in a nonlinear or discarded piece is in O on an exclusive incidence. As proved in stars.md its marginal equals ρ at a=0 and is at least ρ for the beneficiary throughout. The marginals depend continuously on a, since each indicator uses finitely many comparisons with atomless uniform variables and the marks and other rules are fixed. Thus L(0)=0 and L(H)≥H e_GG. Choose a deterministic a with L(a)=min(Δ|D₁|, H e_GG) by continuity. The other player receives exactly −L(a) from the same terms by exclusivity.

This offsets −εΔD₁ in stars.md up to (Δ|D₁|−H e_GG)₊. To bound the shortfall, first use

    n ≤ e_GG/3 + I + n₀ + 2/3.

For D₀≥0 use D₀≤2n−W₀/2≤1.00001n≤1.2n. For D₀<0 we also count direct links between kernel ANDs. At most 2J+3b_d of the W₀−2T links touch inner gates, by D. Every other link is a distinct gate-gate edge. Hence

    −D₀ = (W₀−2T)/2 + W₀/2 − 2n
        ≤ e_GG/2 + J + 1.5b_d + .2n.

Use J≤I. Substituting the bound on n in both cases yields

    |D₀| ≤ .57 e_GG + 1.2(I+n₀) + 1.5b_d + 2,

since 1/2+1/15<.57. Thus by the difference estimate

    (Δ|D₁|−H e_GG)₊
    ≤ Δ(|D₁−D₀| + 1.2(n₀+I)+1.5b_d+2)
    ≤ Δ(5n₀+6+11b_d+7Z₀+Σ(3.2k−1+l_e)).

Here H=.57Δ. The second inequality uses at most two inner gates per discarded or affine piece.

**Sum.** Substitute the two lower bounds of D into the gain in stars.md. The terms Σ E_e cancel. Since g≥3α, gδ covers the loss of 3αδ in the eligible count. Each affine piece counted in Z₀ contributes 7Δ+α, sufficient for its error and its loss α. For a retained nonlinear piece the exact check in protocol/count.py gives

    g(1−l_e) + P b_e ≥ α(1+1{l_e>0}) + Δ(3.2k−1+l_e).

The remaining terms give

    E H* ≥ n₀ + ρ(n−n₀) − 3P₀(S−n+n₀+1)
          + g(S−n−W₀−7b_d−2) + α(W₀−6b_d)
          + P [.1278 n + .0499 w n]
          − Δ(5n₀+6+11b_d) > .000029 n.

Since g≥α, use W₀≤2n+wn in these last terms. Now .0499P+α≥g covers the w term. Use 1−ρ−3P₀>5Δ, ρ≥.4999995, b_d≤.000012 n, S≤5.289004 n in the cost and S≥5.289002 n in the gain. The checker gives over .000030 n before the additive costs 3P₀+2g+6Δ.

For W₀>4.4n make no moves. Use the original marginals with ν unchanged and P=P₀. Drop the nonnegative bonuses. This gives the plain case in protocol/count.py, again allowing for the additive constant,

    E H* ≥ n₀ + ρ(n−n₀) − 3P₀(S−n+n₀+1) + P(.1278+2.4·.0499)n > .000029 n.

For concentration, fix the raw input and shares. Group the extra cost at each eligible AND with its selected x piece. Each such piece has at most one eligible end since the other lies in X or C. Every contribution has range length below 32, since it has at most two input credits, at most eight bits of piece charges and at most 1.585 extra. The grouping introduces only flags at an endpoint of the same piece. A vertex uniform influences only pieces incident to a vertex within distance R=6934. The cubic ball contains at most 3·2^R−2 vertices by counting nonbacktracking walks. Thus each independent variable enters ≤ D = 2^(R+4) contributions. For nonnegative bounded factors f_e on such variables,

    E product f_e ≤ product (E f_e^D)^(1/D).

To see this, integrate one variable at a time applying Hölder with exponent D to the at most D affected factors, padding with ones. Replacing these by their conditional D-norms adds no dependency and their Dth powers cancel the prior roots at successive integrations. This proves the inequality by iteration. Apply it to exponentials of centered negative contributions and use Hoeffding's lemma on each factor. For fewer than 13n pieces the lower-tail probability at deviation 0.00001 n is at most

    exp(−2·(0.00001 n)^2/(D · 13n · 32^2)) < 2^−120

since n ≥ 2^6996 and D=2^6938. This bound also follows by optimizing the exponential parameter in the bound exp(z² D · 13n · 32²/8).

Averaging first over the raw input and the random regions and then selecting a single pair of regions, the total failure probability in either direction, including C, is at most 3·2^−120 < 2^−108. This pair is fixed at msgs,k before any share or seed is drawn. On all good points each length is at most n−0.000019 n+1 ≤ q−0.000001 n. Section A proves the required record property. The simulation places no restriction on the algorithm, depth, memory, ordering or fan-out of the original distinguishing circuit.
