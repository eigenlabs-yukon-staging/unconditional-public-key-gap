# The timed simulation lemma

Use the notation of proof.md. In particular n = q+ℓ₀, n ≥ 2^732, ℓ₀ < 2^−150 q, and there are K = 2^32 intervals. Fix msgs and k. The circuit is now a Boolean function of the n raw bits (σ₀,t), computed by fewer than 5.2411146 q gates. Each raw bit is the sum over the binary field of two shares. For t we have the two independent q-bit strings of the players, and for σ₀ we use the public split (σ₀,0) after the initial announcements. Here “public” refers only to the two simulated players.

We prove the record property in Section 3 of proof.md for this circuit. We charge messages by nonnegative real lengths. For each fixed receiver share and public seed, the messages from the other player can be coded conditionally on the history so that at every choice the sum of 2^(−length) over possible symbols is at most one. No integral lengths are needed. At any fixed stopping position, transcripts of directional length at most l have cardinality at most 2^l, by multiplying the conditional weights along the tree of histories. The receiver's own messages are determined by its share, the seed and the earlier history. All schedules below are fixed independently of the raw bits. Codes are used for counting only. Actual messages have a fixed alphabet of at most four symbols.

## A. Time intervals and two easy cases

Suppose that initial announcements depend only on separate shares of t. Suppose the later schedule consists of at most 200n operations, each using at most 16 old bits, including private input bits or earlier register values. Public seed bits and the public history can be used freely. Divide the schedule into K intervals with at most ceil(200n/K) operations each, allowing empty intervals. The replay list of Section 3 consists of the sender's old local bits entering the interval, listed by slot. The positions are fixed. Within the interval, the replay computes any new local bits as they are used and has access to incoming transmissions. The first list depends only on the initial share and announcements since the later computation has not begun. Every list has length below 0.0000008 n. Thus it suffices for each player's total length including initial announcements and output to be at most q−0.000002 n outside an exceptional set of probability 2^−108. The bound applies to prefixes as well. Including the replay list this leaves a margin larger than 0.00000085 n. The separate small-set case below has empty replay lists and its own direct count. We always make the output public by adding at most one bit per player.

**A small set with few subfunctions.** Suppose some set J of at most n/4 raw bits gives at most 2^(|J|−0.000001 n) different subfunctions by fixing it. Initially assign J to player A and the remaining bits to B by announcing each non-owner's shares of t in these coordinates. Use B as the designated sender in odd intervals. In interval 1, A alone announces the index of the subfunction on fixing J, serialized as a fixed-width binary string. We count the number of distinct indices directly. In the final even interval B alone announces the output by applying it. These two local computations can be arbitrarily large as the designated sender does nothing in each. All replay lists are empty. With B fixed there are at most 2^(n−|J|)·2^(|J|−0.000001 n) records of A before the output. With A fixed there are at most 2^|J| records of B before that output since the subfunction index is determined by A and the initial announcements. This suffices for the margin 0.00000085 n since there are no replay bits in this case and n−q is negligible compared with the remaining slack. More formally ℓ₀ < 2^−150 q throughout.

**Normal form and graph.** At fixed msgs,k remove nonessential gates by absorbing one-input functions at their uses, eliminate unused gates, and retain a possible free complement on the output. If the output depends on at most one input use the small-set case on unused inputs. Otherwise all remaining gates depend on both arguments and read distinct nodes. Pad to between 5.2411146 n and 5.2411146 n+2 gates by pairs of successive XORs with a raw bit. Each such pair preserves the output and each gate reads different nodes. Use a topological gate order and apply the graph reduction lemma in construction.md with s₀ = ceil(0.000001 n). Its first alternative is the small-set case. Otherwise the graph is reduced with S ≤ 5.2411166 n gates. At most s₀ appended gates may now be inessential. These are affine projections. Throughout the simulation a gate can absorb a complement of either argument or of its output.

Use the expanded graph with binary forks, root and cubic kernel from construction.md. Let n₀ be the number of unread inputs. The kernel has 2(S−n+n₀+1) vertices and 3(S−n+n₀+1) edges, including the artificial root loop. Each other edge represents a piece with at most two inner vertices. Inner gates have a single-use raw input each. An inner fork has one raw input serving just the two outgoing branches. The possible paths are exactly those listed in the graph reduction lemma. We shall give each player both a direction-dependent count and a schedule on this graph.

## B. Linear forms and the forest of nonlinear gates

Every gate is affine or computes a product yz plus a constant, where y,z are its two incoming bits with possible complements. Call the latter an AND. Fix a topological order. Expand affine operations until each AND argument is a constant plus a linear form of the n raw inputs plus a sum of earlier AND values. Let F be the dimension of the span of the linear forms of all AND arguments. If F ≤ 0.99999 n, both players initially announce the values on their shares of t of a basis of the forms restricted to t and also the linear part of the output. Once σ₀ is public these values determine all the ANDs and the output. There are at most F+1 announcement bits per player and no further private data in any interval. So assume F > 0.99999 n. Since all linear forms vanish on the unread coordinates, F ≤ n−n₀. Hence n₀ < 0.00001 n and the kernel has fewer than 13n pieces.

Direct wires between AND gates form a binary forest because an AND in the expanded graph has only one outgoing edge. Cut it into trees by repeatedly detaching a minimal remaining rooted subtree with at least ceil(sqrt(n)) gates, keeping every subtree of that size that is already a component as a finished tree. Fewer than 6 sqrt(n) edges need to be deleted and every resulting tree has at most 2 ceil(sqrt(n)) gates. Its last gate is called the top. Each other AND is a child of its successor. An argument is external if it is not from a child, including an argument on a detached wire. Let W₀ be the number of external arguments.

If W₀ ≤ 2·0.99999 n, distribute the trees between two owners greedily assigning each to the lighter side by number of external arguments. A tree has at most 2 ceil(sqrt(n))+1 external arguments. Each side gets at most W₀/2 + 2 ceil(sqrt(n)) of them. Evaluate affine gates and forks on the shares separately, putting each constant on one side. For an external argument of an AND each non-owner sends its share to the owner. Internal arguments are already available to the owner. The owner computes the AND and takes its output as its own share, with the opposite share zero. Send both output shares at the end. This is within the budget of A above, with no exceptions. Indeed there are fewer than 6n gates and 6n forks and at most two one-bit sends per gate, and each local evaluation uses just the two argument shares and any received bits. Assume from now on W₀ > 2·0.99999 n.

## C. A code for a uniform input

We assign a subprobability to the actual bit on every directed wire of the expanded graph. A subprobability for a pair of arguments can be factored into a marginal on the first and a conditional on the second. We use length l = −log(probability), saving 1−l on that wire. The default is probability 1/2. The codes are chosen before drawing a graph coloring.

The ordinary rank of an AND is the increment, 0, 1 or 2, in the span dimension of the linear forms seen at ANDs in the chosen order. It sums to F. For rank one take y to have a new linear form. If z also has a new form, replace z by z+y+1 in the analysis. This preserves yz, and the bit on the second edge can be coded using the first. Now the form of z is in the earlier span. Arguments from children have zero linear part, so y is external in positive rank. At rank two both are external. For ordinary ranks the product π = yz has conditional mean π̄ = π, z/2 or 1/4 respectively, given the earlier forms, by independence of new linear forms of a uniform raw input.

One special choice simplifies the order in which codes can be used. Call a raw input special at a kernel AND u if its only readers are u and an inner AND on the other branch of an inner fork. If both arguments at u are special, assign **effective rank two** to u regardless of ordinary rank, with π̄ = 1/4. Both arguments here are external, distinct raw bits up to complements. The raw input pairs at these exceptional-rank vertices are disjoint since the only other reader of a special input is an inner gate. Their products are therefore independent with mean 1/4. This change does not change the span or the ordinary ranks anywhere else. Everywhere below rank means effective rank unless specified. The sum of ranks is at least F.

Use k₀ = 1.03527, λ₀ = 1.01957. These are local code constants unrelated to protocol parameters. Define w(x)=w₀^(1−x)w₁^x. Use the following pairs (w₀,w₁) according to the rank, number of children and status of an AND.

| Rank | Children | Child | Top |
|---|---:|---|---|
| 0 | 0 | (1.19059, .82946) | (1.26795, .73205) |
| 0 | 1 | (1.19059, .82946) | (1.19385, .80615) |
| 0 | 2 | (1.19059, .82946) | (1.15, .85) |
| 1 | 1 | (1.19059, .82946) | (1.25834, .74166) |
| 1 | 0 | (1.35755, .61596) | (1.30, .70) |
| 2 | 0 | (1.35755, .61596) | (1.30237, .69763) |

Put Y_y = k₀ for an external argument, otherwise the weight of the child evaluated at its own product, with reversal of the entries if needed. Define Z_z in the same way. A transformed rank-one z is always external if it was changed. Assign the following probabilities to the two incoming edges.

* Rank zero has joint weight Y_y Z_z /(4 w(yz)). The first edge uses its marginal (the sum over z) and the second uses the ratio of the joint to that marginal. Order the arguments so a special input is first if present. There cannot be two special inputs at a rank-zero gate.
* Rank one uses 1/2 on y and k₀ λ₀ Z_z /(2 w(z/2)) on z, in that order.
* Rank two uses 1/2 on both.

On an edge out of a top entering no AND put probability w(π)/2. Thus no edge receives two codes. The 62 oriented cases in weights.py include either order and both possible complements. They check the subprobability bounds, and at rank two that (k₀ λ₀)^2 ≤ w(1/4). The square root at rank one is bounded on both sides by dyadic rationals. Each single-edge probability is in [1/16,1]. Thus the two incoming savings total at least log(λ₀^rank Y_y Z_z / w(π̄)). An edge from a top into no AND saves log w(π). A child supplies this same credit to the next gate's weight. At a detached top the missing credit is at most one bit.

Summing and cancelling, the savings across the entire expanded graph are at least

    W₀ log k₀ + F log λ₀ − 6 sqrt(n) + Σ (π−π̄) log(w₁/w₀).

The terms at ordinary, unchanged gates are bounded martingale differences with conditional range at most two, using the filtration of linear forms. We may set the terms at changed gates to zero in this martingale. The sum over the special two-input vertices separately is a sum of independent centered terms of range at most two by the disjointness argument. Both sums have fewer than 6n terms. By Hoeffding's inequality (its conditional version for the martingale), each is below −0.00001 n with probability at most exp(−10^−10 n/12). No independence between the two sums is required. Since log(k₀² λ₀)>0.1279 and log(k₀)>.0499, outside probability 2^−120 total saving is at least

    (0.99999·0.1279 − 0.00002)n − 6 sqrt(n) + .0499 (W₀−2n)₊ > .12787 n + .0499 (W₀−2n)₊.

The probability here is over independent uniform (σ₀,t) at fixed msgs,k. Each code length depends on actual raw wire values, not on their decomposition between the players.

## D. Which vertices must have a single owner

On a directed piece write u for its upstream kernel endpoint and v for its downstream endpoint. With an inner fork write u for the endpoint on the branch without an inner gate. If neither branch has such a gate we can choose either orientation. Loops have both endpoints equal.

We call a wire coded if it is assigned one of the non-default code rules in C. A direct edge can of course have only one code. If a wire entering an AND has an input in its linear part not present at any earlier AND or the other argument, the wire has the default probability. Indeed it is fresh at positive rank and can be taken as y, with the other argument already known modulo earlier forms in the rank-one case. The effective-rank exception also gives the default. In particular a single-use raw input to an inner AND is uncoded. All the input stems into inner forks and affine gates are uncoded as well.

We first reserve a small number of pieces on which no savings will be needed. Discard the codes of any piece with an inner projection, at most s₀ pieces. Consider pieces with two essential inner gates, the second nonlinear. The two single-use inputs together induce at most three functions on the upstream bit. Indeed fixing the second input one way makes the result constant, and the other way gives at most two functions. Different such pairs use disjoint inputs. If there are at least ceil(0.00001 n) such pieces, take exactly this many pairs as J. The number of subfunctions is at most three to that power, because each induced one-bit function can be substituted into the circuit. Since 3^5 < 2^8, this is the small-set case of A. Otherwise discard the codes on those pieces too. The number b_d of discarded pieces is at most .000012 n. At most three path wires per such piece have lost their savings, each losing at most one. No code on an input stem is lost. Write t_e for the sum of 1−l on retained wires of a piece e, and take zero for the artificial root loop. On the good inputs of C,

    Σ t_e ≥ .1278 n + .0499 (W₀−2n)₊.

Call the remaining pieces containing an inner AND nonlinear pieces. There are J of them. Such an AND comes first along the path and is the only inner AND of its piece. It may be followed by one essential affine gate on a directed path. Let O consist of all kernel ANDs, the root and both endpoints of all nonlinear and discarded pieces. Put all other gates in X and all remaining forks in C. Letters X and C here denote vertex sets. For each nonlinear piece let l_e be the number of endpoint incidences which are neither AND nor root, counting multiplicity. Write U for the number with l_e=2.

Let T be the number of trees after the detachments in B. In a tree with j ANDs there are j+1 external arguments and j−1 internal links. The number of ANDs is therefore W₀−T and the number of direct forest links is W₀−2T. It follows that

    |O| ≤ W₀−T−J + Σ l_e + 2 b_d + 1,
    e_OO ≥ W₀−2T − Σ(2−l_e) − 3 b_d + J.

The sums here are over nonlinear pieces. Indeed the J inner ANDs need no kernel vertices. Direct links between kernel ANDs give distinct OO edges. A link touching an inner AND must be one of the path wires of its piece. For a nonlinear piece it must abut an AND endpoint, so there are at most 2−l_e such links. For a discarded piece there are at most three. Each nonlinear piece itself gives one further OO edge distinct from the direct ones. The degree sum in O now gives

    |X|+|C|−|∂O| = 2(S−n+n₀+1)−4|O|+2e_OO
                 ≥ 2(S−n−W₀) + Σ(2−2l_e) − 14 b_d − 4
                 ≥ 2(S−n−W₀) − 2U − 14 b_d − 4.

## E. Routing with two regions

Use the regions in stars.md and its notation ν=0.0799688, s₊=0.0010659, s₋=0.0006879, g=s₊+s₋=0.0017538, Δ=s₊−s₋=0.0003780, h*=Δ/2=0.0001890, P₀=ν/2, P=P₀−g−2h*=0.03785260. When W₀>4n use its zero-move variant with g=Δ=h=h*=0 and P=P₀. In the moving case Section F fixes h and the beneficiary. Each of the two players has a region, with exactly one owner at each vertex of O. At other vertices either, both or neither may have membership. Use ρ, p_v, c_e and P_uv for the probabilities of the player currently being charged. For that player put one credit on every raw input share it keeps, including formal shares of the seed, and on every unread coordinate. Deduct its charges on later messages up to the final output announcement. Write H* for this net credit. Initial announcements send each player's share on the t coordinates it does not keep. Thus total transmitted length including output is at most n−H*+1.

Here is the share convention. At an exclusively owned vertex, the owner has the actual bit and the other share is set to zero. At a vertex in both regions, the players use additive shares. At a vertex in neither region, both know the actual value and may use its public split (value,0). At affine gates apply the map separately to shares with its constant on just one side. At forks copy the shares. For a wire leaving a player's region that player sends its share. The receiver knows the other share and can reconstruct the true value. This gives precisely the available inputs required in all four membership cases at the receiving vertex, using the indicated resplitting if the value is known to both. A player whose region contains neither endpoint need not know the other player's share. In particular a coded wire can use a probability on the actual bit, since for the fixed receiver's data and prior history its received share determines that bit injectively. The assignments to a raw input below prescribe the same membership convention, with every unkept share revealed in the initial announcements. Each kernel AND is exclusively owned. The only variation in the transfer rule is the treatment of inner ANDs described below.

Write k for the number of inner gates, f for the indicator of an inner fork and ι=2f−1. Each piece has d=k+f raw inputs. We will obtain on every good raw input an expected contribution to H* of at least

    (ι p_u + p_v − c_e)/2 + k r_e + P(t_e + b_e) + 6Δ [essential affine inner gates only, k≥1].

Here r_e equals p_u for discarded pieces, p_v for nonlinear pieces and ρ otherwise. The last bonus applies only to nondiscarded pieces. On nonlinear pieces use b_e=.125 for l_e=2 and b_e=.03 k for l_e=1. For l_e=0 and k=2 take b_e=.03. Put b_e=0 otherwise.

Expectations in this formula are over the regions, at fixed raw bits. The simulation choices are independent of raw inputs and use their values only when performing the prescribed operations.

**1. No inner gate.** For an inner fork, at most one path wire is coded. If both ends are ANDs, the earlier reads a fresh input unique at that step, since its only other use is at the later gate. If only one is an AND, the other wire is uncoded. Orient the path toward v on the coded wire, breaking ties arbitrarily. Give the inner fork and its input the same memberships as u. On both this path and a direct wire the only transmission from the specified player is at an exit from u to v. Use length one if uncoded. If coded then at least one endpoint belongs to O. Use length

    1 − (1−l) P/P_uv,

where l is the assigned length in C. Since P_uv≥P this is nonnegative and gives a valid code by Hölder's inequality interpolating between the fair binary code and the code of C. The expected input credit is f p_u and the expected cost is at most P_uv−P t_e. This proves the formula.

**2. Essential affine inner gates only.** Give every inner vertex and input of the piece the union of the memberships at u and v. Use unit lengths. Each player gets d credits when present at one or both ends. It pays nothing unless present at exactly one end. In that case it pays one at most, and on a directed path pays zero when present only at v. Thus the expected contribution is at least

    (ι p_u + p_v)/2 + k(p_u+p_v)/2.

Indeed in the mixed cases the right side before averaging is (k±1)/2 on a directed path and (k+1)/2 on a fork path. For directed paths only a top AND output entering the first affine gate can be coded. The final wire has a fresh single-use coordinate. For a fork the final wire also has that fresh input if u is an AND. If u is affine the single-use coordinate still appears nowhere else before v. The raw fork bit z entering u, if u is an AND, is fresh there. Any other occurrence in the earlier linear forms or the other argument must pass through the inner affine gate with its own single-use input x, hence occurs as z+x. Thus no fork-path wire is coded in this case. We have t_e≤log(1.30237)<1/2. By c_e/2≥P, p_v,p_u≥ρ−3(g+h*) and 6(g+h*)+6Δ<P/2 this proves the claimed contribution.

**3. Endpoints with exclusive ownership.** Every remaining piece has both endpoints in O. Exactly one player owns each of these vertices. Their marginals may differ. Write Q_uv for the actual probability that u is owned by the specified player and v by the other. Thus Q_uv−Q_vu=p_u−p_v and Q_uv≤P_uv as in stars.md. If the owners agree, assign all d inputs to that owner and do everything there. On a discarded piece with different owners give all d inputs to the owner of u and transmit just the final bit at unit length to v. Its expected contribution is at least

    (k+f)p_u−Q_uv ≥ (k+f)p_u−P_uv = (ι p_u+p_v−c_e)/2 + k p_u.

Now consider a nonlinear piece with different owners. On a fork path put the fork input with u. Let x be the single-use raw input of the inner AND. Let z be the bit entering the inner AND along the path, available at u's side. Keep the two shares x_A,x_B of x private, writing A for the side of u and B for the side of v in this paragraph. If there is a subsequent affine inner gate put it and its single-use input with B. Its last wire into v is uncoded by freshness.

A sends B a symbol giving z and, only when z makes the gate depend on x, the bit x_A. This is a three-symbol alphabet. It represents the unary function that maps x_B to the gate output r₁, which B can now evaluate. Charge the symbol using a probability p(z)·p'(r₁). Here p' is the probability on the outgoing wire of the inner AND. Normally p is the probability on the wire bringing z into that AND. There is one additional possibility on a fork path, detailed next. For every fixed B share and prior history the symbols inject into pairs (z,r₁). In the nonconstant branch the two values of x_A produce opposite outputs, and in the constant branch there is only one symbol. Thus the product is a valid subprobability as long as the two code rules are available at decoding. The charge is a function of the raw bits alone, even though the symbol can depend on the split.

On a fork path the wire bringing z into u may itself be coded. If u is affine this cannot happen. If u is an AND, the earlier of u and the inner AND has the raw fork input fresh, so at most one of these two wires is coded. If it is the wire into u, use its probability for p instead. It is available without knowing u's other argument. Indeed the inner AND has already appeared in the rank order, so z is in the earlier span at u. At rank one z is the unchanged, old argument and its code does not depend on the fresh one. At rank zero it is first by the special-input ordering. If u has two special inputs its effective rank is two. This is the reason for the effective-rank convention.

The actual delivery of crossing messages is ordered just before the kernel gate or fork needing their result, with all local computation in topological order. A fork source used at two unrelated times is available from the start. At a receiving AND deliver the first argument before the second in its code order. A local argument needs no communication. The only conditional rules are at a second incoming wire, or the change of variable at rank one. The first argument is then available to the receiver. In case 3, if the inner AND is followed by an affine gate then p' is either a top-output code or the default, and otherwise the result r₁ is the argument delivered to v. The incoming probability p at the inner AND is independent of x since x is fresh on its separate single-use wire. In particular no conditional probability at an undelivered later gate is needed. When one of a pair of codes is discarded the underlying wire is still locally available or delivered as before. This also justifies the code order if the fixed receiver's other inputs have crossed in the opposite direction at previous operations.

We check that the product of the two probabilities is at most 1/2. The exact bounds in weights.py give the following.

* If the inner AND is a top, then p' ≤ .652 (including an external argument at a detached edge) and p ≤ .744.
* If it is a child and has a child of its own, its rank is one. Its incoming p is at most .721. Its weight pair is (1.19059,.82946), for which p' ≤ .682.
* If it is a child with no child its rank is positive. Its pair is (1.35755,.61596), for which p' ≤ .766, and p ≤ .598. The possible substituted code at a fork is an external first marginal at rank zero or an external rank-one old argument, also bounded by .598.

These products are all below 1/2. All individual lengths lie in [0,4].
We can add b_e to the saving. Both possible values of p are ≥.25. This follows from the rank-one lower bound for the old argument, the default at rank two or the external first marginal or old argument in the substituted case, all checked in weights.py. In the constant branch of z one output is forced. Therefore the total ternary probability is at most 1−.25(1−max p'). This upper bound applies for each conditional history because the probability assigned to the constant output is at most max p', and in the other branch the two probabilities sum to at most one.

* For l_e=2 both endpoints are neither AND nor root. Then z is external at the inner AND, p≤.598 and p'≤.652. The total weight is at most 1−.25·.348. Multiplication by 2^.125<1.091 leaves total at most one and each symbol below 1/2.
* For l_e=1 the total weight is at most 1−.25·.234. If k=1 and u is an AND, the other endpoint is no AND, so p p'≤.744·.652. If u is no AND then z is external and p p'≤.598·.766. Both suffice for 2^.03<1.022. If k=2 the inner AND feeds an affine gate. If the inner AND has no child then p p'≤.598·.652. With one child this inner AND is a rank-one top with p'≤1.25834/2<.630, so p p'≤.744·.630. This allows 2^.06<1.05. Again the scaled total is at most one and each scaled symbol below 1/2.

* For l_e=0 and k=2 the inner AND feeds an affine gate. It is a top. Hence p≤.744 and p′≤.652, so the .03 bonus is valid by the same scaled bounds as for l_e=1 with an AND at u.

For all nonlinear pieces the resulting length is 2−b where b=t_e+b_e≤1. Interpolate with length two by using length 2−bP/P_uv. This remains a valid conditional code by Hölder since P_uv≥P>0. When the two endpoints have different owners the sender keeps the f fork input if present and one share of x. The receiver keeps a share of x and any subsequent affine input. Including also same-owner cases, the expected contribution is at least

    (f+1)p_u + (k−1)p_v + Q_vu − (2−bP/P_uv)Q_uv
      = f p_u + k p_v − (1−bP/P_uv)Q_uv
      ≥ f p_u + k p_v − P_uv + bP
      = (ι p_u+p_v−c_e)/2 + k p_v + bP.

The first line uses that the credit for x comes from owning u or owning v but not u. The inequality uses Q_uv≤P_uv, since 1−bP/P_uv≥0 even if b is negative. For the artificial root loop take ι=−1 and zero credit, which suffices as well.

Every fixed pair of regions specifies a deterministic schedule independent of the shares. For an explicit bound, allow two local operations per expanded gate or fork, two for each raw input restoration, plus separate operations for forming and receiving each transmission. There are fewer than 6n gates and 6n forks. A kernel piece has at most three path wires and at most two transmissions per wire, including the possible ternary message replacing two wire values and counted as one transmission. In fact only one exit per player is needed on each piece, so even allowing two per player per piece and two operations for each gives fewer than 200n operations including the root and output. Each can be implemented reading fewer than 16 old bits because only the two argument shares, at most two private inputs and the crossing symbols are needed. The simulation never computes the probability of a symbol.

## F. Adding up

Let I be the number of inner gates. Over all pieces, the terms ι p_u+p_v sum to Σ d_v p_v by indegree minus outdegree, with the root contributing one and its loop cancelling. There are S−I kernel gates and S−n+n₀+1−(n−n₀−I) kernel forks, since every read input supplies either an inner fork or an inner gate. Thus Σ d_v=2(n−n₀−I).

**Choice of additional pairs.** For W₀≤4n write w=(W₀−2n)₊/n, and set

    D₀ = T−(W₀−2n).

Since 0≤T≤W₀/2 and 1.99998n<W₀≤4n, we have −wn≤D₀≤1.00002n. Choose the beneficiary to have sign ε satisfying εD₀≥0, choosing + in a tie. Let e_GG count the kernel edges between gates, excluding the root. Set

    h = min(Δ/2, Δ|D₀|/(e_GG+I)),

with h=Δ/2 if the denominator vanishes. This is determined by the fixed marked kernel and the forest, before the input is drawn. Each nonlinear or discarded piece has its charged endpoint in O. For the beneficiary this gives 0≤c=Σ k(r_e−ρ)≤3hI, since only the extra pairs can move these vertices. For the other sign the value is exactly −c by exclusive ownership and complementary original marginals.

Any excess of h e_GG+c over Δ|D₀| is at most 2hI≤ΔI because h(e_GG+I)≤Δ|D₀|. When the cap is inactive, any shortfall is at most hI. When h=Δ/2, we bound the shortfall in two cases.

* For D₀≥0 use D₀≤1.00002n. The degree sum at kernel gates minus that at forks equals 3(2(n−n₀−I)−1). It is at most 2e_GG+1 because gate-fork edges cancel and the root has just one non-loop edge. Therefore e_GG≥3(n−n₀−I)−2. As n₀+I≤n this gives D₀−e_GG/2≤I+n₀+1+.00002n.
* For D₀≤0 count forest links directly between kernel ANDs. By D there are at least W₀−2T−2J−3b_d such links. Each surviving link is a distinct kernel edge between two gates, with no inner vertex. An inner AND in a retained piece is incident to at most two links because its single-use raw wire supplies one of its inputs. Neither raw stems nor inner forks are AND-to-AND links. All direct links avoid the root. Thus −D₀−e_GG/2≤W₀/2−2n+J+1.5b_d≤I+1.5b_d, since W₀≤4n and J≤I.

Combining these inequalities, for b equal to 1 for the beneficiary and −1 for the other player,

    |b h e_GG + Σ k(r_e−ρ) − εΔD₀| ≤ Δ(I+n₀+2+.00002n+2b_d).

For the counting error let Z be the number of nondiscarded pieces with one or more inner gates and only affine inner gates. Put D₁=|X|−|C|. If the discarded pieces have J_d inner ANDs, then W₀−T−J−J_d ANDs are in the kernel. Starting from Σ d_v=2(n−n₀−I), omit these ANDs, the root, and the remaining members of O. There are at most Σ l_e+2b_d of the latter. Thus

    |D₁−D₀| ≤ 2n₀+1+6b_d+4Z+Σ(2k−1+l_e).

Here and below sums in the error estimate are over nonlinear pieces. Indeed 2I−J−J_d contributes at most 4 per discarded piece, at most 4 per affine piece and exactly 2k−1 per nonlinear piece. This proves the inequality even with adjacent locked pieces.

**Sum.** Add the piece bounds and apply stars.md. The term −εΔD₁ is covered by the preceding bound together with Δ|D₁−D₀|. Split the extra ΔI among the pieces according to their inner gate counts. Each affine piece with an inner gate then needs at most 6Δ. Each discarded piece costs at most 10Δ in the combined error term. Keep the full Σ(2−2l_e) term of D. For each nonlinear piece

    g(1−l_e) + P b_e ≥ Δ(3k−1+l_e).

For l_e=0 use g≥2Δ and additionally .03P≥3Δ when k=2, for l_e=1 use .03P≥3Δ and for l_e=2 use .125P≥g+7Δ. Thus

    E H* ≥ n₀ + ρ(n−n₀) − 3P₀(S−n+n₀+1)
          + g(S−n−W₀−7b_d−2) + P [.1278n + .0499 w n]
          − Δ(3n₀+3+10b_d+.00002n)
         > .000029 n.

Use .0499P>g, W₀≤(2+w)n, 1−ρ−3P₀>0, ρ≥0.4999987, n₀<.00001n and b_d≤.000012n. Take S≤5.2411166 n in the negative term and S≥5.2411146 n in the gain. The checker gives over .000030 n before the additive costs 3P₀+2g+3Δ.

For W₀>4n make no moves. Use p_v=ρ≥0.4999987, g=Δ=h=h*=0 and P=P₀. Drop the nonnegative bonuses and sum the piece bounds. This gives the plain case in protocol/count.py,

    E H* ≥ n₀ + ρ(n−n₀) − 3P₀(S−n+n₀+1) + P₀(.1278+2·.0499)n > .000029 n.

For completeness, every contribution has range length at most 16 because a piece has at most two raw inputs and its charge is at most eight. A vertex uniform influences only pieces incident to a vertex within distance R=676. The cubic ball contains at most 3·2^R−2 vertices by counting nonbacktracking walks. Thus each independent variable enters ≤ D = 2^(R+4) contributions. For nonnegative bounded factors f_e on such variables,

    E product f_e ≤ product (E f_e^D)^(1/D).

To see this, integrate one variable at a time applying Hölder with exponent D to the at most D affected factors, padding with ones. Replacing these by their conditional D-norms adds no dependency and their Dth powers cancel the prior roots at successive integrations. This proves the inequality by iteration. Apply it to exponentials of centered negative contributions and use Hoeffding's lemma on each factor. For fewer than 13n pieces the lower-tail probability at deviation 0.00001 n is at most

    exp(−2·(0.00001 n)^2/(D · 13n · 16^2)) < 2^−120

since n ≥ 2^732. This bound also follows by optimizing the exponential parameter in the bound exp(z² D · 13n · 16²/8).

Averaging first over the raw input and the random regions and then selecting a single pair of regions, the total failure probability in either direction, including C, is at most 3·2^−120 < 2^−108. This pair is fixed at msgs,k before any share or seed is drawn. On all good points each length is at most n−0.000019 n+1 ≤ q−0.000002 n. Section A proves the required record property. The simulation places no restriction on the algorithm, depth, memory, ordering or fan-out of the original distinguishing circuit.
