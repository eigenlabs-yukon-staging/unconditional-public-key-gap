## Biased vertex colors and the security criterion

All notation here refers to the reproduced note 000088 in proof.md except where defined below. We use its Sections 8 through 12 and its proof of Theorem 13.4 with the following replacement for the random coloring step. We do not need the historical cut constants, the specific edge signs in Theorem 13.1, or sign-reversal symmetry of the vertex rule. The proof below replaces Proposition 13.3 for a single choice of times and gives the exact variant of Theorem 13.4 used in verify.py.

### Vertex rule on a multigraph

Suppose the vertex color on the infinite cubic tree is a function of independent identically distributed vertex blocks within radius D, invariant under rooted tree automorphisms. Let its probability of + be within B of 1/2 and let neighboring colors differ with probability at most ν, with c=3ν/2. We use D=1580+rounds+1=1931 and B,ν as certified in tree.md. The adjacent neighborhoods in the tree involve field values at distance at most 2(rounds+1)+1 from one another, strictly less than L. Thus the spectral lemma applies to exactly the joint probabilities needed here. The message computation was carried out on the infinite series field. Equality of its local Gaussian law with the finite realization transfers the resulting probabilities without requiring any independence for the finite realization beyond its independent input blocks.

On any connected cubic multigraph take its universal cubic covering tree, as in Section 17. Use an independent input block at each lifted vertex. For each vertex v downstairs, process together all the blocks over v. Conditional on the remaining blocks, replace every plus event by the event that an independent common uniform variable U_v is at most that event's conditional probability. This preserves each marginal. For any two events with conditional probabilities p and p' the new conditional probability of disagreement is |p−p'|, at most the old disagreement probability. This construction works for the countable family of lifted colors since each depends on finitely many coordinates. A block not used in an event does not enter its replacement unless the event used a coordinate in that block. Conditional averaging removes the processed copies, and if the event used none of them its probability is zero or one. Later processing introduces no new dependencies outside the projected neighborhood.

Here are the details that make this a coloring downstairs. Fix an ordering of the finitely many vertices downstairs. Write X for all the still unprocessed lifted Gaussian blocks and U for the common uniforms used in earlier steps. For a deck transformation g, the notation gX permutes the entire remaining family, with (gX)_(gw)=X_w. Each U is indexed downstairs and is fixed by g. If F_i(w;X,U) is the plus indicator at lift w after i fibers have been processed, the invariant is

    F_i(gw;gX,U) = F_i(w;X,U).

It holds initially by tree-automorphism invariance. To process the next vertex v, split X=(X_v,Z) into the full family over v and all other unprocessed families. Let p_i(w;Z,U) be the integral of F_i(w;X_v,Z,U) over X_v alone. Every deck transformation preserves this fiber setwise. Substituting gX_v for the integration variable, which preserves its product law, gives

    p_i(gw;gZ,U) = p_i(w;Z,U).

Setting F_(i+1)(w;Z,U,U_v) equal to the indicator of U_v ≤ p_i(w;Z,U) proves the invariant at the next step. In particular two lifts of the same vertex may still have different probabilities when evaluated at the same unpermuted Z. Only after the last step, when there is no X left, does the invariant give equality on each fiber by deck transitivity. These formulas can be implemented pointwise by integration of bounded measurable functions on the finite coordinate sets involved. Almost-sure versions also suffice since there are only countably many lifts and each lift in a fiber is reached from one representative by a deck transformation. Choose one representative per vertex and take the resulting common color. The same argument covers loops and parallel edges, using lifts of individual edges. The resulting colors downstairs have the same one-vertex marginal and at most ν disagreement on each edge. They use independent uniforms in radius D. Treat components independently.

### The fixed-time estimate

For any fixed choices of times in the reduced graph case of Section 13, write S* for the actual number of gates in the reduced graph, S ≤ S* ≤ S⁺. Form the same kernel with N=2(S*−q'+u_K+1) vertices. Assign the pieces and inputs to the earlier kernel endpoint, with loops assigned to their vertex. Use its vertex color for that entire assignment. Unread inputs are always in I_j and may be colored arbitrarily. At most six read inputs and at most five gates are assigned to one vertex by the reduced-piece count in Section 13. The late-edge count n and its proof there use no signs, so

    n ≥ 2(S*−τ_j−u_j+u_K) − log₂ S.

Write s_j^color = (−1)^j for the prescribed color of stage j. Let T_j count non-late edges from an earlier endpoint of that color to a later endpoint of the other color. We have |X_j| ≤ T_j. Indeed each communicated node has a path through fan-out vertices to a gate of opposite color in the prefix. These paths use distinct edges for distinct communicated nodes. A color change is possible only on the edge where a piece enters its later endpoint. Such an endpoint is in the prefix, so the path certifies a distinct counted crossing. The argument includes paths from an input on a piece with two outgoing directions, since the path into the earlier endpoint cannot change color.

Define V_j^* = 2(1−δ_j)|I_j| − 2T_j − 2φ|L_j|, where φ=2/3 and I_j,L_j,h_j are as in Section 12. Then 2h_j ≥ V_j^*. Each endpoint has the same marginal, so the two directions of disagreement have equal probabilities even if that marginal is biased. Each specified direction thus has probability at most ν/2. At most 3N/2−n edges are non-late. Also, u_(j+1) inputs are already included regardless of the color, and the others are included with probability at least 1/2−B. Each gate in the interval belongs to L_j with probability at most 1/2+B. Linearity gives

    E V_j^* ≥ (1−δ_j)(q'+u_(j+1)) − 2B q' − cN + (2c/3)n − φ' (τ_j−τ_(j−1)),
    φ' = (1+2B)φ.

For the variance, split V_j^* into a constant and one function per kernel vertex. Assign crossing terms to the earlier vertex. Each function uses the colors at the vertex and its neighbors, and its range length is at most 2(6+3+5)=28. Each independent uniform therefore occurs in at most Λ=3·2^(D+1) such functions by counting walks without immediate reversals. For completeness the variance of the sum is at most Λ times the sum of the individual variances. Expose the independent uniforms one at a time. At each exposure at most Λ of the conditional-expectation martingales for the individual functions can have a nonzero increment, by independence. Bound the squared sum of those increments by Λ times the sum of their squares. Take expectations and sum over the exposures using orthogonality of distinct martingale increments. This proves the assertion. Since N≤14q for S⁺≤6q and q≥1, the variance is at most 196·14qΛ.

The check K·196·14·Λ·10^10 < q allows Chebyshev and the union bound to give a single coloring with V_j^* ≥ E V_j^* − q/10^5 in all K intervals. No independence between stages is assumed. Set

    γ = 4c/3,
    Θ = 2B q' + q/10^5 + (A+1),
    Ξ = q − 2c(S⁺−q) + γ(S⁺−S) − Θ − (A+1) − 2.

Here A is the exponent of the honest budget. As S≤2^(A+1), c≤0.13 and A≥7, we have 2c+(2c/3)log₂ S ≤ A+1. Substituting N and the lower bound for n gives a term in S* whose coefficient is −2c+γ = −2c/3 < 0. Thus replacing S* by its upper bound S⁺ is conservative, and we obtain

    2h_j ≥ (1−δ_j)(q'+u_(j+1)) − 2c(S⁺−q'+u_K)
           + γ(S⁺−τ_j−u_j+u_K) − φ'(τ_j−τ_(j−1)) − Θ.

### Completing the argument

Require all entropy and size hypotheses of Theorem 13.4, with the same nonnegative loss bounds E_j, and use one sequence y_(K+1)=y_K=0 ≤ y_(K−1) ≤ ... ≤ y_0 with y_0 ≥ S+0.26q'. Require

    φ'(y_(j−1)−y_j) ≤ Ξ + γy_j − 2E_j,
    2E_j ≤ Ξ + γ min(y_(j+1), S).

We detail why these suffice. In the few-subfunctions branch nothing changes, since the hypotheses of the corresponding lemma are exactly covered by the entropy and increment checks. In the reduced branch choose n_j=S−τ_j as in the proof of Theorem 13.4, starting at n_(K+1)=n_K=0 and setting

    n_(j−1) = min(S, max(n_j, ceil(y_(j−1)−0.26u_j))).

These are fixed before sampling any colors. The bound on y_0 gives n_0=S. Apply the simultaneous estimate above. Since q'≥q, u_K≤u_(j+1), δ_j≤1/20 and δ_j+2c−γ≤1/2, we get

    2h_j+δ_j q ≥ Ξ+(A+1)+2+γ(n_j−u_j)+u_(j+1)/2−φ'(n_(j−1)−n_j).

When n_(j−1)>n_j, use n_j≥y_j−0.26u_(j+1) and n_(j−1)<y_(j−1)−0.26u_j+1. The result is at least Ξ+γy_j−φ'(y_(j−1)−y_j), because γ≤0.26φ'≤0.2, 0.26(γ+φ')≤1/2 and φ'<1. When n_(j−1)=n_j, use u_j−u_(j+1)≤ n_j−n_(j+1)+log₂ S+1 from the prefix-sink count of Theorem 13.4. This gives at least Ξ+γ n_(j+1)+0.3u_(j+1). We have n_(j+1)≥min(S,y_(j+1)−0.26u_(j+2)) when j<K, with u_(j+2)≤u_(j+1). For j=K both n_(K+1) and y_(K+1) are zero. Thus the last expression is at least Ξ+γ min(y_(j+1),S).

In both cases 2h_j+δ_j q ≥ 2E_j. This is the required surplus in the chain theorem of Section 12. Apply the reproduced normal-form, chain and ideal-to-real lemmas exactly as at the end of Theorem 13.4. For prediction of a specified bit the comparison with the candidate is absorbed in the output gate after the candidate is hard-wired. The advantage ε+2ε^id covers both that prediction and the absolute distinguishing advantage. The rule is only a proof device. The argument applies conditional on each good public probe map, and forest.md includes the extra bad-map term on passing back to the full experiment. All random coloring choices above are only in the proof.
