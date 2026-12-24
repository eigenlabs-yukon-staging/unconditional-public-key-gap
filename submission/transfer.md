## Biased vertex colors and the security criterion

All notation here refers to the reproduced note 000088 in proof.md except where defined below. We use its Sections 8 through 12 with the criterion below in place of Theorem 13.4. We do not need the historical cut constants, the specific edge signs in Theorem 13.1, or sign-reversal symmetry of the vertex rule. The proof below replaces Proposition 13.3 for a single choice of times and gives the exact variant of Theorem 13.4 used in paired.py.

### Vertex rule on a multigraph

Suppose the vertex color on the infinite cubic tree is a function of independent identically distributed vertex blocks within radius D, invariant under rooted tree automorphisms. Let its probability of + be within B of 1/2 and let neighboring colors differ with probability at most ν, with c=3ν/2. We use D=5L/2+rounds+1 and B,ν as certified in tree.md. The adjacent neighborhoods in the tree involve field values at distance at most 2(rounds+1)+1 from one another, strictly less than L. Thus the spectral lemma applies to exactly the joint probabilities needed here. The message computation was carried out on the infinite series field. Equality of its local Gaussian law with the finite realization transfers the resulting probabilities without requiring any independence for the finite realization beyond its independent input blocks.

On any connected cubic multigraph take its universal cubic covering tree, by unfolding nonbacktracking walks from a root. Use an independent input block at each lifted vertex. For each vertex v downstairs, process together all the blocks over v. Conditional on the remaining blocks, replace every plus event by the event that an independent common uniform variable U_v is at most that event's conditional probability. This preserves each marginal. For any two events with conditional probabilities p and p' the new conditional probability of disagreement is |p−p'|, at most the old disagreement probability. This construction works for the countable family of lifted colors since each depends on finitely many coordinates. A block not used in an event does not enter its replacement unless the event used a coordinate in that block. Conditional averaging removes the processed copies, and if the event used none of them its probability is zero or one. Later processing introduces no new dependencies outside the projected neighborhood.

The conditional probabilities commute with deck transformations by invariance of product measure under the permutation of the copies of v. Hence, after every vertex downstairs has been processed, all lifts of the same vertex have the same color almost surely, by transitivity on each fiber. This also treats loops and parallel edges. The resulting colors downstairs have the same one-vertex marginal and at most ν disagreement on each edge. They use independent uniforms in radius D. Treat components independently.

### The fixed-time estimate

For any fixed choices of times in the reduced graph case of Section 13, form the same kernel with N=2(S*−q'+u_K+1) vertices with the size convention explained at the end of proof.md. Assign the pieces and inputs to the earlier kernel endpoint, with loops assigned to their vertex. Use its vertex color for that entire assignment. Unread inputs are always in I_j and may be colored arbitrarily. At most six read inputs and at most five gates are assigned to one vertex by the reduced-piece count in Section 13. The late-edge count n and its proof there use no signs, so

    n ≥ 2(S*−τ_j−u_j+u_K) − log₂ S.

Write s_j^color = (−1)^j for the prescribed color of stage j. Let T_j count non-late edges from an earlier endpoint of that color to a later endpoint of the other color. We have |X_j| ≤ T_j. Indeed each communicated node has a path through fan-out vertices to a gate of opposite color in the prefix. These paths use distinct edges for distinct communicated nodes. A color change is possible only on the edge where a piece enters its later endpoint. Such an endpoint is in the prefix, so the path certifies a distinct counted crossing. The argument includes paths from an input on a piece with two outgoing directions, since the path into the earlier endpoint cannot change color.

Define V_j^* = 2(1−δ_j)|I_j| − 2T_j − 2φ|L_j|, where φ=1 and I_j,L_j,h_j are as in Section 12. Then 2h_j ≥ V_j^*. Each endpoint has the same marginal, so the two directions of disagreement have equal probabilities even if that marginal is biased. Each specified direction thus has probability at most ν/2. At most 3N/2−n edges are non-late. Also, u_(j+1) inputs are already included regardless of the color, and the others are included with probability at least 1/2−B. Each gate in the interval belongs to L_j with probability at most 1/2+B. Linearity gives

    E V_j^* ≥ (1−δ_j)(q'+u_(j+1)) − 2B q' − cN + (2c/3)n − φ' (τ_j−τ_(j−1)),
    φ' = (1+2B)φ.

For the variance, split V_j^* into a constant and one function per kernel vertex. Assign crossing terms to the earlier vertex. Each function uses the colors at the vertex and its neighbors, and its range length is at most 2(6+3+5)=28. Each independent uniform therefore occurs in at most Λ=3·2^(D+1) such functions by counting walks without immediate reversals. For completeness the variance of the sum is at most Λ times the sum of the individual variances. Expose the independent uniforms one at a time. At each exposure at most Λ of the conditional-expectation martingales for the individual functions can have a nonzero increment, by independence. Bound the squared sum of those increments by Λ times the sum of their squares. Take expectations and sum over the exposures using orthogonality of distinct martingale increments. This proves the assertion. Since N≤14q for S⁺≤6q and q≥1, the variance is at most 196·14qΛ.

The check K·196·14·Λ·10^18 < q allows Chebyshev and the union bound to give a single coloring with V_j^* ≥ E V_j^* − q/10^9 in all K intervals. No independence between stages is assumed. Set

    γ = 4c/3,
    Θ = 2B q' + q/10^9 + (A+1),
    Ξ = q − 2c(S⁺−q) + γ(S⁺−S) − Θ − (A+1) − 2.

Here A is the exponent of the honest budget. As S≤2^(A+1), c≤0.13 and A≥7, we have 2c+(2c/3)log₂ S ≤ A+1. Substituting N and the bound on n, the coefficient of S* is −2c+4c/3. Replacing S* by its upper bound S⁺ weakens the bound and gives

    2h_j ≥ (1−δ_j)(q'+u_(j+1)) − 2c(S⁺−q'+u_K)
           + γ(S⁺−τ_j−u_j+u_K) − φ'(τ_j−τ_(j−1)) − Θ.

### Completing the argument

Require q' < S < S⁺ ≤ 6q, S ≤ 2^(A+1), S⁺−S ≤ q/10, δ_j ≤ 1/20, H_j+ℓ_0+52+Δ_j+s_(j+1)+δ_j q/2 ≤ E_j ≤ q/2, and E_K−δ_K q/2 ≤ (1−4δ_K)(S⁺−S). Use c≤0.13, B<0.001, 0<γ≤0.18φ′≤0.2, and use one sequence y_(K+1)=y_K=0 ≤ y_(K−1) ≤ ... ≤ y_0 with y_0 ≥ S+0.18q'. Require

    φ'(y_(j−1)−y_j) ≤ Ξ + γy_j − 2E_j,
    2E_j ≤ Ξ + γ min(y_(j+1), S).

We detail why these suffice. In the few-subfunctions branch nothing changes, since the hypotheses of the corresponding lemma are exactly covered by the entropy and increment checks. In the reduced branch choose n_j=S−τ_j as in the proof of Theorem 13.4, starting at n_(K+1)=n_K=0 and setting

    n_(j−1) = min(S, max(n_j, ceil(y_(j−1)−0.18u_j))).

These are fixed before sampling any colors. The bound on y_0 gives n_0=S. Apply the simultaneous estimate above. Since q'≥q, u_K≤u_(j+1), δ_j≤1/20 and δ_j+2c−γ≤1/2, we get

    2h_j+δ_j q ≥ Ξ+(A+1)+2+γ(n_j−u_j)+u_(j+1)/2−φ'(n_(j−1)−n_j).

When n_(j−1)>n_j, use n_j≥y_j−0.18u_(j+1) and n_(j−1)<y_(j−1)−0.18u_j+1. The result is at least Ξ+γy_j−φ'(y_(j−1)−y_j), because γ≤0.18φ'≤0.2, 0.18(γ+φ')≤1/2 and φ'<2. When n_(j−1)=n_j, use u_j−u_(j+1)≤ n_j−n_(j+1)+log₂ S+1 because in the m=n_j−n_(j+1) gates added after P_j there are 2m input slots, of which at least m−1−log₂ S already read one of these m gates by the prefix-sink bound in Section 11. This gives at least Ξ+γ n_(j+1)+0.3u_(j+1). We have n_(j+1)≥min(S,y_(j+1)−0.18u_(j+2)) when j<K, with u_(j+2)≤u_(j+1). For j=K both n_(K+1) and y_(K+1) are zero. Thus the last expression is at least Ξ+γ min(y_(j+1),S).

In both cases 2h_j+δ_j q ≥ 2E_j. This is the required surplus in the chain theorem of Section 12. Apply the normal-form lemma to a circuit of fewer than S gates with the masked messages and candidate as parameters. The chain theorem bounds the difference of acceptance probabilities in its two ideal experiments by ε. For prediction of a specified bit, a test comparing the predicted bit with that bit of the candidate can use the same circuit graph, absorbing the comparison into the final gate after the candidate is hard-wired. Its acceptance probability with a uniform independent candidate is 1/2. The ideal-to-real lemma from Section 8 changes each of the two experiments by at most ε^id. The advantage ε+2ε^id covers both that prediction and the absolute distinguishing advantage. The protocol itself has no new shared inputs, hidden randomness or changes to the transcript. All random coloring choices above are only in the proof.
