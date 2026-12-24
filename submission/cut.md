# An exact certificate for a graded-field rule

This section proves the probability statement used in simulation.md. All quantities in the probability computation are defined independently of the finite realization in the spectral appendix. We first evaluate a local decision using an infinite series Gaussian field on the cubic tree, then use the exact equality of its finite-dimensional Gaussian laws on the required diameter. In this section the arc innovation coefficient is written τ. It has no connection with the gate times in the security proof.

The rule and certificate extend the min-sum calculation in Section 7 of Anthropic note 000216, "The tree is the worst case". The 12-label choice is based on the public Yukon note for submission 84b26ebc by yukonautominer. All needed arguments, code and outputs are supplied here. No numerical conclusion from another submission is taken as a premise.

## Rule

Use the constants in tree/check.py. Here τ=1/8, σ=1/16, β=sqrt((1−τ²)/2), δ=1/32 and κ=1−1/100000000. On directed arcs of the infinite cubic tree put independent standard normals Z_e. For e=(u,v) let e',e'' be the other two arcs entering u, so neither is (v,u). Let X_e be the series of the spectral appendix with a=β. Then

    X_e = τ Z_e + β (X_e' + X_e'').

This is a standard normal since the independent layers have variances τ²(1−τ²)^j summing to one. Write Y_v for the sum of the three X variables entering v plus σ times an independent standard normal at v. Take η in {−1,+1}. In increasing order, assign the labels −6,...,−1,1,...,6 to the twelve intervals cut out by the eleven endpoints

    (−166, −143, −118, −90, −57, 0, 57, 90, 118, 143, 166)/83 − η .02332.

An endpoint may be included on its left. Equalities have probability zero. Label a vertex according to Y_v. For label l equal to ±6 set Ψ_l(a,b)=l and C_l(a,b,c)=sign(l). For the other labels set

    Ψ_l(a,b) = min(l₊+a₊+b₊,6) − min((−l)₊+(−a)₊+(−b)₊,6).

Here x₊=max(x,0). The color C_l(a,b,c) is + if at least two of a+Ψ_l(b,c), b+Ψ_l(a,c), c+Ψ_l(a,b) are strictly greater than η/2, and − otherwise. These formulas are nondecreasing in each incoming message and symmetric in them. On each arc e start with M_e^0=−6 when η=+1 and with M_e^0=+6 when η=−1. Pass messages by M_e^(j+1)=Ψ_l(M_e'^j,M_e''^j) where l is the label at the tail. The color at v is C_l applied to its three incoming messages at time N+1, with N=105. All messages are integers between −6 and 6. Thus the labels used by a color lie within N+1 of v. Reversing all Gaussian signs and η reverses all messages and colors almost surely, including at integer ties. The actual rule used is η=+1. The other sign is used only for the calculation.

## Densities and grid bounds

Write φ_s for the centered Gaussian density with standard deviation s and let λ_l(w) be the probability that w+σZ produces label l. Delete the edge under e. The branch on the tail side has its own independent vertex and outgoing arc variables, including Z_e. Given X_rev(e)=y, its labels are determined without Z_e. For a nonnegative function h of finitely many labels on that side define

    D_h(x,y) = E_y[h φ_τ(x−β(X_e'+X_e''))],
    P_h(x,z) = ∫ φ_τ(y−βz) D_h(x,y) dy.

E_y uses the variables of that branch, substituting y for the incoming reverse arc. D_h equals φ_1(x) times the conditional mean given X_e=x and X_rev(e)=y. Both D_1 and P_1 equal φ_1(x). The two branches are independent before these incoming values are substituted. Conditioning on the innovation on each side that gives the specified outgoing value therefore gives

    E[h h_rev] = ∬ D_h(x,y) D_h_rev(y,x) dx dy.

For h = 1{label at u is l} h' h'', with the two factors on the child branches, the corresponding formula is

    D_h(x,y) = ∬ φ_τ(x−β(x'+x'')) λ_l(x'+x''+y)
                    P_h'(x',x''+y) P_h''(x'',x'+y) dx' dx''.

Indeed the two child branches are independent with outgoing values x',x''. Their incoming values are independent normals with variance τ² and respective means β(x''+y) and β(x'+y), using the two remaining fresh arc innovations at u. The vertex innovation produces the λ factor.

For all these integrals each variable can be replaced by a sum on δ times the integers with factor κδ, giving a lower bound. To prove this, let G(r) consist of nonnegative mixtures of exp(−r(x−m)²/2) as a function of x. Translating, summing or integrating with nonnegative weights preserves this class. Products add the precisions by completing squares. As functions of their first argument, D and P lie in G(1/τ²). In the second argument P lies in G(β²/τ²), while λ_l lies in G(1/σ²). Expand an arbitrary finite-label h as a nonnegative sum over configurations. By the vertex identity D belongs in its second argument to G(1/σ²+2β²/τ²). Therefore the integrands in each integration variable separately belong to G(r) with

    r = (1+2β²)/τ² + 1/σ².

For a Gaussian with this precision the ratio of the δ-weighted grid sum to the integral is at most 1+2θ/(1−θ), θ=exp(−2π²/(rδ²)), by Poisson summation. Indeed the two frequencies ±k have combined absolute size at most 2θ^(k²) relative to the constant frequency. Integrate this inequality over the nonnegative mixture. The check verifies κ times this upper bound is at most one. Apply the one-variable estimate successively in a double integral. Using κ² also for a single integral is conservative.

## Finite recurrence

All variables in sums below are on the grid. Use the actual two message processes defined above. Denote the increasing one with η=+1 by L and its decreasing sign reflection with η=−1 by U. Indeed the first update from the constant minimum can only increase messages, and every later update preserves the order by monotonicity of Ψ. Similarly the first update from the constant maximum can only decrease messages. Write M for the applicable one of L,U in each calculation. Let p_k(x,z;m) be the nonnegative table in the program, including its indicated scale factors. Interpret its stored entries as δ p_k. Let

    J_k(x,y;l,a,b) = (κδ)² sum_{x',x''} φ_τ(x−β(x'+x'')) λ_l(x'+x''+y)
                                    p_k(x',x''+y;a) p_k(x'',x'+y;b).

For each x,z and k require sum_m p_k(x,z;m) ≤ φ_1(x). Initially all retained mass is on the correct starting value, with the table indices 0 for −6 and 12 for +6. At each step, for m>−6 require the upper-tail inequality

    sum_{a≥m} p_(k+1)(x,z;a) ≤ κδ sum_y φ_τ(y−βz) sum_{l,a,b with Ψ_l(a,b)≥m} J_k(x,y;l,a,b).

These two requirements are sufficient even with truncation. Specifically for every nonnegative increasing f,

    sum_m p_k(x,z;m) f(m) ≤ P_h(x,z),    h=f(M_e^k).

Also for g(l,a,b) nonnegative and nondecreasing in a,b the sum of J_k times g is at most D_h(x,y), with h=g(l(u),M_e'^k,M_e''^k). The latter follows from the former by the vertex identity and the grid bounds, substituting the inequality first in one child and then in the other. For the former, the mass bound covers constants and the initial step. Decompose f into its value at −6 plus nonnegative multiples of upper-tail indicators. The tail inequality, followed by the J statement with the indicator of Ψ_l≥m and then the single grid estimate for P, proves the inductive step.

### Consecutive rounds for the two orientations

On an edge uv take two triples (l,a,b) and (l′,a′,b′) of labels and off-edge incoming messages at a common time j. Use the lower colors

    C_l(a,b,Ψ_l′(a′,b′)),       C_l′(a′,b′,Ψ_l(a,b)).

For the increasing process set j=N. At either endpoint the two off-edge messages at time N can only be smaller than or equal to their actual values at N+1, while the message from across the edge is exactly the required time-N+1 message. Thus each lower color is at most the actual color. For the decreasing process set j=N+1. Both off-edge messages are exact, and the reversed-edge message computed from the opposite triple is now at time N+2, no greater than the required message at time N+1. This gives the same pointwise comparison for the reflected colors. The actual rule, in both comparisons, uses time N+1. The extra round is used only for a probability bound on the infinite tree.

For a single endpoint u we can use a different time on each side. Use a,b from u at N+1, but a′,b′ from v at N. Then C_l(a,b,Ψ_l′(a′,b′)) is exactly the true color, since its third input is the actual incoming message at N+1. The same statement holds in the decreasing process. This comparison uses no approximation of one time by another.

The indicators of plus at u and of plus at both endpoints are nonnegative and increasing in each of a,b,a′,b′ with labels fixed. In the branch formula for the expectation of these two tests on the lower colors, apply the edge grid bound for the exact triples. Substitute the lower arrays successively for the two factors using the preceding inequality for increasing functions. This gives (κδ)² times the sum over the grid and all triples of J_i(x,y;l,a,b) J_j(y,x;l′,a′,b′) weighted by the tested indicator. The first matrix from sums.c uses (i,j)=(N+1,N) for the one-endpoint test in both runs. The second matrix uses i=j=N for the increasing run or i=j=N+1 for the decreasing run for the joint test. Both runs advance through N+1 and store the penultimate and final tables in previous and last respectively. The first calculation is a lower bound on the plus event and the second orientation bounds the minus event for the same actual rule, by sign reflection.

## Exact arithmetic and implementation

The files check.py, sums.c and tables.h in tree implement the displayed sums. The program check.py encloses π by Machin's formula π=16 arctan(1/5)−4 arctan(1/239) with the alternating-series remainder. Integer square roots of scaled lower and upper endpoints enclose the square roots needed. For exp(−x) it inverts the positive series for exp(x) at x≥0. For x≥0 the Gaussian distribution function is 1/2+φ_1(x) times the series x+x³/3+x⁵/(3·5)+..., with the factor φ_1 multiplying only the series. Differentiation verifies this identity. Symmetry handles negative x and monotonicity gives an enclosure above 8. The helper series rounds down and up separately on scale 2^100. Its remaining sum from the first omitted term is bounded by twice the next upper term once the nonincreasing ratio is at most 1/2. Lower interval masses subtract an upper from a lower endpoint and are clipped at zero. The noise table uses the larger distance over the enclosure of β and rounds downward. The choice of finite bands can only discard nonnegative terms.

The file tables.h supplies dimensions and exact fixed-point operations to sums.c. In compute_inner the common sum s=x'+x''+y gives the child array indices (s,x') and (s,x''). Group by z=x'+x'' using integer convolution for each symmetric message pair, doubling distinct pairs. Multiply by each interior label weight and group by type. Extreme labels ignore both messages, so compute_outer uses the convolution of the two total density arrays. For out-of-range sums define all virtual mass to be at the correct initial value at k=0, and at −6 in later rounds. Only the total is used at these indices, since the omitted interior terms are nonnegative. This preserves the total for the outer calculation and omits only zero or positive interior contributions. Values outside the x range have zero mass. The compute_row operation inserts the Gaussian weight for x given z. The update routine integrates y for each threshold, caps by the rounded-down total density, and differences those increasing cumulative totals, assigning all residual mass to −6. It computes the tables needed for a whole round before overwriting any of their inputs. In the final round a type consists of the outgoing message and the set of opposite messages making the vertex plus. Thus the two endpoint tests are functions of just the two types.

Both the density and δ p arrays have scale 2^35. The label and noise factors use scale 2^63. The latter include κ²δ. All products of two density entries are widened to 64 bits and products involving fixed-point factors use unsigned 128-bit arithmetic before shifting. Every stored message entry is at most the checked density bound below 2^30, so doubling is safe. At scale 2^70 an entire density convolution is bounded by δ/√(2π) times the total δ-weighted standard Gaussian grid mass. This mass is at most 1/κ by the same grid estimate, hence the product is below 1/64 for δ≤1/32 here. All partial sums in a type convolution are bounded by this total, as the label masses sum to at most one. The row sums and integrated tails are at most δφ_1(x)<1/64 by the recurrence proof for constant one. Thus the positive 64-bit accumulations fit. In the last combination, each 64-by-64 product uses 128 bits and is shifted down by 64, then the sum is shifted by 14. This changes scale 2^140 to 2^62. The number of grid pairs is below 2^24, so the accumulator fits in 128 bits. The final scale also fits by the edge formula for constant one, or the explicit range assertion. All lost low bits round down. The final κ² factor and both endpoint sums are computed as exact fractions.

With the two η values, the two lower bounds for plus-plus bound the same-sign probability from below by their sum. The lower bounds on plus and on minus give the bias bound. The complete output in tree/expected.txt gives ν≤161403/2000000 and absolute bias B≤87/10000000. These are upper bounds rounded in the conservative direction. For reproduction from the submission directory use

    cd tree
    cc -O3 -march=native sums.c -o /tmp/tree-sums
    cc -O3 -march=native clusters.c -o /tmp/tree-clusters
    python3 -B check.py /tmp/tree-sums /tmp/tree-clusters > /tmp/tree-actual
    diff -u expected.txt /tmp/tree-actual

The finite grid computation may take several minutes. All its inputs are in these files. The proof does not rely on sampled trees or any measured approximations.


## Transfer to a multigraph

Here is the transfer argument of 000143. In each connected component use its universal cover, the cubic tree. A covering is bijective on incident half-edges. The lifts of any one vertex form a single orbit of deck transformations. Indeed matching two such lifts, one extends the correspondence uniquely along paths by matching projected half-edges. This works with parallel edges and loops as well.

Group all independent inputs at a vertex as one block. Start at each lift with its color indicator. For each graph vertex w in order, integrate the indicators at all lifts over the blocks at all lifts of w, obtaining conditional means p(v). Replace every indicator by 1{U_w < p(v)} using the same independent uniform U_w for every lift v. Conditional means are preserved. Conditional disagreement along any lifted edge uv becomes |p(u)−p(v)|, at most the previous conditional expected disagreement. Thus all vertex marginals are preserved and edge disagreements do not increase. Here is the full equivariance induction. A deck transformation g permutes the entire lifted family X of still unprocessed blocks, preserving each fiber and acting on the local incident arcs as well. It fixes every graph uniform U. At step i, for every lift w the indicator F_i satisfies

    F_i(gw; gX,U) = F_i(w; X,U).

Initially this follows from tree equivariance, including the pulled-back vertex marks. Use pointwise definitions by integrating bounded functions on their finite dependency sets. Suppose the identity holds before processing the fiber of a vertex v. Denote that fiber’s random variables by Y and all remaining lifted randomness by Z. Holding Z,U fixed, integration over Y alone gives

    p(gw; gZ,U) = ∫ F_i(gw; Y,gZ,U) dμ(Y)
                = ∫ F_i(gw; gY,gZ,U) dμ(Y)
                = ∫ F_i(w; Y,Z,U) dμ(Y)
                = p(w; Z,U).

The substitution uses product-measure invariance under the permutation of this fiber. Thresholding both sides by the same U_v gives the induction step. The conditional probabilities at two lifts with the same unpermuted remaining Z may differ during the process. Equality on a fiber follows at the very end, since all X have then been integrated out. Transitivity on the lifts therefore defines the indicator downstairs. This argument works jointly for multiple indicators. If two agree on a specified fiber initially then their conditional means there agree at each lift individually, so they continue to agree there through the common thresholds.

One can equivalently take these identities almost surely. In that formulation choose a deck transformation for each ordered pair of lifts in each fiber, a countable collection. Apply Fubini at each integration step and intersect the resulting probability-one events over the countably many chosen maps and lifts. For concreteness the Gaussian inputs at a lift on its outgoing arcs can be indexed by projected half-edge, including the two distinct halves of a loop.

Locality is preserved at every step. Take all U_v in (0,1). Each initial indicator uses only lifted blocks within the specified radius. If none lies in the fiber being processed, the indicator integrates to itself, either zero or one, so thresholding leaves it unchanged. Otherwise the projected distance to the new graph uniform is within the radius. In either case no additional lifted block enters. Induction proves the required locality downstairs. For the two regions we apply this construction to positive membership and negative nonmembership with the same uniforms, as in stars.md.

## Radius and matching

Use L=228 and τ=1/8 in the spectral appendix below. The labels needed for two colors on an edge have diameter at most 2·106+1 < L, so the joint Gaussian law is identical in the exact local realization. The radius for each color is at most 261+106 = 367. See stars.md for the additional radius for deciding the moved regions prior to transfer.

# Exact local realization of the Gaussian field

Consider the Gaussian arc field of note 000216 on the infinite cubic tree. Let 1/√2 < t < 1, a = t/√2 and tau² = 1−t². Write X_e for the arc variable obtained by summing independent standard Gaussian arc innovations at levels j ≥ 0, with coefficient tau a^j on each of the 2^j incoming arcs at level j, including e at level zero. Write Y_v for the sum of the three incoming X variables at v, plus an independent standard Gaussian at v multiplied by sigma. Here we prove an exact finite-radius representation of every bounded-diameter marginal. In particular there is no tail error to charge to an edge probability.

Take τ = 1/8, t = √(1−τ²), h = 6, n = 38, N = 87, L = hn = 228 and b₀ = hN/2 = 261. Here h is an even stride, n is a polynomial index, and the letters of this lemma are local. The positivity and covariance identities below refer only to these exact numerical choices. For any vertex set of diameter less than L, the joint law of its Y variables can be reproduced by a single rule of radius b₀ on independent Gaussian inputs on vertices and edges. The same rule works simultaneously for all such sets in the sense of equality of each marginal. There is no requirement that the entire infinite joint law agree.

### Covariance on the tree

Omit the independent vertex noise for now. At distance k the covariance is (k+3)a^k. In fact for two distinct vertices the only common arc innovations are in the branches entering the path joining them from outside. There are two at each endpoint and one at each interior vertex. The contribution of each such branch is a^k times the variance of its entering arc, which equals one by the geometric series. At distance zero the variance is three. This argument uses the infinite geometric series for each branch.

Let A denote the adjacency operator and let S_j have entry one on pairs at distance j and zero elsewhere. Then S_0 = I, S_1 = A, S_2 = A²−3I and S_(j+1) = A S_j − 2 S_(j−1) for j≥2 by counting walks. The spectrum of A lies in [−2√2,2√2]. To see this, orient the tree towards one infinite end, so each vertex has one parent and two children. Bound each edge contribution in a quadratic form by the parent's squared value divided by √2 plus the child's squared value times √2, and sum over the edges for finitely supported vectors.

If x=√2(z+1/z), put U_j = z^j + z^(j−2) + ... + z^(−j) for j≥0 and put U_(−1)=U_(−2)=0. The normalized distance polynomial B_j(x)=2^(−j/2) S_j(x) equals U_j−U_(j−2)/2. Thus B_j is bounded by 2(j+1) on the spectral interval and all series below converge in operator norm. The recurrence gives
     
    sum_{j≥0} a^j S_j(x) = (1−a²)/(1−a x+2a²).

Applying 3+a d/da gives the desired covariance operator W(A), where

    W(x) = (1−2a²) [3(1+a²) − 2a x] / (1 − a x + 2a²)².

### A positive polynomial with the same low-distance coefficients

Let y=t^h and b=2^(−h/2) with h even, and write C(X)=sum c_j X^j over n≤j≤N. Its coefficients are given in units of 10^−10 except at the five free indices, which are set by exact rational elimination to impose

    C(y)=C'(y)=C(b)=0,   C(1/y)=−1,   C'(1/y)=0.

The program checks the resulting identities. Let x=√2(z+1/z). Then Q(x)=1+C(z^h)+C(z^−h) is a polynomial of degree hN with a zero of order at least two at x=√2(t+1/t) because the derivative of x with respect to z is nonzero there. Hence P=WQ is a polynomial of degree hN−1. 

For |z|=1 put 2u−1=Re(z^h). Q is 1+2 sum c_j T_j(2u−1) on 0≤u≤1, with T_j the Chebyshev polynomial. The checker multiplies by 10^12, floors each scaled coefficient, and subtracts 2(N+1), making a pointwise lower bound because |T_j|≤1. It converts the resulting integer power coefficients a_i to Bernstein coefficients of degree N multiplied by N!, using the identity u^i = sum_{j=i}^N binom(j,i)/binom(N,i) B_{j,N}(u). It bisects at 1/2 by de Casteljau subdivision, scaling both halves by 2^N to avoid divisions. All coefficients on the resulting intervals are positive.

For real z with |z|≥1, put s=(h ln |z|)^2. Then Q = 1+2 sum c_j cosh(j√s). The constant coefficient is positive. For m≥1 the coefficients have the signs of the moments Σ c_j j^(2m). The checker verifies a strictly negative prefix followed by strictly positive values through an index d for which c_N N^(2d) exceeds the sum of |c_j|j^(2d) over negative terms. Dividing by N^(2d) proves that dominance persists at every larger index. If m=k is the last negative index, divide the derivative of Q with respect to s by s^(k−1) for s>0. In this expression all negative terms have nonpositive powers and all positive terms have positive powers. It is strictly increasing, begins negative and tends to infinity. Therefore the double zero at |z|=1/t gives the unique minimum, and Q is nonnegative on the entire real axis in x. W has a positive numerator on [−3,3]. At the canceled pole use continuity. Thus P is nonnegative on [−3,3] and has odd degree 2b₀−1.

The inputs are the integers in tree/design.json, including the rational value of τ written as a fraction. The numerical search for this list is immaterial. The exact coefficient, positivity and moment checks run with python3 -B filter.py design.json inside tree. The complete output is in expected-filter.txt. To see the positive degree and the double root directly, the leading coefficient c_N is strictly positive, z^(hN)+z^(−hN) has degree hN in x by the Chebyshev recurrence, and the zero at z=t cancels the squared denominator of W. Its numerator is positive for |x|≤3 because 3(1+a²)−6a=3(1−a)²>0.

To check the covariance coefficients let F(z)=W(√2(z+1/z)) C(z^h). The possible pole at z=t is canceled, and the other pole is outside the closed unit disk. At zero W is O(z), so F is analytic on a neighborhood of the closed disk with expansion sum f_m z^m starting at m=L+1. The coefficients decay geometrically. For |z|=1,

    P(x)−W(x) = sum_{m≥L+1} f_m (z^m+z^(−m)).
    
For m≥1 the bracket equals B_m(x)−sum_{1≤i≤m/2} 2^(−i) B_(m−2i)(x), by the U identity above. At any fixed k<L the B_k coefficient in P−W is therefore

    −2^(k/2) sum_{m congruent to k mod 2} f_m 2^(−m/2) = 0,

since F(1/√2)=F(−1/√2)=0 by C(b)=0 and even h. The absolute operator-norm convergence follows from the polynomial bound on B_m and geometric decay. Thus P(A) agrees with the target at all distances below L, including distance zero.

### Realization by local independent inputs

Every polynomial of odd degree 2b−1 nonnegative on [−3,3] is a sum of terms (3+x)f(x)² and (3−x)h(x)² with degrees of f,h at most b−1. For an elementary proof factor over the reals. The interior roots have even multiplicity. The remaining real linear factors can each be signed to be nonnegative on the interval and hence are nonnegative combinations of 3+x and 3−x. Quadratics from conjugate roots are sums of squares of linear functions. In expanding the product absorb every pair of equal factors 3+x or 3−x into the square. The odd total degree leaves one linear factor in every term and the stated degree bound. The residual scalar is positive by evaluating at an interior nonroot.

For each term use a fresh family of independent standard Gaussian variables Z_uv on directed arcs. The sum over neighbors u of (Z_vu + Z_uv)/√2 gives at v a process with covariance 3I+A. Using the difference instead gives 3I−A. Apply the corresponding polynomial f(A) or h(A) to each vertex process, and add the results. Covariances add to P(A). The construction is centered Gaussian. Restore the independent vertex noise, so the law on every set of diameter less than L matches by equality of covariance. The filters use vertices up to distance b−1 and incident arcs with endpoints at distance at most b=b₀. The construction commutes with all tree automorphisms. We group the independent normals by their tail vertex together with each vertex's noise.
