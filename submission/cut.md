# An exact certificate for a graded-field rule

This section proves the probability statement used in simulation.md. All quantities in the probability computation are defined independently of the finite realization in the spectral appendix. We first evaluate a local decision using an infinite series Gaussian field on the cubic tree, then use the exact equality of its finite-dimensional Gaussian laws on the required diameter. In this section the arc innovation coefficient is written τ. It has no connection with the gate times in the security proof.

The rule and certificate extend the min-sum calculation in Section 7 of Anthropic note 000216, "The tree is the worst case". The 12-label choice is based on the public Yukon note for submission 84b26ebc by yukonautominer. All needed arguments, code and outputs are supplied here. No numerical conclusion from another submission is taken as a premise.

## Rule

Use the constants in tree/check.py. Here τ=3/64, σ=1/16, β=sqrt((1−τ²)/2), δ=1/35 and κ=1−1/100000000. On directed arcs of the infinite cubic tree put independent standard normals Z_e. For e=(u,v) let e',e'' be the other two arcs entering u, so neither is (v,u). Let X_e be the series of the spectral appendix with a=β. Then

    X_e = τ Z_e + β (X_e' + X_e'').

This is a standard normal since the independent layers have variances τ²(1−τ²)^j summing to one. Write Y_v for the sum of the three X variables entering v plus σ times an independent standard normal at v. Take η in {−1,+1}. In increasing order, assign the labels −6,...,−1,1,...,6 to the twelve intervals cut out by the eleven endpoints

    (−166, −143, −118, −90, −57, 0, 57, 90, 118, 143, 166)/64 − η .01754.

An endpoint may be included on its left. Equalities have probability zero. Label a vertex according to Y_v. For label l equal to ±6 set Ψ_l(a,b)=l and C_l(a,b,c)=sign(l). For the other labels set

    Ψ_l(a,b) = min(l₊+a₊+b₊,6) − min((−l)₊+(−a)₊+(−b)₊,6).

Here x₊=max(x,0). The color C_l(a,b,c) is + if at least two of a+Ψ_l(b,c), b+Ψ_l(a,c), c+Ψ_l(a,b) are strictly greater than η/2, and − otherwise. These formulas are nondecreasing in each incoming message and symmetric in them. On each arc e start with M_e^0=0. Pass messages by M_e^(j+1)=Ψ_l(M_e'^j,M_e''^j) where l is the label at the tail. The color at v is C_l applied to its three incoming messages at time N+1, with N=350. All messages are integers between −6 and 6. Thus the labels used by a color lie within N+1 of v. Reversing all Gaussian signs and η reverses all messages and colors almost surely, including at integer ties. The actual rule used is η=+1. The other sign is used only for the calculation.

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

All variables in sums below are on the grid. Start with a lower comparison message L_e^0=−6, and use the same recursion as for M. Then L_e^k ≤ M_e^j for every j≥k by induction. Let p_k(x,z;m) be the nonnegative table in the program, including its indicated scale factors. Interpret its stored entries as δ p_k. Let

    J_k(x,y;l,a,b) = (κδ)² sum_{x',x''} φ_τ(x−β(x'+x'')) λ_l(x'+x''+y)
                                    p_k(x',x''+y;a) p_k(x'',x'+y;b).

For each x,z and k require sum_m p_k(x,z;m) ≤ φ_1(x). Initially all mass is on −6. At each step, for m>−6 require the upper-tail inequality

    sum_{a≥m} p_(k+1)(x,z;a) ≤ κδ sum_y φ_τ(y−βz) sum_{l,a,b with Ψ_l(a,b)≥m} J_k(x,y;l,a,b).

These two requirements are sufficient even with truncation. Specifically for every nonnegative increasing f,

    sum_m p_k(x,z;m) f(m) ≤ P_h(x,z),    h=f(L_e^k).

Also for g(l,a,b) nonnegative and nondecreasing in a,b the sum of J_k times g is at most D_h(x,y), with h=g(l(u),L_e'^k,L_e''^k). The latter follows from the former by the vertex identity and the grid bounds, substituting the inequality first in one child and then in the other. For the former, the mass bound covers constants and the initial step. Decompose f into its value at −6 plus nonnegative multiples of upper-tail indicators. The tail inequality, followed by the J statement with the indicator of Ψ_l≥m and then the single grid estimate for P, proves the inductive step.

On an edge uv compute the two triples (l,a,b) and (l',a',b') at time N using the L messages from their two off-edge branches. The actual color at u is at least C_l(a,b,Ψ_l'(a',b')), since its incoming messages dominate the two L^N messages and the reverse L^(N+1) message. The symmetric inequality holds at v. For each pair of triples the probability is bounded below by the edge grid integral with the corresponding D entries. For any nonnegative increasing function of the two colors, sum with these lower color values. Replacing the two D tables successively by the J tables is valid by the preceding increasing-function inequality. This proves the lower bound (κδ)² times the sum over x,y of the products J_N(x,y;l,a,b) J_N(y,x;l',a',b') weighted by the function of the two lower colors. The code uses the indicators of plus at u and of plus at both endpoints.

## Exact arithmetic and implementation

The three files in tree implement the displayed sums. The program check.py encloses π by Machin's formula π=16 arctan(1/5)−4 arctan(1/239) with the alternating-series remainder. Integer square roots of scaled lower and upper endpoints enclose the square roots needed. For exp(−x) it inverts the positive series for exp(x) at x≥0. For x≥0 the Gaussian distribution function is 1/2+φ_1(x) times the series x+x³/3+x⁵/(3·5)+..., with the factor φ_1 multiplying only the series. Differentiation verifies this identity. Symmetry handles negative x and monotonicity gives an enclosure above 8. The helper series rounds down and up separately on scale 2^100. Its remaining sum from the first omitted term is bounded by twice the next upper term once the nonincreasing ratio is at most 1/2. Lower interval masses subtract an upper from a lower endpoint and are clipped at zero. The noise table uses the larger distance over the enclosure of β and rounds downward. The choice of finite bands can only discard nonnegative terms.

The file tables.h supplies dimensions and exact fixed-point operations to sums.c. In compute_inner the common sum s=x'+x''+y gives the child array indices (s,x') and (s,x''). Group by z=x'+x'' using integer convolution for each symmetric message pair, doubling distinct pairs. Multiply by each interior label weight and group by type. Extreme labels ignore both messages, so compute_outer uses the convolution of the two total density arrays. For out-of-range sums define all mass to be at −6. This preserves the total for the outer calculation and omits only zero or positive interior contributions. Values outside the x range have zero mass. The compute_row operation inserts the Gaussian weight for x given z. The update routine integrates y for each threshold, caps by the rounded-down total density, and differences those increasing cumulative totals, assigning all residual mass to −6. It computes the tables needed for a whole round before overwriting any of their inputs. In the final round a type consists of the outgoing message and the set of opposite messages making the vertex plus. Thus the two endpoint tests are functions of just the two types.

Both the density and δ p arrays have scale 2^35. The label and noise factors use scale 2^63. The latter include κ²δ. All products of two density entries are widened to 64 bits and products involving fixed-point factors use unsigned 128-bit arithmetic before shifting. Every stored message entry is at most the checked density bound below 2^30, so doubling is safe. At scale 2^70 an entire density convolution is bounded by δ/√(2π) times the total δ-weighted standard Gaussian grid mass. This mass is at most 1/κ by the same grid estimate, hence the product is below 1/64 for δ≤1/32 here. All partial sums in a type convolution are bounded by this total, as the label masses sum to at most one. The row sums and integrated tails are at most δφ_1(x)<1/64 by the recurrence proof for constant one. Thus the positive 64-bit accumulations fit. In the last combination, each 64-by-64 product uses 128 bits and is shifted down by 64, then the sum is shifted by 14. This changes scale 2^140 to 2^62. The number of grid pairs is below 2^24, so the accumulator fits in 128 bits. The final scale also fits by the edge formula for constant one, or the explicit range assertion. All lost low bits round down. The final κ² factor and both endpoint sums are computed as exact fractions.

With the two η values, the two lower bounds for plus-plus bound the same-sign probability from below by their sum. The lower bounds on plus and on minus give the bias bound. The complete output in tree/expected.txt gives ν≤797451/10000000 and absolute bias B≤11/2500000. These are upper bounds rounded in the conservative direction. For reproduction from the submission directory use

    cd tree
    cc -O3 -march=native sums.c -o /tmp/tree-sums
    python3 -B check.py /tmp/tree-sums > /tmp/tree-actual
    diff -u expected.txt /tmp/tree-actual

The finite grid computation may take several minutes. All its inputs are in these files. The proof does not rely on sampled trees or any measured approximations.


## Transfer to a multigraph

Here is the transfer argument of 000143. In each connected component use its universal cover, the cubic tree. A covering is bijective on incident half-edges. The lifts of any one vertex form a single orbit of deck transformations. Indeed matching two such lifts, one extends the correspondence uniquely along paths by matching projected half-edges. This works with parallel edges and loops as well.

Group all independent inputs at a vertex as one block. Start at each lift with its color indicator. For each graph vertex w in order, integrate the indicators at all lifts over the blocks at all lifts of w, obtaining conditional means p(v). Replace every indicator by 1{U_w < p(v)} using the same independent uniform U_w for every lift v. Conditional means are preserved. Conditional disagreement along any lifted edge uv becomes |p(u)−p(v)|, at most the previous conditional expected disagreement. Thus all vertex marginals are preserved and edge disagreements do not increase. The construction commutes with deck transformations since the integrated blocks are identically distributed at lifts of the same vertex. After all steps only graph uniforms remain, so all lifts of a vertex agree. No variable at distance beyond the original radius can enter, since resampling a block outside the dependencies of an indicator leaves that indicator unchanged.

## Radius and matching

Use L=880 and tau=3/64 in the spectral appendix. The inequality t^L ≤ 19/50 is verified by raising the rational 1−tau² to L/2. The two neighborhoods needed for an edge use labels at distance at most 2·351+1 < L from one another. Their joint Gaussian law is therefore identical in the exact local realization. The radius for each resulting color is at most 5L/2+351 = 2551, with all independent inputs grouped by vertex as in that lemma. This is the radius used after transfer.


# Exact local realization of the Gaussian field

Consider the Gaussian arc field of note 000216 on the infinite cubic tree. Let 1/√2 < t < 1, a = t/√2 and tau² = 1−t². Write X_e for the arc variable obtained by summing independent standard Gaussian arc innovations at levels j ≥ 0, with coefficient tau a^j on each of the 2^j incoming arcs at level j, including e at level zero. Write Y_v for the sum of the three incoming X variables at v, plus an independent standard Gaussian at v multiplied by sigma. Here we prove an exact finite-radius representation of every bounded-diameter marginal. In particular there is no tail error to charge to an edge probability.

Let L be even, L ≥ 8, t^L ≤ 19/50. For any vertex set of diameter less than L, the joint law of its Y variables can be reproduced by a single rule of radius 5L/2 on independent Gaussian inputs on vertices and edges. The same rule works simultaneously for all such sets in the sense of equality of each marginal. There is no requirement that the entire infinite joint law agree.

### Covariance on the tree

Omit the independent vertex noise for now. At distance k the covariance is (k+3)a^k. In fact for two distinct vertices the only common arc innovations are in the branches entering the path joining them from outside. There are two at each endpoint and one at each interior vertex. The contribution of each such branch is a^k times the variance of its entering arc, which equals one by the geometric series. At distance zero the variance is three. This argument uses the infinite geometric series for each branch.

Let A denote the adjacency operator and let S_j have entry one on pairs at distance j and zero elsewhere. Then S_0 = I, S_1 = A, S_2 = A²−3I and S_(j+1) = A S_j − 2 S_(j−1) for j≥2 by counting walks. The spectrum of A lies in [−2√2,2√2]. To see this, orient the tree towards one infinite end, so each vertex has one parent and two children. Bound each edge contribution in a quadratic form by the parent's squared value divided by √2 plus the child's squared value times √2, and sum over the edges for finitely supported vectors.

If x=√2(z+1/z), put U_j = z^j + z^(j−2) + ... + z^(−j) for j≥0 and put U_(−1)=U_(−2)=0. The normalized distance polynomial B_j(x)=2^(−j/2) S_j(x) equals U_j−U_(j−2)/2. Thus B_j is bounded by 2(j+1) on the spectral interval and all series below converge in operator norm. The recurrence gives
     
    sum_{j≥0} a^j S_j(x) = (1−a²)/(1−a x+2a²).

Applying 3+a d/da gives the desired covariance operator W(A), where

    W(x) = (1−2a²) [3(1+a²) − 2a x] / (1 − a x + 2a²)².

### A positive polynomial with the same low-distance coefficients

Set T=t^L, B=2^(−L/2), R=1/T, and define

    g(y) = y (y−T)² (y−B) / [R (R−T)² (R−B)],
    u = 1 + 2/(1−T²) + 1/(1−BT),
    C(y) = [u(Ty−1) − 1] g(y),
    Q(x) = 1 + C(z^L) + C(z^(−L)),       x = √2(z+1/z).

In this application t>1/√2, which we assume in what follows. Symmetry in z and 1/z makes Q a real polynomial of degree 5L. We have C(T)=C'(T)=C(B)=0, C(R)=−1, C'(R)=0, since g(R)=1 and R g'(R)=u. Hence Q vanishes to order at least two where 1−a x+2a²=0, using z=t and dx/dz nonzero there. It follows that P=WQ is a polynomial of degree 5L−1.

We check that P is nonnegative on the full interval [−3,3]. The numerator of W is positive there. For |z|=1 we have

    |C(z^L)| ≤ (1+u(1+T)) T^4 (1+B) / [(1−T)²(1−BT)] < 1/2.

Indeed substituting T=19/50, B=1/16 in this increasing expression gives the strict bound. For real |z|≥1 set y=z^L≥1 and w=Ty−1. The four factors of g(y) are 1+αw with α equal to 1, 1/(1−T²) twice, and 1/(1−BT). They are nonnegative and the sum of the α values is u. Repeatedly using (1−(p+q)w)(1+qw) ≤ 1−pw for p,q nonnegative, and multiplying by the remaining nonnegative factors, gives

    (1−uw)g(y) ≤ (1−w)(1+w).

Consequently 1+C(y)≥w². In the reciprocal term, |1/y−T|=|w|/y and |1/y−B|≤1. Thus

    |C(1/y)| ≤ (1+u) T^4 w² / [(1−T²)²(1−BT)] ≤ w².

These cases cover the entire interval. Positivity extends over the removable singularity by continuity.

To check the covariance coefficients let F(z)=W(√2(z+1/z)) C(z^L). The possible pole at z=t is canceled, and the other pole is outside the closed unit disk. At zero W is O(z), so F is analytic on a neighborhood of the closed disk with expansion sum f_m z^m starting at m=L+1. The coefficients decay geometrically. For |z|=1,

    P(x)−W(x) = sum_{m≥L+1} f_m (z^m+z^(−m)).
    
For m≥1 the bracket equals B_m(x)−sum_{1≤i≤m/2} 2^(−i) B_(m−2i)(x), by the U identity above. At any fixed k<L the B_k coefficient in P−W is therefore

    −2^(k/2) sum_{m congruent to k mod 2} f_m 2^(−m/2) = 0,

since F(1/√2)=F(−1/√2)=0 by C(B)=0 and even L. The absolute operator-norm convergence follows from the polynomial bound on B_m and geometric decay. Thus P(A) agrees with the target at all distances below L, including distance zero.

### Realization by local independent inputs

Every polynomial of odd degree 2b−1 nonnegative on [−3,3] is a sum of terms (3+x)f(x)² and (3−x)h(x)² with degrees of f,h at most b−1. For an elementary proof factor over the reals. The interior roots have even multiplicity. The remaining real linear factors can each be signed to be nonnegative on the interval and hence are nonnegative combinations of 3+x and 3−x. Quadratics from conjugate roots are sums of squares of linear functions. In expanding the product absorb every pair of equal factors 3+x or 3−x into the square. The odd total degree leaves one linear factor in every term and the stated degree bound. The residual scalar is positive by evaluating at an interior nonroot.

For each term use a fresh family of independent standard Gaussian variables Z_uv on directed arcs. The sum over neighbors u of (Z_vu + Z_uv)/√2 gives at v a process with covariance 3I+A. Using the difference instead gives 3I−A. Apply the corresponding polynomial f(A) or h(A) to each vertex process, and add the results. Covariances add to P(A). The construction is centered Gaussian. Restore the independent vertex noise, so the law on every set of diameter less than L matches by equality of covariance. The filters use vertices up to distance b−1 and incident arcs with endpoints at distance at most b=5L/2. The construction commutes with all tree automorphisms. We group the independent normals by their tail vertex together with each vertex's noise.
