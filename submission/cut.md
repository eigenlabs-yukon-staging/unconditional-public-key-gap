# An exact certificate for a graded-field rule

This section proves the probability statement used in simulation.md. All quantities in the probability computation are defined independently of the finite realization in the spectral appendix. We first evaluate a local decision using an infinite series Gaussian field on the cubic tree, then use the exact equality of its finite-dimensional Gaussian laws on the required diameter. In this section the vertex innovation coefficient is written τ. It has no connection with the gate times in the security proof.

The rule and certificate extend the min-sum calculation in Section 7 of Anthropic note 000216, "The tree is the worst case". The 12-label choice is based on the public Yukon note for submission 84b26ebc by yukonautominer. All needed arguments, code and outputs are supplied here. No numerical conclusion from another submission is taken as a premise.

## Rule

Use the constants in tree/check.py. Here τ=1/7, σ=1/16, a=√((1−τ²)/2), δ=1/38 and κ=1−1/100000000. The field X_v is the vertex sum in the next section. Use Y_v=X_v+γZ_v+σE_v, where γ=−0.12, Z_v is the innovation already used in X and E_v is an additional independent standard normal at v. All the E variables are independent of all Z variables. Take η in {−1,+1}. In increasing order, assign the labels −6,...,−1,1,...,6 to the twelve intervals cut out by the eleven endpoints

    (−166, −143, −118, −90, −57, 0, 57, 90, 118, 143, 166)/86 − η .024885.

An endpoint may be included on its left. Equalities have probability zero. Label a vertex according to Y_v. For label l equal to ±6 set Ψ_l(a,b)=l and C_l(a,b,c)=sign(l). For the other labels set

    Ψ_l(a,b) = min(l₊+a₊+b₊,6) − min((−l)₊+(−a)₊+(−b)₊,6).

Here x₊=max(x,0). The color C_l(a,b,c) is + if at least two of a+Ψ_l(b,c), b+Ψ_l(a,c), c+Ψ_l(a,b) are strictly greater than η/2, and − otherwise. These formulas are nondecreasing in each incoming message and symmetric in them. On each arc e start with M_e^0=−6 when η=+1 and with M_e^0=+6 when η=−1. Pass messages by M_e^(j+1)=Ψ_l(M_e'^j,M_e''^j) where l is the label at the tail. The color at v is C_l applied to its three incoming messages at time N+1, with N=102. All messages are integers between −6 and 6. Thus the labels used by a color lie within N+1 of v. Reversing all Gaussian signs and η reverses all messages and colors almost surely, including at integer ties. The actual rule used is η=+1. The other sign is used only for the calculation.

## Branch densities and the grid

Use one independent standard normal Z_u per vertex u. Set a=√((1−τ²)/2), c²=3τ²/(1+a²), s²=3(1−a²)²/(1+a²) with c,s positive. Define

    X_u = c Σ_z a^{dist(u,z)} Z_z.

The sum converges in mean square by the geometric series, with variance three. For the orientation u→v let W_uv be τ times the corresponding weighted sum restricted to the u component after deleting uv, measured from u. Then W_uv has variance one. It satisfies W_uv=τZ_u+a(W₁+W₂), with W₁,W₂ the two independent child summaries, also independent of Z_u. Write x=X_u and y=X_v. The two independent summaries at an edge satisfy

    x−ay=s W_uv,   y−ax=s W_vu.

Indeed the contribution from the v component to X_u is exactly a times that component's contribution to X_v, and s=c(1−a²)/τ. Thus the joint edge density is (1−a²)φ_s(x−ay)φ_s(y−ax), where φ_s is the centered normal density of standard deviation s. Conditional on x,y the two sets of innovations are independent since the two summary constraints are separate. Within each side all X values are recovered recursively from the corresponding summaries and the supplied parent value.

For a function h of finitely many labels in the u component write

    D_h(x,y)=φ_s(x−ay) E[h | X_u=x, X_v=y].

Take the Gaussian conditional version for all x,y. Write λ_l(x) for the probability that adding independent normal noise of standard deviation σ to x gives label l. A test of the form h=1{label at u is l} h₁ h₂ with tests on the two child branches satisfies

    R=(1+2a²)x−a(y+z+w),    L₀=sτ,
    D_h(x,y)=∫∫ λ_l(x+γR/L₀) φ_(L₀)(R) D_{h₁}(z,x) D_{h₂}(w,x) dz dw.

In fact z=ax+sW₁ and w=ax+sW₂ are the two child values. Conditional on the summary at u, the density of the two child summaries is the product of their standard normal densities times the conditional likelihood of the summary at u, divided by its own standard normal density. In these coordinates the residual equals sτZ_u, and the denominator cancels the prefactor of D_h. The residual therefore fixes Z_u=R/L₀, leaving only the independent noise E_u in the label. This proves the identity. At an edge the expectation of a product of two such branch functions is

    (1−a²)∫∫ D_h(x,y) D_g(y,x) dx dy.

For nonnegative finite-label tests, the exact densities are nonnegative mixtures of Gaussians in either coordinate separately. In the second coordinate use precision r₂=a²/L₀²+(γa/L₀)²/σ². In the first use r₁=2r₂+(1+2a²)²/L₀²+(1+γ(1+2a²)/L₀)²/σ². The two child tables contribute 2r₂ and the last two terms come from the residual and label respectively. To verify this, the base case is φ_s(x−ay). One can raise a precision by mixing translates of the narrower Gaussian by a Gaussian of the difference variance. At a vertex expand over label configurations. Each λ_l is itself a mixture of precision 1/σ². The other factors in the vertex identity multiply their Gaussian precisions by the square of the scalar coefficient of the argument. Multiplication adds precisions by completing squares, and nonnegative integration preserves the mixture. This proves both statements by induction. Consequently, for each integration variable in the two identities one can use precision

    r=r₁+r₂=((1+2a²)²+3a²)/L₀²+((1+γ(1+2a²)/L₀)²+3(γa/L₀)²)/σ².

Poisson summation bounds the δ-weighted sum on the integer grid of spacing δ for a Gaussian of this precision by 1+2θ/(1−θ) times the integral, with θ=exp(−2π²/(rδ²)). Indeed the two frequencies ±k give absolute relative contribution at most 2θ^(k²). Integrate over the mixture and apply the bound successively to each variable. The checker verifies κ times the ratio bound is at most one.

## Finite recurrence

For the process M at sign η let p_k(x,y;m) be the table of message masses in density units at grid points x,y. It has total mass at most φ_s(x−ay), with all mass initially at the correct starting message. Define

    J_k(x,y;l,i,j)=(κδ)² Σ_{z,w} λ_l(x+γR/L₀) φ_(L₀)(R) p_k(z,x;i) p_k(w,x;j).

When |x|>4 use a shortcut in the message and terminal calculations. Given x,y, normal regression on the u summary gives Z_u conditional mean τ(x−ay)/s and variance 1−τ². Thus Y_u has mean x+γτ(x−ay)/s and variance σ²+γ²(1−τ²). Since |y|≤10 and |γ|τ<s, the mean times sign(x) is at least 4−|γ|τ(4+10a)/s. The precision routine verifies that this exceeds the largest positive endpoint at either orientation by at least eight conditional standard deviations. Hence the extreme label of the corresponding sign has probability at least 1−2^−43 by the CDF check. On these rows use only this pinned label with mass (1−2^−43)φ_s(x−ay) on a single pair of child messages, and omit all other terms. The outgoing message and color at this label ignore their children. At |x|≤4 use the displayed sum for all labels. For every threshold above the minimum, require the upper tail of p_(k+1) to be no more than the sum of J_k over triples whose update Ψ is at least the threshold. These statements allow omissions of nonnegative terms and downward rounding. At the minimum use only the total-mass constraint.

For each nonnegative increasing f, Σ_m p_k(x,y;m) f(m) ≤ D_{f(M^k)}(x,y). This is true initially. For the step first use the grid bound for the exact branch functions representing a threshold event on the outgoing message. At fixed label, the threshold indicator increases in both incoming messages. Substitute the two child table bounds successively, keeping the other message fixed when doing each substitution. This proves the upper-tail bounds for the next step. The constant term uses the total mass, and every nonnegative increasing f is a nonnegative combination of these tests. This induction also applies to any test on a terminal triple increasing in both child messages at fixed label and independent of them on the pinned labels.

## Consecutive times

At an edge, a triple at time j consists of a label and the two time-j incoming messages other than the one along that edge. It determines the outgoing message at time j+1. For one endpoint color at time N+1 use its triple at N+1 and its neighbor's triple at N. For the joint plus event use the two triples at time N for the increasing process. This lowers the two off-edge inputs at each endpoint while leaving its along-edge input unchanged. For the decreasing process use both triples at N+1, lowering the along-edge input by using its time N+2 value. Thus the latter two events imply the desired joint plus event. The comparison takes place on the infinite process, before passing to the finite realization, which only needs the actual time N+1 colors.

At fixed labels all these tests increase in all four child messages. At the edge use the grid bound on the exact product identity and substitute the two terminal tables as above. This gives the sum of products of the two J tables with arguments exchanged, multiplied by (1−a²)(κδ)² and restricted to the specified test. Each triple is grouped by its outgoing message and the list of along-edge inputs giving plus. These two attributes suffice for every test.

## Exact arithmetic and implementation

The files check.py, sums.c and tables.h in tree implement the displayed sums. The program check.py encloses π by Machin's formula π=16 arctan(1/5)−4 arctan(1/239) with the alternating-series remainder. Integer square roots of scaled lower and upper endpoints enclose the square roots needed. For exp(−x) it inverts the positive series for exp(x) at x≥0. For x≥0 the Gaussian distribution function is 1/2+φ_1(x) times the series x+x³/3+x⁵/(3·5)+..., with the factor φ_1 multiplying only the series. Differentiation verifies this identity. Symmetry handles negative x and monotonicity gives an enclosure above 8. The helper series rounds down and up separately on scale 2^100. Its remaining sum from the first omitted term is bounded by twice the next upper term once the nonincreasing ratio is at most 1/2. Lower interval masses subtract an upper from a lower endpoint and are clipped at zero. 

The kernel routine forms a single table for the product κ²δ λ_l(x+γR/L₀) φ_(L₀)(R) at scale 2^63. Its band indexes y+z+w at fixed x. Omissions only lower the sum. To bound R/L₀ it uses all four combinations of endpoints for a and s. Its magnitude is bounded above by rounding up at scale 2^100 before evaluating the standard normal density. Divide the result by the upper bound for L₀. The CDF arguments use the lower and upper endpoints of the residual range, in that order since γ<0, rounded outwards at scale 2^38. The CDF difference is bounded below by subtracting the upper endpoint at the lower cut from the lower endpoint at the upper cut and clipping at zero. For sign −1 reflect x, the sum index and the label. This uses the very same lower bounds by reflection symmetry. The program computes a rational upper bound on r by enclosing 1+γ(1+2a²)/L₀ before squaring.

For the density δφ_s(x−ay) at scale 2^35 the program uses both bounds. In grid-index units the error in approximating 2^100 a by its floor A is less than one. Consequently the absolute numerator |2^100 x−A y|, enlarged or diminished by |y| and clipped at zero, gives valid bounds for the distance before rescaling. The exponent of the Gaussian is bracketed by multiples of 2^−40. A number below 32 at this precision has at most six base-256 digits after multiplication by 2^40. For each digit separately the program bounds its exponential by the same rational series, rounded outwards at scale 2^100. Multiplication and an outward bound for the normalizing factor give an interval. For a rounded exponent at least 32 the corresponding endpoint uses zero or one unit at scale 2^35, valid since 2^35·exp(−32)<1 and δ/(s√(2π))<1.

The arrays p in sums.c are stored as [parent grid index][message][child grid index] at scale 2^35. The inner rows pair equal-parent slices, convolve the two child indices and sort the terms separately by label and updated type. Unordered pairs of distinct message types count twice by symmetry. The joint kernel table then gives the rows at scale 2^70. The outer shortcut uses the density bound times the pin probability bound directly. Threshold sums are rounded down to scale 2^35 and capped by the lower bound for total density. Consecutive differences give nonnegative table entries. At the minimum message all unused mass up to that lower bound is included. The separate upper tails written to the pattern calculation are capped before that last assignment.

For terminal types, the table uses the rounded row directly. The first matrix of the edge calculation uses J_(N+1) at the tested vertex and J_N opposite. The second uses J_N for both at η=+1 and J_(N+1) for both at η=−1. Products are summed at scale 2^70, rounded down to scale 2^62 and multiplied in Python by (1−a²)κ². All mass sums and products in C are unsigned. Wraparound, truncation or omission of nonnegative terms could only decrease the value in these lower bounds. Tail differences use an exact sum in 128 bits of at most 15 unsigned 64-bit entries, so the capped tails are ordered. The initial and capped densities fit 32 bits, as checked.

With the two η values, the two lower bounds for plus-plus bound the same-sign probability from below by their sum. The lower bounds on plus and on minus give the bias bound. The complete output in tree/expected.txt gives ν≤807323/10000000 and absolute bias B≤27/10000000. These are upper bounds rounded in the conservative direction. For reproduction from the submission directory use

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

Use L=222 and τ=1/7 in the spectral appendix below. The labels needed for two colors on an edge have diameter at most 2·103+1 < L, so the joint Gaussian law is identical in the exact local realization. The radius for each color is at most 219+103 = 322. See stars.md for the additional radius for deciding the moved regions prior to transfer.

# Exact local realization of the Gaussian field

The covariance of X+γZ is realized locally by the spectral construction here. The independent label noises are restored after this construction.

Take τ = 1/7, t = √(1−τ²), h = 6, n = 37, N = 73, L = hn = 222 and b₀ = hN/2 = 219. Here h is an even stride, n is a polynomial index, and the letters of this lemma are local. The positivity and covariance identities below refer only to these exact numerical choices. For any vertex set of diameter less than L, the joint law of its Y variables can be reproduced by a single rule of radius b₀ on independent Gaussian inputs on vertices. The same rule works simultaneously for all such sets in the sense of equality of each marginal. There is no requirement that the entire infinite joint law agree.

### Covariance on the tree

The field before independent label noise is obtained by filtering independent vertex normals with coefficients c a^j at distance j and adding γ at distance zero. The resulting covariance is the square of this symmetric operator.

Let A denote the adjacency operator and let S_j have entry one on pairs at distance j and zero elsewhere. Then S_0 = I, S_1 = A, S_2 = A²−3I and S_(j+1) = A S_j − 2 S_(j−1) for j≥2 by counting walks. The spectrum of A lies in [−2√2,2√2]. To see this, orient the tree towards one infinite end, so each vertex has one parent and two children. Bound each edge contribution in a quadratic form by the parent's squared value divided by √2 plus the child's squared value times √2, and sum over the edges for finitely supported vectors.

If x=√2(z+1/z), put U_j = z^j + z^(j−2) + ... + z^(−j) for j≥0 and put U_(−1)=U_(−2)=0. The normalized distance polynomial B_j(x)=2^(−j/2) S_j(x) equals U_j−U_(j−2)/2. Thus B_j is bounded by 2(j+1) on the spectral interval and all series below converge in operator norm. The recurrence gives
     
    sum_{j≥0} a^j S_j(x) = (1−a²)/(1−a x+2a²).

Multiplying by c, adding γ and squaring gives the required covariance operator W(A), with

    W(x)=(γ+c(1−a²)/(1−ax+2a²))².

### A positive polynomial with the same low-distance coefficients

Let y=t^h and b=2^(−h/2) with h even, and write C(X)=sum c_j X^j over n≤j≤N. Its coefficients are given in units of 10^−10 except at the five free indices, which are set by exact rational elimination to impose

    C(y)=C'(y)=C(b)=0,   C(1/y)=−1,   C'(1/y)=0.

The program checks the resulting identities. Let x=√2(z+1/z). Then Q(x)=1+C(z^h)+C(z^−h) is a polynomial of degree hN with a zero of order at least two at x=√2(t+1/t) because the derivative of x with respect to z is nonzero there. Hence P=WQ is a polynomial of degree hN. 

For |z|=1 put 2u−1=Re(z^h). Q is 1+2 sum c_j T_j(2u−1) on 0≤u≤1, with T_j the Chebyshev polynomial. The checker multiplies by 10^12, floors each scaled coefficient, and subtracts 2(N+1), making a pointwise lower bound because |T_j|≤1. It converts the resulting integer power coefficients a_i to Bernstein coefficients of degree N multiplied by N!, using the identity u^i = sum_{j=i}^N binom(j,i)/binom(N,i) B_{j,N}(u). It bisects at 1/2 by de Casteljau subdivision, scaling both halves by 2^N to avoid divisions. All coefficients on the resulting intervals are positive.

For real z with |z|≥1, put s=(h ln |z|)^2. Then Q = 1+2 sum c_j cosh(j√s). The constant coefficient is positive. For m≥1 the coefficients have the signs of the moments Σ c_j j^(2m). The checker verifies a strictly negative prefix followed by strictly positive values through an index d for which c_N N^(2d) exceeds the sum of |c_j|j^(2d) over negative terms. Dividing by N^(2d) proves that dominance persists at every larger index. If m=k is the last negative index, divide the derivative of Q with respect to s by s^(k−1) for s>0. In this expression all negative terms have nonpositive powers and all positive terms have positive powers. It is strictly increasing, begins negative and tends to infinity. Therefore the double zero at |z|=1/t gives the unique minimum, and Q is nonnegative on the entire real axis in x. W is a square. At its canceled pole use continuity. Thus P is nonnegative on the entire real axis and has even degree 2b₀.

The inputs are the integers in tree/design.json, including the rational value of τ written as a fraction. The numerical search for this list is immaterial. The exact coefficient, positivity and moment checks run with python3 -B filter.py design.json inside tree. The complete output is in expected-filter.txt. To see the positive degree and the double root directly, the leading coefficient c_N is strictly positive, z^(hN)+z^(−hN) has degree hN in x by the Chebyshev recurrence, and the zero at z=t cancels the squared denominator of W. At the pole the numerator is c²(1−a²)²>0. At infinity W tends to γ²>0.

To check the covariance coefficients let F(z)=W(√2(z+1/z)) C(z^h). The possible pole at z=t is canceled, and the other pole is outside the closed unit disk. At zero W is O(1), so F is analytic on a neighborhood of the closed disk with expansion sum f_m z^m supported in m≥L. The coefficients decay geometrically. For |z|=1,

    P(x)−W(x) = sum_{m≥L} f_m (z^m+z^(−m)).
    
For m≥1 the bracket equals B_m(x)−sum_{1≤i≤m/2} 2^(−i) B_(m−2i)(x), by the U identity above. At any fixed k<L the B_k coefficient in P−W is therefore

    −2^(k/2) sum_{m congruent to k mod 2} f_m 2^(−m/2) = 0,

since F(1/√2)=F(−1/√2)=0 by C(b)=0 and even h. The absolute operator-norm convergence follows from the polynomial bound on B_m and geometric decay. Thus P(A) agrees with the target at all distances below L, including distance zero.

### Realization by local independent inputs

By real factorization this nonnegative polynomial P is a sum of squares of polynomials of degrees at most b₀. Indeed, all real roots have even multiplicity. Collect one root from each conjugate pair and half the multiplicity of every real root into one complex polynomial, including the positive square root of the leading coefficient. The squared real and imaginary parts sum to P. Apply each real polynomial in A to a fresh family of independent standard vertex normals and add the two resulting fields. Their covariances sum to P(A). This field is centered Gaussian and, after restoration of the label noise, has the same law as the original field on each vertex set of diameter less than L by equality of covariance matrices. Each polynomial of degree at most b₀ uses a ball of radius at most b₀. The two normals and independent label noise at each vertex form its independent input block. The construction commutes with every tree automorphism.
