# An exact certificate for a graded-field rule

This section proves the probability statement used in paired.md. All quantities in the probability computation are defined independently of the finite realization in spectral.md. We first evaluate a local decision using an infinite series Gaussian field on the cubic tree, then use the exact equality of its finite-dimensional Gaussian laws on the required diameter. In this section the arc innovation coefficient is written τ. It has no connection with the gate times in the security proof.

The rule and certificate extend the min-sum calculation in Section 7 of Anthropic note 000216, "The tree is the worst case". The 12-label choice is based on the public Yukon note for submission 84b26ebc by yukonautominer. All needed arguments, code and outputs are supplied here. No numerical conclusion from another submission is taken as a premise.

## Rule

Use the constants in code/tree/check.py. Here τ=3/64, σ=1/16, β=sqrt((1−τ²)/2), δ=1/35 and κ=1−1/100000000. On directed arcs of the infinite cubic tree put independent standard normals Z_e. For e=(u,v) let e',e'' be the other two arcs entering u, so neither is (v,u). Let X_e be the series of spectral.md with a=β. Then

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

The three files in code/tree implement the displayed sums. The program check.py encloses π by Machin's formula π=16 arctan(1/5)−4 arctan(1/239) with the alternating-series remainder. Integer square roots of scaled lower and upper endpoints enclose the square roots needed. For exp(−x) it inverts the positive series for exp(x) at x≥0. For x≥0 the Gaussian distribution function is 1/2+φ_1(x) times the series x+x³/3+x⁵/(3·5)+..., with the factor φ_1 multiplying only the series. Differentiation verifies this identity. Symmetry handles negative x and monotonicity gives an enclosure above 8. The helper series rounds down and up separately on scale 2^100. Its remaining sum from the first omitted term is bounded by twice the next upper term once the nonincreasing ratio is at most 1/2. Lower interval masses subtract an upper from a lower endpoint and are clipped at zero. The noise table uses the larger distance over the enclosure of β and rounds downward. The choice of finite bands can only discard nonnegative terms.

The file tables.h supplies dimensions and exact fixed-point operations to sums.c. In compute_inner the common sum s=x'+x''+y gives the child array indices (s,x') and (s,x''). Group by z=x'+x'' using integer convolution for each symmetric message pair, doubling distinct pairs. Multiply by each interior label weight and group by type. Extreme labels ignore both messages, so compute_outer uses the convolution of the two total density arrays. For out-of-range sums define all mass to be at −6. This preserves the total for the outer calculation and omits only zero or positive interior contributions. Values outside the x range have zero mass. The compute_row operation inserts the Gaussian weight for x given z. The update routine integrates y for each threshold, caps by the rounded-down total density, and differences those increasing cumulative totals, assigning all residual mass to −6. It computes the tables needed for a whole round before overwriting any of their inputs. In the final round a type consists of the outgoing message and the set of opposite messages making the vertex plus. Thus the two endpoint tests are functions of just the two types.

Both the density and δ p arrays have scale 2^35. The label and noise factors use scale 2^63. The latter include κ²δ. All products of two density entries are widened to 64 bits and products involving fixed-point factors use unsigned 128-bit arithmetic before shifting. Every stored message entry is at most the checked density bound below 2^30, so doubling is safe. At scale 2^70 an entire density convolution is bounded by δ/√(2π) times the total δ-weighted standard Gaussian grid mass. This mass is at most 1/κ by the same grid estimate, hence the product is below 1/64 for δ≤1/32 here. All partial sums in a type convolution are bounded by this total, as the label masses sum to at most one. The row sums and integrated tails are at most δφ_1(x)<1/64 by the recurrence proof for constant one. Thus the positive 64-bit accumulations fit. In the last combination, each 64-by-64 product uses 128 bits and is shifted down by 64, then the sum is shifted by 14. This changes scale 2^140 to 2^62. The number of grid pairs is below 2^24, so the accumulator fits in 128 bits. The final scale also fits by the edge formula for constant one, or the explicit range assertion. All lost low bits round down. The final κ² factor and both endpoint sums are computed as exact fractions.

With the two η values, the two lower bounds for plus-plus bound the same-sign probability from below by their sum. The lower bounds on plus and on minus give the bias bound. The complete output in code/tree/expected.txt gives ν≤797451/10000000 and absolute bias B≤11/2500000. These are upper bounds rounded in the conservative direction. For reproduction from the submission directory use

    cd code/tree
    cc -O3 -march=native sums.c -o /tmp/tree-sums
    python3 -B check.py /tmp/tree-sums > /tmp/tree-actual
    diff -u expected.txt /tmp/tree-actual

The finite grid computation may take several minutes. All its inputs are in these files. The proof does not rely on sampled trees or any measured approximations.
