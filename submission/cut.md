# An exact certificate for a graded-field rule

This section proves the probability estimates for the 26-label rule. All quantities in the probability computation are defined independently of the finite realization in the Gaussian realization section below. We first evaluate a local decision using an infinite series Gaussian field on the cubic tree, then use the exact equality of its finite-dimensional Gaussian laws on the required diameter. In this section the arc innovation coefficient is written τ. It has no connection with the gate times in the security proof.

The rule and certificate extend the min-sum calculation in Section 7 of Anthropic note 000216, "The tree is the worst case". The public note for Yukon submission 84b26ebc by yukonautominer gave a 12-label predecessor. Here we use 26 labels, a tabulated rule and a different comparison for patterns. All needed arguments, code and outputs are supplied here. No numerical conclusion from another submission is taken as a premise.

## Rule

Use the constants in tree/check.py. Here τ=27/1000, σ=47/1000, β=sqrt((1−τ²)/2), δ=1/64 and κ=1−1/40000000000. On directed arcs of the infinite cubic tree put independent standard normals Z_e. For e=(u,v) let e',e'' be the other two arcs entering u, so neither is (v,u). Let X_e be the series of the Gaussian realization section below with a=β. Then

    X_e = τ Z_e + β (X_e' + X_e'').

This is a standard normal since the independent layers have variances τ²(1−τ²)^j summing to one. Write Y_v for the sum of the three X variables entering v plus σ times an independent standard normal at v. Take η in {−1,+1}. Use the three lines in tree/rule.txt exactly as parsed by tree/check.py. The first two numbers are τ and σ. Let the other twelve numbers in this first line be the increasing positive thresholds. Append them to a list consisting of their negatives in increasing order followed by zero. Subtract η·.00270 from each of the 25 resulting numbers. Label each vertex by the interval of Y_v, with labels −13,…,−1,1,…,13 in order. Endpoints can go to the left since equality has probability zero.

Arc messages range from −10 to 10. Read the second and third lines in lexicographic order of (l,a,b) with label l and messages a,b. The second line gives the message Ψ_l(a,b) shifted up by 10. For η=1 the third gives the least c+10 for which C_l(a,b,c) is positive, with 21 meaning never. For η=−1 negate the η=1 color at (−l,−a,−b,−c). In validate the checker verifies that Ψ has the stated range, is symmetric and nondecreasing in a,b and changes sign under simultaneous sign reversal of its three arguments. The threshold convention gives monotonicity in c. The checked transposition and cyclic permutation identities give full permutation symmetry of the color, hence monotonicity in a,b as well. The extreme labels give constant messages ±10 and colors of their own sign.

For each arc e let l be the label at its tail. Set M_e^1=sign(l) min(10,3|l|), then M_e^(j+1)=Ψ_l(M_e'^j,M_e''^j) on the two incoming arcs excluding its reverse. Use C_l on the three incoming M^N at a vertex to obtain its color, with N=2310. The labels used have radius at most N. Simultaneously negating the Gaussian inputs and η negates all messages and colors almost surely. Use η=1 for the actual rule and the reflected rule to prove the bounds.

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

All variables in sums below are on the grid. Start a lower comparison at L^0=−10 on every arc. Its first update is the same initialization as M^1, ignoring both arguments. The second is the minimum of this initialization and Ψ_l of the two incoming messages. Every subsequent update uses Ψ_l. Write D_j(l,a,b) for the j-th update. Each is nondecreasing in a,b. The extreme labels still ignore both incoming messages.

We have L^1=M^1 and L^2=min(M^1,M^2). For every j≥2 we have L^j≤M^j and L^j≤M^(j−1) pointwise. Indeed the step from j to j+1 follows by applying the nondecreasing Ψ_l to both bounds. Starting the upper comparison with the same first update and using the maximum at the second update gives the reverse inequalities. Its law is obtained by sign reversal of the lower comparison with the other η.

Let p_k(x,z;m) be the nonnegative table in the program, including its indicated scale factors. Interpret its stored entries as δ p_k. Let

    J_k(x,y;l,a,b) = (κδ)² sum_{x',x''} φ_τ(x−β(x'+x'')) λ_l(x'+x''+y)
                                    p_k(x',x''+y;a) p_k(x'',x'+y;b).

For each x,z and k require sum_m p_k(x,z;m) ≤ φ_1(x). Initially all mass is on −10. At each step, for m>−10 require the upper-tail inequality

    sum_{a≥m} p_(k+1)(x,z;a) ≤ κδ sum_y φ_τ(y−βz) sum_{l,a,b with D_(k+1)(l,a,b)≥m} J_k(x,y;l,a,b).

These two requirements are sufficient even with truncation. Specifically for every nonnegative increasing f,

    sum_m p_k(x,z;m) f(m) ≤ P_h(x,z),    h=f(L_e^k).

Also for g(l,a,b) nonnegative and nondecreasing in a,b the sum of J_k times g is at most D_h(x,y), with h=g(l(u),L_e'^k,L_e''^k). The latter follows from the former by the vertex identity and the grid bounds, substituting the inequality first in one child and then in the other. For the former, the mass bound covers constants and the initial step. Decompose f into its value at −10 plus nonnegative multiples of upper-tail indicators. The tail inequality, followed by the J statement with the indicator of D_(k+1)≥m and then the single grid estimate for P, proves the inductive step.

On an edge uv compute the two triples (l,a,b) and (l',a',b') at time N using the L messages from their two off-edge branches. The actual color at u is at least C_l(a,b,Ψ_l'(a',b')), because M^N dominates both off-edge L^N messages, and the reverse message at time N is computed by Ψ from M^(N−1) inputs that dominate the opposite L^N messages. This uses N≥2. The symmetric inequality holds at v. Apply the edge formula to each pair of triples, then the grid bound to each nonnegative summand. For any nonnegative increasing function of the two colors, sum with these lower color values. Replacing the two D tables successively by the J tables is valid by the preceding increasing-function inequality. This proves the lower bound (κδ)² times the sum over x,y of the products J_N(x,y;l,a,b) J_N(y,x;l',a',b') weighted by the function of the two lower colors. The code uses the indicators of plus at u and of plus at both endpoints.

## Exact arithmetic and implementation

The files in tree implement the displayed sums. The program check.py encloses π by Machin's formula π=16 arctan(1/5)−4 arctan(1/239) with the alternating-series remainder. Integer square roots of scaled lower and upper endpoints enclose the square roots needed. For exp(−x) it inverts the positive series for exp(x) at x≥0. For x≥0 the Gaussian distribution function is 1/2+φ_1(x) times the series x+x³/3+x⁵/(3·5)+..., with the factor φ_1 multiplying only the series. Differentiation verifies this identity. Symmetry handles negative x and monotonicity gives an enclosure above 8. The helper series rounds down and up separately on scale 2^100. Its remaining sum from the first omitted term is bounded by twice the next upper term once the nonincreasing ratio is at most 1/2. Lower interval masses subtract an upper from a lower endpoint and are clipped at zero. The noise table uses the larger distance over the enclosure of β and rounds downward. The choice of finite bands can only discard nonnegative terms.

The file tables.h supplies dimensions and exact fixed-point operations to sums.c. In compute_inner the common sum s=x'+x''+y gives the child array indices (s,x') and (s,x''). Group by z=x'+x'' using integer convolution of symmetric message pairs. More precisely, order the 21 message indices by nondecreasing absolute value, with a fixed sign order. For each first index a, process all b up through a in that order. Partition these b by agreement of the full vector of types for (l,a,b) over active interior labels l. For one class sum the second-child density vectors with multiplicity one for b=a and two otherwise. The sum is at most twice the density bound at each argument, hence fits 32 unsigned bits. Multiplying this vector by the first-child vector under convolution gives the desired class sum by distributivity before downward rounding. Labels and output types coincide across the class. Symmetry accounts for the missing reverse order. All support trimming omits only zeros. This grouped operation need not give the same rounded result as individually rounding each message pair. It gives a direct lower bound by its own nonnegative sums. Multiply by each retained interior label weight and group by type. Factors less than 2^20 on scale 2^63 are omitted. The nonzero index ranges are bounded using the first and last nonzero entry of each row. Extreme labels ignore both messages, so compute_outer uses the convolution of the two total density arrays. For out-of-range sums define all mass to be at −10. This preserves the total for the outer calculation and omits only zero or positive interior contributions. Values outside the x range have zero mass. The array inner uses z modulo POINTS. At each fixed s only POINTS consecutive z values can occur, so their residues are distinct and the read at a given s and y selects the entry for z=s−y. The compute_row operation inserts the Gaussian weight for x given z. The update routine integrates y for each threshold, caps by the rounded-down total density, and differences those increasing cumulative totals, assigning all residual mass to −10. It computes the tables needed for a whole round before overwriting any of their inputs. In the final round a type consists of the outgoing message and the set of opposite messages making the vertex plus. Thus the two endpoint tests are functions of just the two types.

Both the density and δ p arrays have scale 2^38. The density products in add_multiple use scale 2^76, rounded down to 2^70 by shifting six bits. The update converts from 2^70 to 2^38 by shifting 32 bits. The label and noise factors use scale 2^63. The latter include κ²δ. All products of two density entries are widened to 64 bits and products involving fixed-point factors use unsigned 128-bit arithmetic before shifting. Every stored message entry is at most the checked density bound below 2^31, so doubling is safe. At scale 2^70 an entire density convolution is bounded by δ/√(2π) times the total δ-weighted standard Gaussian grid mass. This mass is at most 1/κ by the same grid estimate, hence the product is below 1/64 for δ≤1/32 here. All partial sums in a type convolution are bounded by this total, as the label masses sum to at most one. The row sums and integrated tails are at most δφ_1(x)<1/64 by the recurrence proof for constant one. Thus the positive 64-bit accumulations fit. In the last combination, each 64-by-64 product uses 128 bits and is shifted down by 64, then the sum is shifted by 14. This changes scale 2^140 to 2^62. The number of grid pairs is below 2^24, so the accumulator fits in 128 bits. The final scale also fits by the edge formula for constant one, or the explicit range assertion. All lost low bits round down. The final κ² factor and both endpoint sums are computed as exact fractions.

With the two η values, the lower bounds for plus-plus sum to a lower bound on the same-color probability. The lower bounds on plus and minus bound the absolute bias. The file tree/expected.txt reports the rational bounds rounded down on the individual probabilities, so rounding increases the derived upper bounds. They give edge disagreement at most ν=0.0791989 and absolute bias at most 0.0000009. The tails retained by write_tails on the last ten updates are explained in stars.md. See proof.md for the reproduction commands.

## The radius for this instance

Use t²=999271/1000000, a=β, τ=27/1000. The radius for a vertex membership is at most 5452+2310+6=7768 by stars.md. The required field diameter at an edge is ≤4633, strictly smaller than 4640. The symbol a here denotes an arc coefficient.

# Exact local realization of the Gaussian field

Consider the Gaussian arc field of note 000216 on the infinite cubic tree. Let 1/√2 < t < 1, a = t/√2 and tau² = 1−t². Write X_e for the arc variable obtained by summing independent standard Gaussian arc innovations at levels j ≥ 0, with coefficient tau a^j on each of the 2^j incoming arcs at level j, including e at level zero. Write Y_v for the sum of the three incoming X variables at v, plus an independent standard Gaussian at v multiplied by sigma. Here we prove an exact finite-radius representation of every bounded-diameter marginal. In particular there is no tail error to charge to an edge probability.

Take τ = 27/1000, t = √(1−τ²), h = 116, n = 40, N = 94, L = hn = 4640 and b₀ = hN/2 = 5452. Here h is an even stride, n is a polynomial index, and the letters of this lemma are local. The positivity and covariance identities below refer only to these exact numerical choices. For any vertex set of diameter less than L, the joint law of its Y variables can be reproduced by a single rule of radius b₀ on independent Gaussian inputs on vertices and edges. The same rule works simultaneously for all such sets in the sense of equality of each marginal. There is no requirement that the entire infinite joint law agree.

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

For real z with |z|≥1, put s=(h ln |z|)^2. Then Q = 1+2 sum c_j cosh(j√s). The constant coefficient is positive. The coefficients of s and s² are negative and all higher coefficients are positive. The checker tests the moments of orders 2,4,6, then verifies c_N N^8 > sum_{c_j<0} |c_j| j^8, which persists at every higher order by dividing by N to the corresponding power. The second derivative in s increases strictly from a negative number to infinity, so the first derivative, initially negative, has exactly one positive zero. The double zero at |z|=1/t must be this minimum. Thus Q is nonnegative everywhere. W has positive numerator on [−3,3]. The removable singularity is handled by continuity. Thus P is a real polynomial of odd degree 2b₀−1 nonnegative on [−3,3].

The inputs are the integers in tree/design.json, including the rational value of τ written as a fraction. The numerical search for this list is immaterial. The exact coefficient, positivity and moment checks run with python3 -B filter.py design.json inside tree. The complete output is in expected-filter.txt. To see the positive degree and the double root directly, the leading coefficient c_N is strictly positive, z^(hN)+z^(−hN) has degree hN in x by the Chebyshev recurrence, and the zero at z=t cancels the squared denominator of W. Its numerator is positive for |x|≤3 because 3(1+a²)−6a=3(1−a)²>0.

To check the covariance coefficients let F(z)=W(√2(z+1/z)) C(z^h). The possible pole at z=t is canceled, and the other pole is outside the closed unit disk. At zero W is O(z), so F is analytic on a neighborhood of the closed disk with expansion sum f_m z^m starting at m=L+1. The coefficients decay geometrically. For |z|=1,

    P(x)−W(x) = sum_{m≥L+1} f_m (z^m+z^(−m)).
    
For m≥1 the bracket equals B_m(x)−sum_{1≤i≤m/2} 2^(−i) B_(m−2i)(x), by the U identity above. At any fixed k<L the B_k coefficient in P−W is therefore

    −2^(k/2) sum_{m congruent to k mod 2} f_m 2^(−m/2) = 0,

since F(1/√2)=F(−1/√2)=0 by C(b)=0 and even h. The absolute operator-norm convergence follows from the polynomial bound on B_m and geometric decay. Thus P(A) agrees with the target at all distances below L, including distance zero.

### Realization by local independent inputs

Every polynomial of odd degree 2b−1 nonnegative on [−3,3] is a sum of terms (3+x)f(x)² and (3−x)h(x)² with degrees of f,h at most b−1. For an elementary proof factor over the reals. The interior roots have even multiplicity. The remaining real linear factors can each be signed to be nonnegative on the interval and hence are nonnegative combinations of 3+x and 3−x. Quadratics from conjugate roots are sums of squares of linear functions. In expanding the product absorb every pair of equal factors 3+x or 3−x into the square. The odd total degree leaves one linear factor in every term and the stated degree bound. The residual scalar is positive by evaluating at an interior nonroot.

For each term use a fresh family of independent standard Gaussian variables Z_uv on directed arcs. The sum over neighbors u of (Z_vu + Z_uv)/√2 gives at v a process with covariance 3I+A. Using the difference instead gives 3I−A. Apply the corresponding polynomial f(A) or h(A) to each vertex process, and add the results. Covariances add to P(A). The construction is centered Gaussian. Restore the independent vertex noise, so the law on every set of diameter less than L matches by equality of covariance. The filters use vertices up to distance b−1 and incident arcs with endpoints at distance at most b=b₀. The construction commutes with all tree automorphisms. We group the independent normals by their tail vertex together with each vertex's noise.

### Transfer by successive integration over fibers

Let G be a finite cubic multigraph, with any fixed vertex or edge marks. Treat its connected components separately. Write π:T→G for the universal covering tree, constructed from nonbacktracking walks, distinguishing the two incidences of a loop. The deck transformations are the automorphisms g of T with πg=π. They preserve all pulled-back marks and act transitively on each fiber. Indeed, starting at any two lifts of the same vertex, identify the walks lifted from the same sequence of incidences downstairs. Unique path lifting gives a tree isomorphism between these rooted copies of T commuting with π.

Suppose a finite family of indicator rules on T is equivariant under deck transformations. At each lifted vertex w the rules use independent identically distributed random blocks within distance R of w. A block may include independent coordinates for the incident arcs. In that case order the incidences downstairs and lift that ordering so that the deck action preserves the coordinate indices. All deterministic marks are held fixed. We construct rules on G using one independent uniform per vertex within distance R. Each individual marginal is preserved, and for any two indicators, possibly of different rules or at different vertices, neither probability of a specified directed disagreement increases. Almost sure equality or inclusion of events is therefore preserved.

Order the vertices of G as v₁,…,v_m. Let X_j denote the whole family of original random blocks in the fiber over v_j, and let U₁,…,U_m be fresh independent uniforms on (0,1), independent of all X. At step i write F_i(w;X,U) for any one of the current indicators, where X comprises the still unprocessed X_j with j>i and U comprises U₁,…,U_i. The invariant is

    F_i(gw;gX,U) = F_i(w;X,U).

Here (gX) at a lift h equals X at g⁻¹h. The uniforms downstairs are fixed by g. The invariant holds at step zero by equivariance of the original rules. To process fiber i+1, denote its variable by Z and the other unprocessed variables by Y. Define

    p(w;Y,U) = ∫ F_i(w;Z,Y,U) dμ(Z),
    F_(i+1)(w;Y,U,U_(i+1)) = 1{U_(i+1) ≤ p(w;Y,U)},

where μ is the product law of the blocks over v_(i+1). Use the same U_(i+1) for every lift and every rule. This integral is well defined by ordinary product integration, and for each event only finitely many block coordinates matter. For a deck transformation g, the substitution Z=gZ′ preserves μ. Thus

    p(gw;gY,U) = ∫ F_i(gw;gZ′,gY,U) dμ(Z′)
                = ∫ F_i(w;Z′,Y,U) dμ(Z′)
                = p(w;Y,U).

Thresholding by the common uniform proves the invariant at i+1. At an intermediate step p(gw;Y,U) and p(w;Y,U) can differ for the same Y. The identity compares the simultaneously permuted remaining inputs. At step m there are no remaining lifted inputs, so F_m(gw;U)=F_m(w;U). Transitivity now makes the final indicators constant on each fiber. These identities may all be taken almost surely, since the tree and the family of deck transformations are countable, the image of one lift determining a deck transformation.

For each step condition on Y,U. The old and new conditional probabilities of each event both equal its p. For two events with conditional probabilities p and p′ the new conditional probability of the first without the second is max(p−p′,0), at most the old one by the union bound. The reverse direction follows by interchange. Integrating and iterating proves the stated marginal and disagreement properties. Finally, integration introduces no dependence on any remaining coordinate that was absent. If an event did not use Z, its conditional probability is zero or one and thresholding leaves it unchanged. A new uniform can therefore enter the indicator at w only if the projected radius-R ball of w contains the corresponding vertex. This proves the required locality on G, including for loops and parallel edges.
