# Exact local realization of the Gaussian field

Consider the Gaussian arc field of note 000216 on the infinite cubic tree. Let 1/√2 < t < 1, a = t/√2 and tau² = 1−t². Write X_e for the arc variable obtained by summing independent standard Gaussian arc innovations at levels j ≥ 0, with coefficient tau a^j on each of the 2^j incoming arcs at level j, including e at level zero. Write Y_v for the sum of the three incoming X variables at v, plus an independent standard Gaussian at v multiplied by sigma. Here we prove an exact finite-radius representation of every bounded-diameter marginal. In particular there is no tail error to charge to an edge probability.

Take τ = 1/21, t = √(1−τ²), h = 40, n = 18, N = 79, L = hn = 720 and b₀ = hN/2 = 1580. Here h is an even stride, n is a polynomial index, and the letters of this lemma are local. The positivity and covariance identities below refer only to these exact numerical choices. For any vertex set of diameter less than L, the joint law of its Y variables can be reproduced by a single rule of radius b₀ on independent Gaussian inputs on vertices and edges. The same rule works simultaneously for all such sets in the sense of equality of each marginal. There is no requirement that the entire infinite joint law agree.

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

For real z with |z|≥1, put s=(h log |z|)^2. Then Q = 1+2 sum c_j cosh(j√s). The constant coefficient is positive. The coefficients of s and s² are negative and all higher coefficients are positive. The checker tests the moments of orders 2,4,6, then verifies c_N N^8 > sum_{c_j<0} |c_j| j^8, which persists at every higher order by dividing by N to the corresponding power. The second derivative in s increases strictly from a negative number to infinity, so the first derivative, initially negative, has exactly one positive zero. The double zero at |z|=1/t must be this minimum. Thus Q is nonnegative everywhere. W has positive numerator on [−3,3]. The removable singularity is handled by continuity. Thus P is a real polynomial of odd degree 2b₀−1 nonnegative on [−3,3].

The inputs are the integers in code/tree/design.json, including the rational value of τ written as a fraction. The numerical search for this list is immaterial. The exact coefficient, positivity and moment checks run with python3 -B filter.py design.json inside code/tree. The complete output is in expected-filter.txt. To see the positive degree and the double root directly, the leading coefficient c_N is strictly positive, z^(hN)+z^(−hN) has degree hN in x by the Chebyshev recurrence, and the zero at z=t cancels the squared denominator of W. Its numerator is positive for |x|≤3 because 3(1+a²)−6a=3(1−a)²>0.

To check the covariance coefficients let F(z)=W(√2(z+1/z)) C(z^h). The possible pole at z=t is canceled, and the other pole is outside the closed unit disk. At zero W is O(z), so F is analytic on a neighborhood of the closed disk with expansion sum f_m z^m starting at m=L+1. The coefficients decay geometrically. For |z|=1,

    P(x)−W(x) = sum_{m≥L+1} f_m (z^m+z^(−m)).
    
For m≥1 the bracket equals B_m(x)−sum_{1≤i≤m/2} 2^(−i) B_(m−2i)(x), by the U identity above. At any fixed k<L the B_k coefficient in P−W is therefore

    −2^(k/2) sum_{m congruent to k mod 2} f_m 2^(−m/2) = 0,

since F(1/√2)=F(−1/√2)=0 by C(b)=0 and even h. The absolute operator-norm convergence follows from the polynomial bound on B_m and geometric decay. Thus P(A) agrees with the target at all distances below L, including distance zero.

### Realization by local independent inputs

Every polynomial of odd degree 2b−1 nonnegative on [−3,3] is a sum of terms (3+x)f(x)² and (3−x)h(x)² with degrees of f,h at most b−1. For an elementary proof factor over the reals. The interior roots have even multiplicity. The remaining real linear factors can each be signed to be nonnegative on the interval and hence are nonnegative combinations of 3+x and 3−x. Quadratics from conjugate roots are sums of squares of linear functions. In expanding the product absorb every pair of equal factors 3+x or 3−x into the square. The odd total degree leaves one linear factor in every term and the stated degree bound. The residual scalar is positive by evaluating at an interior nonroot.

For each term use a fresh family of independent standard Gaussian variables Z_uv on directed arcs. The sum over neighbors u of (Z_vu + Z_uv)/√2 gives at v a process with covariance 3I+A. Using the difference instead gives 3I−A. Apply the corresponding polynomial f(A) or h(A) to each vertex process, and add the results. Covariances add to P(A). The construction is centered Gaussian. Restore the independent vertex noise, so the law on every set of diameter less than L matches by equality of covariance. The filters use vertices up to distance b−1 and incident arcs with endpoints at distance at most b=b₀. The construction commutes with all tree automorphisms. We group the independent normals by their tail vertex together with each vertex's noise.
