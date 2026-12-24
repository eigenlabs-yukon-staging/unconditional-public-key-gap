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
