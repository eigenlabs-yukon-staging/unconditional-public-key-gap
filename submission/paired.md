# Paired-omission key agreement at size 2^2650

I prove the exact gap 647367/500000. Throughout, A=2650 denotes the exponent of the honest budget. We instantiate Construction 8.6 in the reproduction of note 000088 in proof.md. Its historical parameter table, old cut rules and specialized numeric theorems are unnecessary. We use its correctness, extraction, normal form, subfunction, security chain and ideal-to-real arguments. We change its Section 13 coloring proof to the one in transfer.md. The exact field realization is proved in spectral.md, and tree.md proves the probability calculation that determines its use. No externally verified submission is assumed.

## Construction and exact cost

Use the pair (p, Gamma) returned by `instance()` in code/protocol/paired.py. For an explicit circuit construction, call `build(p, Gamma, emit)` in circuit.py with those arguments. All arrays and loops in the circuit description have their mathematical finite meanings, independent of host address-space limits. In particular do not call the default `member` selector for the paper's different instance. The base code uses r = 1286, h = r/2, no auxiliary sums and the coordinate labels 0 through r-1. There is one formula per pair 0 <= i < j < h, in lexicographic order. Its root has two children. The left child combines in a left-associated binary tree the first h coordinates in order except i,j. The right child does the same in the second half except h+i,h+j. Bits at non-root vertices are taken in the order of code_bit in gates.py, with the block's initial bit first. There are F = binomial(h,2) formulas, r-4 leaves per formula, n_and = F(r-5) internal vertices in total and b = 2 n_and + 1 bits per block. Each code bit costs 3 n_and + F gates. The r-4 leaves lie within the allowed interval [2,r-2].

**Injectivity.** For a non-root vertex u, the polynomial Omega_u of Section 10 is the square-free monomial on all the formula's leaves outside the subtree rooted at u. Its support has exactly h-2 elements in one half and strictly fewer in the other. The larger half determines which side contains u by taking the opposite side. The two missing indices on the larger half identify the formula uniquely. We can therefore subtract the support from the known full leaf set to recover the subtree's leaf set. Distinct vertices in one binary tree with two children at every internal node have distinct leaf sets, since they are either disjoint or properly nested. Thus the monomials are distinct, nonconstant and linearly independent as multilinear polynomials over the binary field. The injectivity lemma of Section 10 gives entropy loss Upsilon = 0. This explains the zero default in entropies for the generated block entry. No search for a good code or collision estimate is required.

The interleaving is lambda = 4r, g = c0 = 0, so the internal a is r. The classes are all five-bit strings in increasing order, each with labels 00, 01, 10, 11. Hence K = 128. Use theta = 12, W = A, k1 = 65, d0 = 1, kappa = 0. Each stage has mu = 1, f = 7, eta = A+70, C the smallest power of three at least 2^A. Take w the least number of the form 2 times a nonnegative power of 3 at least A, and m = v the least such number at least max(10A,12w). For each degree d = 2 times 3^t use X^d + X^(d/2) + 1 with the polynomial basis in increasing order. This is the cyclotomic polynomial of index 3^(t+1) and is irreducible over F2. Indeed 4-1 has 3-adic valuation one, and cubing a number congruent to 1 modulo 3 raises the valuation of its difference from 1 by exactly one by the binomial expansion. Thus 4 has order 3^t modulo 3^(t+1) and 2 has order twice that, as its order is even modulo 3. The Frobenius orbit of a primitive root of unity of this index has the full degree d.

Use the affine upper count B(G) of Section 14 obtained by replacing the group-dependent ceilings by their arguments plus one, and take Gamma = floor((2^A - B(0))/(B(1)-B(0))). The exact node counts in the certificate use the original ceilings in `nodes`, including both parties' coins. The check explicitly compares their sum to 2^A, so maximality of Gamma is immaterial. The field argument above and `check_valid` verify the valid-parameters definition in Section 8, including capacity, hash lengths and the gcd condition. The circuit and cost proof of Section 9 and the correctness proof of Lemma 8.7 apply unchanged. Both outputs have 128 bits and agree for every choice of coins, including when a bucket is unsuccessful.

For the generated code, parameters.py uses the product F(r−5) directly for the number of AND vertices. Every tree has r−4 leaves, so this agrees with enumerating the same list. The data/blocks.json file starts empty. Calling instance inserts the explicit paired code into the cached dictionary before constructing Parameters. The same object is used by entropies in check_ranges.py. The entry has no entropy loss by the injectivity argument. The program uses no table of precomputed codes or prior security certificates.

## Security and numerical checks

The stage proof values are χ=5r+20 and ν_stage=2000. Neither is the cut probability ν. The S and S⁺ in transfer.md are S=ceil(258997413/50000000 · q) and S⁺=S+ceil(1/1000000000 · q). The program in code/protocol/paired.py uses these integers, not estimates of their sizes. It tests the exact cost, q' < S ≤ 2^(A+1), S⁺ ≤ 6q and (647367/500000) 2^A ≤ (258997413/50000000) q ≤ S. It verifies the angle parameter by t^L=(1−τ²)^(L/2) with L=880. The two local field neighborhoods have joint diameter at most 2(350+1)+1 < L. The read bound uses the color radius 5L/2+350+1 plus one step for neighboring colors.

The checker substitutes ν=797451/10000000, B=11/2500000, which are the upper bounds proved in tree.md. The security deduction uses the modified criterion proved in transfer.md. Use the entropy and error estimates of Sections 10 to 14 in proof.md. The supplied check_ranges.py retains the arithmetic helpers, validity conditions, advantage and entropy computations for exactly one parameter set. It bounds E_j/q upward, with q the public string length. The positive series for the moment sums in lg_M_above uses the geometric tail bound once the term ratio is at most one half, and rounds its intermediate upper terms up. The Charlier polynomial recurrence in tail rounds the positive denominator sum down. Taking a reciprocal then rounds its bound in the required direction. These are the same estimates as in the proof of the original range checks. The constants and conventions in the additional cut replace the historical cut table.

In criterion all E, y and Ξ quantities in the interval recursion are divided by q. The code starts with y_(K+1)=y_K=0 and rounds each new y_(j−1)/q down on a mesh of 2^−120. It checks monotonicity, the second inequality for possibly empty intervals and the final coverage y_0≥S+0.26q'. The first inequality is true by construction and downward rounding. The last entropy requirement uses the integer difference S⁺−S. The bound from advantage includes the ideal-to-real term twice. These computations imply for every unrestricted circuit below (647367/500000) 2^2650 gates, with full transcript access, success at most 1/2+2^−40 for each fixed key bit and absolute distinguishing advantage at most 2^−40 for the real versus independent uniform 128-bit candidate. The statement includes arbitrary nonuniform circuits, depth and fan-out.

## Reproduction

Run the following from submission/ with Python 3.11 or later with assertions enabled. Only the finite proofs are executed. The full-size circuit is specified by the generator.

    python3 -B code/protocol/paired.py > /tmp/paired-actual
    diff -u code/protocol/expected/paired.txt /tmp/paired-actual
    python3 -B code/subfunctions/check.py > /tmp/sub-actual
    diff -u code/subfunctions/expected-output.txt /tmp/sub-actual
    cd code/tree
    cc -O3 -march=native sums.c -o /tmp/tree-sums
    python3 -B check.py /tmp/tree-sums > /tmp/tree-actual
    diff -u expected.txt /tmp/tree-actual

The output lines for upper and lower bounds state their directions. All calculations use integers or exact fractions with the directed bounds in the proofs. The tree recurrence is a standalone proof calculation and can take several minutes. The declared experiment list is empty as required. All source and output paths are relative to submission/. The appendix below duplicates the new finite programs and data so that their exact definitions appear together with this proof.

## Appendix of computations

### code/protocol/paired.py

```
"""Generate the paired-omission instance and check its two bounds."""
from fractions import Fraction
from itertools import combinations
from math import ceil, comb
from parameters import Parameters, load, nodes, size_bound, transcript_bits
from check_ranges import advantage, check_valid, require

A, R = 2650, 1286
RHO = Fraction("647367/500000")
S0 = Fraction("258997413/50000000")
S1 = Fraction("1/1000000000")
L, rounds = 880, 350
tau = Fraction("3/64")
nu, bias = Fraction("797451/10000000"), Fraction("11/2500000")
c = 3 * nu / 2


class PairedFormulas:
    """In each half omit the same unordered pair of coordinate indices."""
    def __len__(self):
        return comb(R // 2, 2)

    def __iter__(self):
        h = R // 2
        for i, j in combinations(range(h), 2):
            left = [u for u in range(h) if u != i and u != j]
            yield left, [h + u for u in left]


def degree(minimum):
    d = 2
    while d < minimum:
        d *= 3
    return d


def instance():
    require(R % 2 == 0 and R > 32, "paired code dimension")
    # Supply a generated entry to the cached table used by BaseCode and entropies.
    load("blocks.json")[str(R)] = {"sums": [], "formulas": PairedFormulas(), "paired": True}
    w = degree(A)
    m = degree(max(10 * A, 12 * w))
    exponent = 1
    while 3 ** exponent < 2 ** A:
        exponent += 1
    stage = {"sampler_field": [w, w // 2, 0], "mu": 1, "f": 7,
             "m": [m, m // 2], "v": [m, m // 2], "eta": A + 70,
             "log3_C": exponent, "chi": 5 * R + 20, "nu": 2000}
    p = Parameters({"r": R, "lambda": 4 * R, "g": 0, "c0": 0,
                    "classes": [format(i, "05b") for i in range(32)],
                    "theta": 12, "W": A, "k1": 65, "d0": 1, "kappa": 0,
                    "key_bits": 128, "stages": [stage] * 128})
    intercept = size_bound(p, 0)
    slope = size_bound(p, 1) - intercept
    require(slope > 0, "positive affine slope")
    return p, (2 ** A - intercept) // slope


def criterion(p, groups, q, S, Splus):
    from check_ranges import PHI, round_down, entropies, excluded
    require(L % 2 == 0 and L >= 8 and 1 - tau**2 > Fraction(1, 2), "field range")
    require(0 < tau < 1 and (1 - tau**2)**(L // 2) <= Fraction(19, 50), "spectral damping")
    require(L > 2 * (rounds + 1) + 1, "joint ball diameter")
    radius = 5 * L // 2 + rounds + 1
    K = len(p.stages)
    read = 3 * 2**(radius + 1)
    require(K == 128 and 196 * 14 * K * read * 10**18 < q, "all 128 deviations")
    require(0 < c <= Fraction(13,100) and 0 <= bias < Fraction(1,1000), "cut parameters")
    gamma = 4 * c / 3
    phi = PHI * (1 + 2 * bias)
    require(0 < gamma <= Fraction(26,100) * phi <= Fraction(1,5), "time conversion")
    qp = q + p.first_seed_bits
    require(qp < S < Splus <= 6*q and S <= 2**(A+1), "size range")
    delta = [excluded(p,s,groups)[0] for s in p.stages]
    E = entropies(p, groups)
    require(max(delta) <= Fraction(1,20) and max(E) <= Fraction(1,2), "entropy range")
    require((E[-1] - delta[-1]/2)*q <= (1-4*delta[-1])*(Splus-S) and
            0 < 10*(Splus-S) <= q, "extra gates")
    theta = 2*bias*qp + Fraction(q,10**9) + (A+1)
    xi = (q-2*c*(Splus-q)+gamma*(Splus-S)-theta-(A+1)-2)/q
    following, current = 0, 0
    for loss in reversed(E):
        require(2*loss <= xi + gamma*min(following, Fraction(S,q)), "empty interval")
        preceding = round_down(current + (xi + gamma*current - 2*loss)/phi)
        require(preceding >= current, "monotone y")
        following, current = current, preceding
    needed = (S + Fraction(26,100)*qp)/q
    require(current >= needed, "y0 covers circuit")
    print("L, radius, read bound exponent on factor 3", L, radius, radius+1)
    print("upper bounds on edge disagreement and bias", nu, bias)
    print("c, gamma, phi", c, gamma, phi)
    print("upper bound on max E/q in trillionths", ceil(max(E)*10**12))
    print("lower bound on Xi/q in trillionths", xi*10**12//1)
    print("floor of y0/q, ceiling of required value", current//1, ceil(needed))


def main():
    p, groups = instance()
    require(groups > 0, "group count")
    require(p.code.and_gates == comb(R // 2, 2) * (R - 5), "tree count")
    check_valid(p, groups)
    alice, bob = nodes(p, groups)
    require(alice + bob <= 2 ** A, "actual nodes")
    q = p.group_bits * groups
    S = ceil(S0 * q)
    require(RHO * 2 ** A <= S0 * q and q + p.first_seed_bits < S <= 2 ** (A + 1),
            "threshold and logarithm bound")
    require(0 < ceil(S1 * q) <= Fraction(q, 10), "integer increment")
    error = advantage(p, groups)
    require(error <= Fraction(1, 2 ** 40), "advantage")
    criterion(p, groups, q, S, S + ceil(S1 * q))
    print("A r rho", A, R, RHO)
    print("w m log3_C", p.stages[0].w, p.stages[0].m, p.stages[0].data["log3_C"])
    print("formulas inner b", len(p.code.formulas), p.code.and_gates, p.code.b)
    print("groups", groups)
    print("q", q)
    print("transcript bits", transcript_bits(p, groups))
    print("Alice", alice)
    print("Bob", bob)
    print("total", alice + bob)
    print("budget left", 2 ** A - alice - bob)
    print("S", S)
    print("upper bound on error in units of 2^-60", ceil(error * 2 ** 60))
    print("All checks passed.")


if __name__ == "__main__":
    main()
```

### code/protocol/expected/paired.txt

```
L, radius, read bound exponent on factor 3 880 2551 2552
upper bounds on edge disagreement and bias 797451/10000000 11/2500000
c, gamma, phi 2392353/20000000 797451/5000000 1250011/1875000
upper bound on max E/q in trillionths 2
lower bound on Xi/q in trillionths 22954
floor of y0/q, ceiling of required value 120692 6
A r rho 2650 1286 647367/500000
w m log3_C 4374 118098 1672
formulas inner b 206403 264402243 528804487
groups 1156174184313851438249454683383536188655456192026588026886981478790762010597413539816878874091776181208152060536394994882561196225038019768309986597105170838742588726480923608790486010320948826224984825712046922709163663871985438191832918017145793617773098763310639758393019764455970198470651649012616922051096275052069307314962596322785374658063603150813428094797326888375764078162006852379567854
q 134073751553112329888851866821175624409449815445692266391456247669831110973655711783633242935449009449446221521475081960822052750532691056703315556328468796060206281463103424801501278162902602281653235818170615179625141614091288200452364385007638733679926344136251431213239865667981656300240624859143884035178534321382934055089476489992203660406700453554690533060809973040607181377044443214828386422406607244940011295537680069114037912270394232058505989390888288373895961782062779870880312684527451200660573473737623310961932386442344198963081566840879232573301108296806203719950995478024696651623677275729559226425665547823076710024737250457928751907650829967978426428365873740879963094044445793929292446949563567590017651606733651875969510460775885256662277300406612601885079552305451992954699776
transcript bits 134073751553112329888851866821175624409449815445692266391456247669831110973655711783633242935449009449446221521475081960822052750532691056703315556328468796060206281463103424801501278162902602281653235818170615179625141614091288200452364385007638733679926344136251431213239865667981656300240624859143884035178534321382934055089476489992203660406700453554690533060809973040607181377044443214828386804813531055115002199421315507585399382439840657236549058313786361376012490897785901383201676287682938159370900007454970707842706210217458607027768532570344488362007569315251658390779881152490868217804751186673339127725818534750729535146037257463459417595612992488699794436439007081935047659018660015001494691144729589617550690115392605784208414313645223099631487705869596662605459792395890239781883576
Alice 335236715473302016916578241546547834072881945596291829987647329662987019945678883567911043314977800966184501373915184133434584263178034008912956972595147844300211659425672363751533491178316262131914981174751753625875652030485625222933855160843580165460759277746823745367919679810437247876521842980714483908037330547590563502064720897275495894490035210373955410338988811291349392164379553860963639004395748314103564388648712082178718407455039948414877395255012090569113540156350634215419047095034783584080653209235542765378406047722648692067938688703519026723253027307570315469861437430067486033711265512830378839306643738305513506911720545650493704212214490428992015950906479071563539852350083265142928591399895276331168451869213933924956552118113857047941807988075054743988603272725586300470455136
Bob 201162963856804374095844837055641796227485044281106073724530695348471364308812366344546484434949238934647098840276044305288174845063751142393601099317120166977870401004531950194723379562993806346398321122033542872344849145206436902559055151508322789142670743772758804765787548931192423120988942821606747231067632663719488947619508959878949156907344540416893251054302577410310852533463495248498649161692588607850207670757199155511357158953471412131575722908082689193437939961957346599216584717102644137488143512293025474869590163686961440382105474613421474931596205281106705791552543222266341941852879483341959636345740521290443579554768983918984269867240033830848216660075073144407388007804435482677297424721033121023850189576832118430014790801341563535173884703535586100194651592683621094059740136
total 536399679330106391012423078602189630300366989877397903712178025011458384254491249912457527749927039900831600214191228438722759108241785151306558071912268011278082060430204313946256870741310068478313302296785296498220501175692062125492910312351902954603430021519582550133707228741629670997510785802321231139104963211310052449684229857154445051397379750790848661393291388701660244697843049109462288166088336921953772059405911237690075566408511360546453118163094779762551480118307980814635631812137427721568796721528568240247996211409610132450044163316940501654849232588677021261413980652333827975564144996172338475652384259595957086466489529569477974079454524259840232610981552215970927860154518747820226016120928397355018641446046052354971342919455420583115692691610640844183254865409207394530195272
budget left 420523770449125914250738553131525177939636206204163404820581602380118613307908904129988291360633712487569165930689752241784301878025831010062212821558178154447100712575954146216947339354649448243760837223402148443078248264538009580548103846575334100790000432976880023160531138016083231655773279165520536806685866352683411124790974218806740164797527315335804346153031497971172042507872370274058550151352
S 694495096069216510792304220938100406814143099075234779789880268983470717781854810092692513221636388816382513133739403436317580314750027112287900752234583928616360382905872839500577391207703331238321708799702554482828839756165759795091756109006288345233937863236736804035531531129495318264349462320435107197664827647397810052355477888646022764289318906731830041566815094042340078517525767573319106447352730210930405314700751638443940425239061251865494317944910249216740616654022595802929500358473899769096648415889357566152700591389668423739908166395486077638206398378112858516365686311661895657605893279216870545490572273788092991939162277466732241648007597380185705695151822327450855697859743352928356973607534109697304327809586184318374001524347845085207416709878730239628690546926205039419229364
upper bound on error in units of 2^-60 317220
All checks passed.
```

### code/protocol/check_ranges.py

```
"""Exact bounds for Sections 10 to 14, for the instance selected in paired.py."""
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
from math import ceil, floor, gcd, isqrt, log2

from parameters import (Parameters, first_difference, interval, large_parameters, load, member,
                        message_bound, nodes, size_bound, transcript_bits)

PHI = Fraction(2, 3)
LG_E_ABOVE = Fraction("1.4427")
TWO = Fraction(2)
LENGTH_FACTOR = Fraction("1.0001")

def require(condition, name):
    if not condition:
        raise SystemExit("FAILED: " + name)


def round_up(x):
    return Fraction(ceil(x * 2 ** 120), 2 ** 120)


def round_down(x):
    return -round_up(-x)


def sqrt_above(x):
    return Fraction(isqrt(floor(x * 4 ** 120)) + 1, 2 ** 120)


@lru_cache(None)
def exp_below(x):
    """A lower bound for exp(x), where x >= 0."""
    total, term = 0, 2 ** 120
    for k in range(1, 100):
        total, term = total + term, term * x.numerator // (k * x.denominator)
    return Fraction(total, 2 ** 120)


@lru_cache(None)
def tail(sign, nu, x, theta):
    """An upper bound for tail^+ if sign = 1 and for tail^- if sign = -1."""
    scale = nu.denominator * x.denominator
    nu, x = int(nu * scale), int(x * scale)
    previous, current, norm, total = 0, 1, 1, 1  # current = scale^h Psi_h(x)
    for h in range(theta // 2):
        previous, current = current, (nu + h * scale - x) * current - h * nu * scale * previous
        if (-sign) ** (h + 1) * current <= 0:
            return 1
        norm *= (h + 1) * nu * scale
        total += current ** 2 // norm
    return round_up(Fraction(1, total))


@lru_cache(None)
def lg_M_above(r, lam, k0, chi):
    """An upper bound for lg M(k0, chi). Terms are scaled so that the first is 'one'."""
    power = isqrt(isqrt(isqrt(2 ** floor(8 * chi))))  # at most 2^chi
    positions, one = 2 ** r - k0, 2 ** 4096
    total, term, k = 0, one, 0
    # When the loop ends, each further term is at most half of the one before it.
    while (positions - k) * 2 ** (lam + 1) > (k + 1) * power:
        total += term
        growth = 2 ** lam if (k0 + k).bit_count() > 2 else 1
        term = term * (positions - k) * growth // ((k + 1) * power) + 1
        k += 1
    total += 2 * term
    lg_first_term = lam * sum(i.bit_count() > 2 for i in range(k0))
    return lg_first_term + LG_E_ABOVE * round_up(Fraction(total, one) - 1)


def windows(p, stage, groups):
    return ceil(Fraction(groups * stage.buckets_per_group, stage.mu * 2 ** p.kappa))


def is_complete_prefix_code(words):
    return (len(words) >= 2 and set("".join(words)) == {"0", "1"}
            and not any(x.startswith(y) for x, y in permutations(words, 2))
            and sum(TWO ** -len(y) for y in words) == 1)


def check_valid(p, groups):
    """Validity, apart from the base code and the fields (see check_algebra.py)."""
    require(is_complete_prefix_code(p.classes), "classes")
    require(all(len(x) >= len(y) for x, y in zip(p.classes, p.classes[1:])), "order of the classes")
    require(all(is_complete_prefix_code(p.labels[y]) for y in p.classes), "labels")
    require(0 <= p.g < p.r and min(p.c0, p.W, p.kappa, p.k1) >= 0 and p.d0 >= 1, "signs")
    require(p.theta >= 2 and p.theta % 2 == 0 and p.key_bits == 128, "theta and key length")
    require(2 ** p.e_max * groups <= 2 ** p.W, "number of buckets")
    for s in p.stages:
        d = ceil(Fraction(p.lam * 2 ** p.kappa * windows(p, s, groups), s.m))
        require(len(s.label) <= 2, "length of a label")
        require(min(s.mu, s.f, s.m, s.v, Fraction(s.chi), Fraction(s.nu)) > 0, "signs in a stage")
        require(s.w >= max(s.mask_bits, p.W - s.e), "field of the sampler")
        require(s.C >= 3 and d * gcd(2 * s.C // 3, s.m) <= 2 * s.C // 3, "condenser")
        require(s.v + s.output_bits <= s.f * s.m and 0 <= s.eta <= s.m, "hash function")


def advantage(p, groups):
    """An upper bound for eps + 2 eps^id."""
    total = TWO ** -45
    for s in p.stages:
        chi, nu = Fraction(s.chi), Fraction(s.nu)
        overflow = 0
        if s.mu > 1:
            mean = ceil(s.mu * TWO ** (p.kappa - s.e - len(s.label)))
            overflow = windows(p, s, groups) * tail(1, mean, 2 ** p.kappa + 1, p.theta)
        lg_iota = -45 if s is p.stages[-1] else -4
        T = s.f * s.m - s.v + (ceil(Fraction(s.output_bits, s.v)) - 1).bit_length() - 2 - lg_iota
        error = sum(TWO ** -k * tail(-1, nu, (T + k) / chi, p.theta) for k in range(1, 61))
        error += TWO ** -60  # the terms with k > 60
        error += overflow + s.C * (s.f - 1) * TWO ** -s.eta + TWO ** -59
        error += 84 * s.C * TWO ** (T + (s.f - 1) * s.eta - s.f * s.m)
        total += round_up(error + overflow + TWO ** -49)
    return Fraction(17, 16) * total + 2 * TWO ** (p.e_max - p.W - p.k1 - 1) * p.a * groups


def excluded(p, stage, groups):
    """delta_j and an upper bound for Delta_j."""
    mean = 2 ** stage.index // 2
    squares = (0, 1, 2, 12)[stage.index] * 4 ** stage.e * stage.buckets_per_group
    for s in p.stages:
        if s.word in stage.earlier_classes:
            shared = first_difference(s.word, stage.word)
            mean += TWO ** (2 * (shared - s.e) - len(s.label))
            squares += 4 ** shared * s.buckets_per_group
    return mean * TWO ** -p.a, 2 ** p.g * p.row_bits * sqrt_above(18 * squares * groups)


def entropies(p, groups):
    """Upper bounds for the least possible E_j / q."""
    q = groups * p.group_bits
    upsilon = Fraction(load("blocks.json")[str(p.r)].get("upsilon", 0))
    sampled = [(Fraction(groups * s.buckets_per_group, s.mu) + 2 ** p.kappa) * p.row_bits
               for s in p.stages]
    result = []
    for s, sampled_next in zip(p.stages, sampled[1:] + [0]):
        chi, nu = Fraction(s.chi), Fraction(s.nu)
        delta, Delta = excluded(p, s, groups)
        lg_M = lg_M_above(p.r, p.lam, min(2 ** p.r, 2 ** s.index // 2 * 2 ** p.g), chi)
        H = nu * chi * 2 ** (s.mask_bits - p.c0) + q // p.row_bits * lg_M
        H += upsilon * q / p.code.b + 120
        E = H + p.first_seed_bits + 52 + Delta + sampled_next + delta * q / 2
        result.append(round_up(E / q))
    return result
```

### code/protocol/parameters.py

```
"""Parameters of the protocol and the exact number of its nodes (Section 9)."""
import json
from fractions import Fraction
from functools import lru_cache
from math import ceil, comb, isqrt
from pathlib import Path


@lru_cache(None)
def load(name):
    return json.loads((Path(__file__).parent / "data" / name).read_text())


class BaseCode:
    """The linear forms and the formulas that encode a block."""

    def __init__(self, r):
        data = load("blocks.json")[str(r)]
        self.r = r
        self.sums = data["sums"]
        self.formulas = data["formulas"]
        self.forms = [1 << i for i in range(r)]
        for i, j in self.sums:
            self.forms.append(self.forms[i] ^ self.forms[j])
        # For the generated paired code every formula has r-4 leaves.
        if data.get("paired", False):
            self.and_gates = len(self.formulas) * (r-5)
        else:
            self.and_gates = sum(len(left) + len(right) - 1 for left, right in self.formulas)
        self.b = 2 * self.and_gates + 1
        self.gates = 3 * self.and_gates + len(self.formulas)


FOUR_LABELS = ["00", "01", "10", "11"]


class Stage:
    def __init__(self, p, word, index, data):
        self.data = data
        self.word = word    # the class
        self.index = index  # i_j, the number of earlier stages of the class
        self.label = p.labels[word][index]
        self.earlier_classes = p.classes[:p.classes.index(word)]
        self.e = len(word)
        self.buckets_per_group = 2 ** (p.e_max - self.e)
        self.mask_bits = 2 * (p.r + p.c0 + self.e) + len(self.label)
        self.sampler_modulus = sum(1 << i for i in data["sampler_field"])
        self.w = max(data["sampler_field"])
        self.sampler_bits = self.mask_bits + (p.theta - 1) * self.w
        self.mu = data["mu"]
        self.f = data["f"]
        self.m, self.m_middle = data["m"]
        self.v, self.v_middle = data["v"]
        self.eta = data["eta"]
        self.C = 3 ** data["log3_C"]
        self.chi = data.get("chi")  # chi and nu are used only in the analysis
        self.nu = data.get("nu")
        self.offset_bits = None  # set by Parameters
        self.output_bits = None


class Parameters:
    """All parameters except the number of groups."""

    def __init__(self, data):
        self.r = data["r"]
        self.lam = data["lambda"]
        self.g = data["g"]
        self.c0 = data["c0"]
        self.classes = data["classes"]
        self.labels = dict(zip(self.classes, data.get("labels", [FOUR_LABELS] * len(self.classes))))
        self.parents = [y[:-1] for y in self.classes  # the y for which y0 and y1 are classes
                        if y[-1] == "0" and y[:-1] + "1" in self.classes]
        self.theta = data["theta"]
        self.W = data["W"]
        self.k1 = data["k1"]
        self.d0 = data["d0"]
        self.kappa = data["kappa"]
        self.key_bits = data["key_bits"]
        self.code = BaseCode(self.r)
        self.e_max = len(self.classes[0])
        self.a = self.c0 + self.r - self.g
        self.row_bits = self.lam * self.code.b
        self.unit_blocks = self.lam * 2 ** self.g
        self.group_bits = self.row_bits * 2 ** (self.g + self.e_max + self.a)
        names = [(word, i) for word in self.classes for i in range(len(self.labels[word]))]
        self.stages = [Stage(self, *name, stage)
                       for name, stage in zip(names, data["stages"], strict=True)]
        seed_bits = offset_bits = self.key_bits
        for stage in reversed(self.stages):
            stage.output_bits = seed_bits
            stage.offset_bits = offset_bits
            seed_bits = stage.sampler_bits + stage.m + stage.v + offset_bits
            offset_bits = stage.sampler_bits
        self.first_seed_bits = seed_bits


def first_difference(word, other):
    return next(i + 1 for i, (x, y) in enumerate(zip(word, other)) if x != y)


def ball(dimension, weight):
    return sum(comb(dimension, i) for i in range(weight + 1))


def decoder_gates(bits):
    if bits < 2:
        return bits
    return 2 ** bits + decoder_gates((bits + 1) // 2) + decoder_gates(bits // 2)


@lru_cache(None)
def karatsuba(m):
    """kar(m) and rec(m): the number of products, and of gates that recombine them."""
    if m == 1:
        return 1, 0
    low, high = karatsuba((m + 1) // 2), karatsuba(m // 2)
    return 2 * low[0] + high[0] - m % 2, 2 * low[1] + high[1] + 3 * m - 4


def multiplication_gates(m):
    products, recombination = karatsuba(m)
    return 2 * products + recombination + m - 2


def secret_nodes(p):
    """Nodes of Alice and of Bob for the secrets of one bucket."""
    a, r = p.a, p.r
    alice = 2 ** (a + 1) * r + (r + 4) * ball(a, 2) + (4 * r + 2) * (a + 1) + 5 * r
    bob = 2 ** a * r + a + (a + 1) * p.g
    bob += sum((4 * h - 1) * ((p.W + p.k1) // h) + 6 * h * h + 3 * h - 3 for h in range(2, a + 1))
    return alice, bob


def saved_gates(p):
    """Gates that Alice and Bob save in one group at the switches between two classes."""
    pairs = sum(2 ** (p.e_max - len(y) - 1) for y in p.parents)
    return [pairs * p.r * (2 ** p.a - ball(p.a, degree)) for degree in (2, 1)]


def routing_nodes(p, e):
    """Nodes of either party for the switches that are counted for a bucket."""
    return 2 ** (p.a - 1) * e * (4 * p.unit_blocks + 4 * p.r + 2 * e - 1)


def bucket_nodes(p, stage):
    """Nodes of Alice and of Bob for one bucket in one stage."""
    a, r, g, e, blocks = p.a, p.r, p.g, stage.e, p.unit_blocks
    selection = decoder_gates(a - 1) + (2 ** (a + 1) + 1) * (blocks + e)
    selection += g + decoder_gates(g) + 2 ** g + 2 * blocks - p.lam
    messages = stage.mask_bits - p.c0 + 5 * e + 2
    hulls = (0, 4 * a + 2, 14 * a + 4, 24 * a + 8)[stage.index]
    revealed = sum(len(p.labels[y]) * (2 * (a + len(y) - first_difference(y, stage.word)) + 1)
                   for y in stage.earlier_classes)
    common = selection + messages + hulls + revealed
    return (common + r + (2 * a + 3) * len(stage.label),
            common + 3 * a * a + 4 * a - 2 + (2 * a + 3) * g)


def stage_nodes(p, stage, groups, ceiling):
    """Nodes of either party for the masks, the compaction and the hash of a stage."""
    buckets = Fraction(groups * stage.buckets_per_group)
    degree = p.theta.bit_length() - 1
    tables = ceil(Fraction((p.theta - 1) * stage.w, p.d0))
    masks = tables * (2 ** p.d0 + stage.mask_bits * ball(p.W - stage.e, degree))
    masks += degree * stage.mask_bits * groups * stage.buckets_per_group

    lists = 2 ** p.kappa
    length = ceiling(buckets / lists)
    windows = ceiling(buckets / (stage.mu * lists))
    compaction = lists * length * (p.kappa * (2 * p.lam + 3) + p.lam)

    m, v = stage.m, stage.v
    coefficients = ceiling(Fraction(windows * p.lam * lists) / m)
    stride = isqrt(stage.C) + 1
    forms = (coefficients + stage.f) * (karatsuba(m)[0] - m) + 2 * (karatsuba(v)[0] - v)
    evaluation = 2 * coefficients * karatsuba(m)[0] + stage.eta * (2 * m - 2)
    evaluation += (stride - 1 + ceil(Fraction(stage.C, stride))) * multiplication_gates(m)
    evaluation -= stride // 2 * sum(karatsuba(m))
    output = ceil(Fraction(stage.output_bits, v)) * multiplication_gates(v)
    output += stage.output_bits + stage.offset_bits
    return masks + compaction + forms + stage.f * evaluation + output


def nodes(p, groups, ceiling=ceil):
    """The numbers of nodes of Alice and of Bob."""
    per_group = 2 ** (p.a + p.e_max) * (p.unit_blocks * p.code.gates + len(p.code.sums))
    per_group += sum(2 ** (p.e_max - len(y)) * routing_nodes(p, len(y)) for y in p.classes)
    common = groups * per_group + sum(stage_nodes(p, s, groups, ceiling) for s in p.stages)
    alice, bob = (2 ** p.e_max * secret_nodes(p)[party] - saved_gates(p)[party]
                  + sum(s.buckets_per_group * bucket_nodes(p, s)[party] for s in p.stages)
                  for party in (0, 1))
    return groups * (p.group_bits + alice) + p.first_seed_bits + common, groups * bob + common


def size(p, groups):
    return sum(nodes(p, groups))


def size_bound(p, groups):
    """An affine function of the number of groups that is at least the size."""
    return sum(nodes(p, groups, lambda x: x + 1))


def transcript_bits(p, groups):
    messages = sum(s.buckets_per_group * (s.mask_bits - p.c0) for s in p.stages)
    return groups * (p.group_bits + messages) + p.first_seed_bits


def message_bound(p):
    return 1 + sum(2 + 2 * ((s.e + 1) // 2) for s in p.stages)


def large_parameters(log_n):
    """The parameters for 2^log_n <= n < 2^(log_n + 1), where log_n >= 256."""
    degree = 2
    while degree < 16 * log_n:
        degree *= 3
    log3_C = 0
    while 3 ** log3_C < 2 ** log_n:
        log3_C += 1
    field = [degree, degree // 2]
    stage = {"sampler_field": field + [0], "mu": 1, "f": 7, "m": field, "v": field,
             "eta": log_n + 70, "log3_C": log3_C, "chi": 160, "nu": 2 ** 50 * log_n}
    return Parameters({"r": 32, "lambda": 128, "g": 0, "c0": log_n // 3 - 32,
                       "classes": [format(i, "04b") for i in range(16)], "theta": 2,
                       "W": log_n, "k1": 60, "d0": 1, "kappa": 0, "key_bits": 128,
                       "stages": [stage] * 64})


def interval(data):
    """The ends of a range of sizes."""
    return tuple(2 ** x for x in data["lg_range"])


def member(n):
    """The parameters and the number of groups of the protocol of size at most n."""
    if n < 2 ** 43:
        raise ValueError("n must be at least 2^43")
    if n >= 2 ** 256:
        p = large_parameters(n.bit_length() - 1)
    else:
        p = Parameters(next(data for data in load("ranges.json") if n < interval(data)[1]))
    low, high = 1, n
    while low < high:  # the size increases with the number of groups
        middle = (low + high + 1) // 2
        if size(p, middle) <= n:
            low = middle
        else:
            high = middle - 1
    return p, low
```

### code/tree/check.py

```
"""Extended message calculation based on Anthropic note 000216, Section 7.
See tree.md for the proof and input conventions. Use python3 -B check.py ./sums.
"""
import subprocess
import sys

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import ceil, floor, isqrt


# Integer labels. Extreme fields pin the color.
M = 6
LABELS = list(range(-M, 0)) + list(range(1, M+1))
MESSAGES = range(-M, M+1)
DELTA = Fraction(1, 35)
TAU = Fraction("3/64")
SIGMA = Fraction("1/16")
THRESHOLDS = tuple(Fraction(i,64) for i in (57, 90, 118, 143, 166))
SHIFT = Fraction(".01754")
KAPPA = 1 - Fraction("1/100000000")
ROUNDS = 350
MAX_X = 193
BAND = 23
ONE = 2**100


def psi(l, a, b):
    if abs(l) == M:
        return l
    return (min(max(l, 0) + max(a, 0) + max(b, 0), M)
            - min(max(-l, 0) + max(-a, 0) + max(-b, 0), M))


def is_plus(eta, label, a, b, c):
    if abs(label) == M:
        return label > 0
    sums = (a + psi(label, b, c), b + psi(label, a, c), c + psi(label, a, b))
    return sum(2 * s > eta for s in sums) >= 2


def series(first_term, ratio):
    """Encloses a series whose k-th term is ratio(k) = (numerator, denominator) times
    the previous one.  The ratios must be non-negative and non-increasing."""
    low_term, high_term = floor(first_term * ONE), ceil(first_term * ONE)
    low = high = k = 0
    while True:
        low += low_term
        high += high_term
        k += 1
        numerator, denominator = ratio(k)
        low_term = low_term * numerator // denominator
        high_term = -(-high_term * numerator // denominator)
        if high_term <= 2 and 2 * numerator <= denominator:
            return Fraction(low, ONE), Fraction(high + 2 * high_term, ONE)


def exp_minus(x):
    numerator, denominator = x.numerator, x.denominator
    low, high = series(1, lambda k: (numerator, denominator * k))
    return 1 / high, 1 / low


def square_root(x):
    low = isqrt(floor(x * ONE**2))
    return Fraction(low, ONE), Fraction(low + 1, ONE)


def arctan_of_inverse(n):
    low = sum(Fraction((-1)**k, (2 * k + 1) * n**(2 * k + 1)) for k in range(20))
    return low, low + Fraction(1, 41 * n**41)


PI = tuple(16 * arctan_of_inverse(5)[i] - 4 * arctan_of_inverse(239)[1 - i] for i in (0, 1))
PHI_AT_ZERO = tuple(square_root(1 / (2 * PI[1 - i]))[i] for i in (0, 1))
BETA = square_root((1 - TAU**2) / 2)


def phi(x):
    """The standard Gaussian density."""
    low, high = exp_minus(x * x / 2)
    return low * PHI_AT_ZERO[0], high * PHI_AT_ZERO[1]


@lru_cache(None)
def cdf(x):
    """Phi(x) = 1/2 + phi(x) (x + x^3/3 + x^5/(3 * 5) + ...)."""
    if x < 0:
        low, high = cdf(-x)
        return 1 - high, 1 - low
    if x > 8:
        return cdf(Fraction(8))[0], 1
    square = x * x
    sums = series(x, lambda k: (square.numerator, square.denominator * (2 * k + 1)))
    return tuple(Fraction(1, 2) + s * f for s, f in zip(sums, phi(x)))


def density_table():
    return [floor(DELTA * phi(x * DELTA)[0] * 2**35) for x in range(-MAX_X, MAX_X + 1)]


def endpoints(eta):
    return [v - eta * SHIFT for v in ([-x for x in reversed(THRESHOLDS)] + [0] + list(THRESHOLDS))]


def label_table(eta):
    table = []
    for s in range(-3 * MAX_X, 3 * MAX_X + 1):
        below = [cdf((end - s * DELTA) / SIGMA) for end in endpoints(eta)]
        below = [(0, 0)] + below + [(1, 1)]
        table += [max(0, floor((below[i + 1][0] - below[i][1]) * 2**63)) for i in range(len(LABELS))]
    return table


@lru_cache(None)
def noise_table():
    table = []
    factor = KAPPA**2 * DELTA / TAU * 2**63
    for z in range(-2 * MAX_X, 2 * MAX_X + 1):
        first = round(BETA[0] * z) - BAND // 2
        table.append(first)
        for x in range(first, first + BAND):
            distance = max(abs(x - beta * z) for beta in BETA) * DELTA / TAU
            table.append(floor(factor * phi(distance)[0]))
    return table


def run(command, eta, numbers):
    """Runs a C program, and returns its sums for an edge multiplied by KAPPA^2."""
    numbers = [MAX_X, BAND] + label_table(eta) + noise_table() + numbers
    assert all(type(n) is int and abs(n) < 2**63 for n in numbers)
    output = subprocess.run(command, input=' '.join(map(str, numbers)),
                            stdout=subprocess.PIPE, text=True, check=True).stdout.split()
    return [KAPPA**2 * Fraction(int(value), 2**62) for value in output]


def lower_bounds(eta, command, rounds):
    """Lower bounds for Pr[col(u) = 1] and Pr[col(u) = col(v) = 1], to seven places."""
    triples = list(product(LABELS, MESSAGES, MESSAGES))
    # In the last round the type of (l, a, b) consists of the outgoing message and
    # the list of incoming messages for which the color is +1.
    type_of = {triple: (psi(*triple), tuple(c for c in MESSAGES if is_plus(eta, *triple, c)))
               for triple in triples}
    assert all(type_of[l, a, b] == type_of[l, b, a] for l, a, b in triples)
    types = sorted(set(type_of.values()))

    numbers = [rounds]
    numbers += [len(MESSAGES)] + [psi(*triple) + M for triple in triples]
    numbers += [len(types)] + [types.index(type_of[triple]) for triple in triples]
    output = run(command, eta, numbers + density_table())
    assert len(output) == len(types)**2

    one = both = 0
    for ((from_u, plus_u), (from_v, plus_v)), mass in zip(product(types, types), output):
        if from_v in plus_u:
            one += mass
            if from_u in plus_v:
                both += mass
    return [Fraction(floor(bound * 10**7), 10**7) for bound in (one, both)]


def decimal(x):
    return '%d.%07d' % divmod(int(x * 10**7), 10**7)


def main():
    sums = sys.argv[1]
    rounds = ROUNDS
    assert 1 <= rounds and DELTA <= Fraction(1, 32)
    assert max(density_table()) < 2**30


    # An integral is at least KAPPA times its sum over the grid.
    inverse_variance = (2 - TAU**2) / TAU**2 + 1 / SIGMA**2
    theta = exp_minus(2 * PI[0]**2 / (inverse_variance * DELTA**2))[1]
    assert KAPPA * (1 + 2 * theta / (1 - theta)) <= 1

    cut, bias = 1, 0
    for eta in (1, -1):
        one, both = lower_bounds(eta, [sums], rounds)
        print('eta = %+d: Pr[col(u) = 1] >= %s, Pr[col(u) = col(v) = 1] >= %s'
              % (eta, decimal(one), decimal(both)), flush=True)
        cut -= both
        bias = max(bias, Fraction(1, 2) - one)
    print('cut probability <= %s, bias <= %s' % (decimal(cut), decimal(bias)))

    assert cut <= Fraction("797451/10000000") and bias <= Fraction("11/2500000")
    print("All probability checks passed.")


if __name__ == '__main__':
    main()
```

### code/tree/sums.c

```
/* Sums over the grid for the local rule (Section 7 of the paper).
 *
 * Reads its tables from check.py and prints lower bounds for the sums that
 * check.py needs.  Only integers are used.  Every operation is exact, rounds a
 * non-negative number down, or omits non-negative terms.
 *
 * The table J_k(x, y; l, a, b) of the paper is only needed summed over all
 * (l, a, b) of one "type"; check.py defines the types.  The final table groups triples by their two effects on the colors. */
#include "tables.h"

/* For interior labels we keep |x' + x'' + y| <= MAX_S. */
#define SUMS (2 * MAX_S + 1)

typedef struct { int count; int of[LABELS][MESSAGES][MESSAGES]; } Types;

/* A lower bound for delta phi(x), scale 2^35. */
static u32 density[POINTS];
/* p[s][m][x] = delta p_k(x, s - x; m), scale 2^35; the sum over m is density[x]. */
static u32 p[SUMS][MESSAGES][POINTS];
/* inner[z][s][type]: sum of lambda_l(s) p p over x' + x'' = z and interior l, scale 2^70. */
static u64 inner[PAIRS][SUMS][MAX_TYPES];
/* outer[x][y][i]: delta J_k(x, y) for l = -M (i = 0) and l = M (i = 1), scale 2^70. */
static u64 outer[POINTS][POINTS][2];
/* last[x][y][type]: delta J_k(x, y) in the last round, scale 2^70. */
static u64 last[POINTS][POINTS][MAX_TYPES];

static void read_types(Types *types) {
    types->count = read_index(MAX_TYPES + 1);
    for (int l = 0; l < LABELS; l++)
        for (int a = 0; a < MESSAGES; a++)
            for (int b = 0; b < MESSAGES; b++)
                types->of[l][a][b] = read_index(types->count);
}

/* The labels -M and M ignore the messages, so their terms are the same in all rounds. */
static void compute_outer(void) {
    u64 convolution[PAIRS] = {0};
    for (int x = 0; x < POINTS; x++)
        add_multiple(convolution + x, density[x], density, 0, POINTS - 1);
    for (int z = 0; z < PAIRS; z++)
        for (int i = 0; i < BAND; i++) {
            int x = first[z] + i + MAX_X;
            if (x < 0 || x >= POINTS) continue;
            u64 weight = times(convolution[z], noise[z][i]);
            for (int y = 0; y < POINTS; y++) {
                outer[x][y][0] += times(weight, label[z + y][0]);
                outer[x][y][1] += times(weight, label[z + y][LABELS-1]);
            }
        }
}

/* Fills inner[.][s] from p[s].  The types are symmetric in a and b. */
static void compute_inner(int s, const Types *types) {
    const u64 *lambda = label[s - MAX_S + 3 * MAX_X];
    int z_from = s - MAX_S + MAX_X; /* the range of z in which |y| <= MAX_X */
    int z_to = z_from + 2 * MAX_X;
    /* At a given s all the child pairs with the same outgoing
       type have a common weight. Suppress zero-weight label classes. */
    u64 by_type[MAX_TYPES][POINTS] = {{0}};
    for (int i = 0; i < POINTS; i++)
        for (int t = 0; t < types->count; t++)
            inner[z_from + i][s][t] = 0;
    int active[2*M], n = 0;
    for (int l = 1; l < LABELS-1; l++)
        if (lambda[l]) active[n++] = l;
    if (!n) return;
    for (int b = 0; b < MESSAGES; b++) {
        int from = 0, to = POINTS - 1;
        while (from <= to && !p[s][b][from]) from++;
        while (from <= to && !p[s][b][to]) to--;
        if (from > to) continue;
        for (int a = 0; a <= b; a++) {
            u64 convolution[PAIRS] = {0};
            for (int x = 0; x < POINTS; x++)
                if (p[s][a][x])
                    add_multiple(convolution + x, (u32)((u64)p[s][a][x] * (a < b ? 2U : 1U)), p[s][b],
                                 max(from, z_from - x), min(to, z_to - x));
            for (int j = 0; j < n; j++) {
                int l = active[j], t = types->of[l][a][b];
                u64 w = lambda[l];
                for (int i = 0; i < POINTS; i++)
                    by_type[t][i] += times(convolution[z_from + i], w);
            }
        }
    }
    for (int i = 0; i < POINTS; i++)
        for (int t = 0; t < types->count; t++)
            inner[z_from + i][s][t] = by_type[t][i];
}

/* row[y][type] = a lower bound for delta J_k(x, y; type), scale 2^70. */
static void compute_row(int x, const Types *types, u64 row[POINTS][MAX_TYPES]) {
    memset(row, 0, POINTS * sizeof row[0]);
    for (int y = 0; y < POINTS; y++) {
        row[y][types->of[0][0][0]] += outer[x][y][0];
        row[y][types->of[LABELS-1][0][0]] += outer[x][y][1];
    }
    for (int z = 0; z < PAIRS; z++) {
        int i = x - MAX_X - first[z];
        if (i < 0 || i >= BAND) continue;
        u64 weight = noise[z][i];
        for (int s = 0; s < SUMS; s++) {
            int y = (s - MAX_S) - (z - 2 * MAX_X) + MAX_X;
            if (y < 0 || y >= POINTS) continue;
            for (int t = 0; t < types->count; t++)
                row[y][t] += times(inner[z][s][t], weight);
        }
    }
}

/* Sets p[.][.][x] to p_(k+1), from a row of J_k whose types are the outgoing messages. */
static void update(int x, u64 row[POINTS][MAX_TYPES]) {
    for (int s = 0; s < SUMS; s++) {
        int z = (s - MAX_S) - (x - MAX_X) + 2 * MAX_X;
        int y = first[z] + MAX_X;
        int from = max(0, -y);
        int to = min(BAND - 1, POINTS - 1 - y);
        u64 tail = 0;     /* the mass on the messages >= m, rounded down */
        u32 assigned = 0; /* the mass on the messages > m */
        for (int m = MESSAGES - 1; m > 0; m--) {
            for (int i = from; i <= to; i++)
                tail += times(row[y + i][m], noise[z][i]);
            assert((tail >> 35) < ((u64)1 << 32));
            u32 total = (tail >> 35) < density[x] ? (u32)(tail >> 35) : density[x];
            assert(total >= assigned);
            p[s][m][x] = total - assigned;
            assigned = total;
        }
        p[s][0][x] = density[x] - assigned;
    }
}

int main(void) {
    static Types round_types, last_types;
    static u64 row[POINTS][MAX_TYPES];
    static u128 joint[MAX_TYPES][MAX_TYPES];
    read_tables();
    int rounds = read_number();
    read_types(&round_types);
    read_types(&last_types);
    for (int x = 0; x < POINTS; x++)
        density[x] = read_number();

    compute_outer();
    for (int s = 0; s < SUMS; s++) /* p_0: all mass on the message -M */
        memcpy(p[s][0], density, sizeof density);
    for (int k = 0; k < rounds; k++) {
        for (int s = 0; s < SUMS; s++)
            compute_inner(s, &round_types);
        for (int x = 0; x < POINTS; x++) {
            compute_row(x, &round_types, row);
            update(x, row);
        }
    }

    /* joint[t][u] = delta^2 sum over x, y of J(x, y; t) J(y, x; u), printed at scale 2^62. */
    for (int s = 0; s < SUMS; s++)
        compute_inner(s, &last_types);
    for (int x = 0; x < POINTS; x++)
        compute_row(x, &last_types, last[x]);
    for (int x = 0; x < POINTS; x++)
        for (int y = 0; y < POINTS; y++)
            for (int t = 0; t < last_types.count; t++)
                for (int u = 0; u < last_types.count; u++)
                    joint[t][u] += (u128)last[x][y][t] * last[y][x][u] >> 64;
    for (int t = 0; t < last_types.count; t++)
        for (int u = 0; u < last_types.count; u++) {
            assert((joint[t][u] >> 14) <= UINT64_MAX);
            printf("%" PRIu64 "\n", (u64)(joint[t][u] >> 14));
        }
    return 0;
}
```

### code/tree/tables.h

```
/* The tables that check.py passes to sums.c.
 *
 * The integer x stands for the grid point x * delta, and arrays are indexed from
 * the smallest value.  An integer n "at scale 2^s" stands for n / 2^s. */
#include <assert.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef MAX_X
#define MAX_X 193
#endif
#ifndef M
#define M 6
#endif
#ifndef MAX_S
#define MAX_S 107
#endif
#ifndef BAND
#define BAND 23
#endif
_Static_assert(MAX_S <= MAX_X, "inner index range");
#define POINTS (2 * MAX_X + 1)
#define PAIRS (4 * MAX_X + 1)
#define MESSAGES (2*M+1)
#define LABELS (2*M)
#define MAX_TYPES (5*M)

typedef uint32_t u32;
typedef uint64_t u64;
typedef unsigned __int128 u128;

/* Lower bounds for the following numbers. */
static u64 label[6 * MAX_X + 1][LABELS]; /* lambda_l(s), scale 2^63 */
static int first[PAIRS];
static u64 noise[PAIRS][BAND]; /* kappa^2 delta phi_tau(first[z] + i - beta z), scale 2^63 */

static int min(int a, int b) { return a < b ? a : b; }
static int max(int a, int b) { return a > b ? a : b; }

/* Multiplies by a factor at scale 2^63. */
static u64 times(u64 value, u64 factor) { return (u128)value * factor >> 63; }

static void add_multiple(u64 *restrict sum, u32 factor, const u32 *restrict terms, int from, int to) {
    for (int i = from; i <= to; i++)
        sum[i] += (u64)factor * terms[i];
}

static int64_t read_number(void) {
    int64_t value;
    if (scanf("%" SCNd64, &value) != 1) exit(2);
    return value;
}

/* A number from 0 to bound - 1. */
static int read_index(int bound) {
    int64_t value = read_number();
    if (value < 0 || value >= bound) exit(2);
    return value;
}

static void read_tables(void) {
    if (read_number() != MAX_X || read_number() != BAND) exit(2);
    for (int s = 0; s <= 6 * MAX_X; s++)
        for (int l = 0; l < LABELS; l++)
            label[s][l] = read_number();
    for (int z = 0; z < PAIRS; z++) {
        first[z] = read_number();
        for (int i = 0; i < BAND; i++)
            noise[z][i] = read_number();
    }
}
```

### code/tree/expected.txt

```
eta = +1: Pr[col(u) = 1] >= 0.4999997, Pr[col(u) = col(v) = 1] >= 0.4601295
eta = -1: Pr[col(u) = 1] >= 0.4999956, Pr[col(u) = col(v) = 1] >= 0.4601254
cut probability <= 0.0797451, bias <= 0.0000044
All probability checks passed.
```
