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
    require(0 < gamma <= Fraction(18,100) * phi <= Fraction(1,5), "time conversion")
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
    needed = (S + Fraction(18,100)*qp)/q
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
