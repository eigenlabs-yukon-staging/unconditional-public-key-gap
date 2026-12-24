"""Generate the paired-omission instance and check its two bounds."""
from fractions import Fraction
from itertools import combinations
from math import ceil, comb
from parameters import Parameters, load, nodes, size_bound, transcript_bits
from check_ranges import advantage, check_criterion, check_valid, require

A, R = 1024, 480
RHO = Fraction("1.27686")
S0 = Fraction("5.110171")
S1 = Fraction("0.00001")
ROW = 6

# This is a separate random-cut pair, proved in paired.md and beyond.py.
from check_ranges import CONSTANTS, MONOTONE
import json
cut = json.loads((MONOTONE / "beyond.json").read_text())
CONSTANTS[ROW] = (Fraction(cut["c_millionths"], 10**6), cut["Lambda"])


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
    load("blocks.json")[str(R)] = {"sums": [], "formulas": PairedFormulas()}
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
    data = {"S0": S0, "S1": S1, "row": ROW, "vartheta": ["0.0000001"],
            "inverse_alpha": [10000] * 128, "ten_beta": [0] * 128}
    theta, xi, y, needed = check_criterion(p, data, groups, A + 1)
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
    print("upper bound on Theta0/q in trillionths", ceil(theta * 10 ** 12))
    print("lower bound on Xi_K1/q in trillionths", xi * 10 ** 12 // 1)
    print("floor of y0/q, ceiling of required value", y // 1, ceil(needed))
    print("All checks passed.")


if __name__ == "__main__":
    main()
