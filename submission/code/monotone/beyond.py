"""Check an additional random-cut pair for Theorem 13.1.

Run python3 -B beyond.py PATH_TO_COMPILED_RECURSION
in the code/monotone directory.
"""
from fractions import Fraction
from math import ceil
from pathlib import Path
import json
import sys

from check_kernels import covariance, sphere
from check_rules import bichromatic, require


def check_field(data):
    R = data["R"]
    b1 = Fraction(data["b1"], 10**6)
    b2 = Fraction(data["b2"], 10**6)
    sigma = Fraction(1, 20)
    require(0 < 2*b2 < 1 and 0 < b1 < 1 + b2, "field parameters")
    k = [[Fraction(x, 2**(64 + d//2)) for x in pair]
         for d, pair in enumerate(data["k"])]
    require(all(len(v) == 2 for v in k), "two independent coordinates")
    require(data["Lambda"] == 3 * 2**(len(k) + R), "read bound")
    rho = [Fraction(1), b1/(1+b2)]
    while len(rho) <= 2*R+2:
        rho.append(b1 * rho[-1] - b2 * rho[-2])
    rho[0] += sigma**2
    B = 3 * 2**(R+1) - 2
    error = [covariance(k,d) - r for d,r in enumerate(rho)]
    # A row of the covariance matrix has at most sphere(d) entries at distance d.
    square = B * sum(sphere(d)*x*x for d,x in enumerate(error)) / sigma**4
    require(square <= Fraction(4,10**12), "relative Frobenius error")
    print("depth, vectors", R, len(k))
    print("b1, b2, sigma", b1, b2, sigma)
    print("Lambda", data["Lambda"])
    print("ball size", B)
    print("upper bound on squared relative Frobenius norm in 10^-18 units",
          ceil(square * 10**18))
    return b1, b2, sigma


def main(recursion):
    data = json.loads(Path(__file__).with_name("beyond.json").read_text())
    b1, b2, sigma = check_field(data)
    rule = data["rule"]
    require(rule["R"] == data["R"], "depth")
    bound = bichromatic(recursion, rule, b1, b2, sigma)
    c = Fraction(data["c_millionths"], 10**6)
    require(0 < c <= Fraction(13, 100), "cut range")
    require(bound + Fraction(1,10**6) <= c, "cut probability plus transfer")
    print("upper bound on ideal probability in 10^-7 units", ceil(bound * 10**7))
    print("upper bound after transfer", c)
    print("All checks passed.")


if __name__ == "__main__":
    main(sys.argv[1])
