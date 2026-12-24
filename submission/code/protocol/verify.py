"""Exact size and security checks for the public probe protocol."""
from fractions import Fraction
from math import ceil
import json
from forest import Forest
from probes import loss
from parameters import Parameters, nodes, size_bound, transcript_bits
from check_ranges import CONSTANTS, MONOTONE, advantage, check_criterion, check_valid, require

A, R, DEPTH, LF, LL = 200, 71, 8, 7, 21
RHO = Fraction("1.27263")
S0 = Fraction("5.0963587")
S1 = Fraction("0.00034823")
cut = json.loads((MONOTONE / "beyond.json").read_text())
CONSTANTS[6] = (Fraction(cut["c_millionths"], 10**6), cut["Lambda"])


def degree(minimum):
    d = 2
    while d < minimum:
        d *= 3
    return d


def instance():
    w = degree(A)
    m = degree(max(10*A,24*w))
    exponent = 1
    while 3**exponent < 2**A:
        exponent += 1
    code = Forest(DEPTH,LF,R)
    lam = 1 << LL
    stage = {"sampler_field":[w,w//2,0], "mu":1, "f":7,
             "m":[m,m//2], "v":[m,m//2], "eta":A+70,
             "log3_C":exponent, "chi":lam+R+20, "nu":300}
    p = Parameters({"r":R, "lambda":lam, "g":0, "c0":0, "forest":code,
                    "classes":[format(i,"05b") for i in range(32)],
                    "theta":24, "W":A, "k1":65, "d0":1, "kappa":0,
                    "key_bits":128, "stages":[stage]*128})
    intercept = size_bound(p,0)
    slope = size_bound(p,1)-intercept
    require(slope > 0, "chosen group count denominator")
    return p, (2**A-intercept)//slope


def main():
    p, groups = instance()
    code = p.code
    require(groups > 0 and code.b <= 2**code.m and code.t > 0, "domain")
    check_valid(p,groups)
    a,b = nodes(p,groups)
    require(a+b <= 2**A, "size")
    q = groups*p.group_bits
    rows = q//p.row_bits
    require(rows*p.row_bits == q and rows >= 60*2**60, "row concentration")
    u, = loss(DEPTH,[code.t])
    code.upsilon = code.b*(u+Fraction(1,2**30))
    S = ceil(S0*q)
    inc = ceil(S1*q)
    require(RHO*2**A <= S0*q and q+p.first_seed_bits < S <= 2**(A+1),
            "threshold and logarithm")
    require(0 < inc <= Fraction(q,10), "rounded increment")
    error = advantage(p,groups)+Fraction(1,2**60)
    require(error <= Fraction(1,2**40), "total advantage with bad maps")
    data = {"S0":S0, "S1":S1, "row":6, "vartheta":["0.0000001"],
            "inverse_alpha":[10000]*128, "ten_beta":[0]*128}
    theta, xi, y, needed = check_criterion(p,data,groups,A+1)
    print("A r rho",A,R,RHO)
    print("F B b trial bits selector bits",code.F,code.B,code.b,code.t,code.m)
    print("public probes per row and extra gates per party per row",code.public,code.extra)
    print("lambda K w m log3_C",p.lam,len(p.stages),p.stages[0].w,p.stages[0].m,p.stages[0].data["log3_C"])
    print("groups",groups)
    print("rows",rows)
    print("q",q)
    print("transcript bits including probes",transcript_bits(p,groups))
    print("Alice",a)
    print("Bob",b)
    print("total",a+b)
    print("unused budget",2**A-a-b)
    print("expected missing fraction bound",u)
    print("ceiling of 10^12 times normalized entropy loss",ceil(10**12*code.upsilon/code.b))
    print("cut",*CONSTANTS[6])
    print("S and S-plus",S,S+inc)
    print("ceiling of error in units of 2^-60",ceil(error*2**60))
    print("ceiling of 10^12 Theta0/q",ceil(theta*10**12))
    print("floor of 10^12 Xi_K1/q",xi*10**12//1)
    print("floor of y0/q and ceiling of required bound",y//1,ceil(needed))
    print("All checks passed.")


if __name__ == "__main__":
    main()
