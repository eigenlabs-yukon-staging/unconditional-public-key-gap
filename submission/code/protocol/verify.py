"""Exact size and security checks for the public probe protocol."""
from fractions import Fraction
from math import ceil
import json
from forest import Forest
from probes import loss
from parameters import Parameters, nodes, size_bound, transcript_bits
from check_ranges import CONSTANTS, MONOTONE, advantage, check_criterion, check_valid, require

A, R, DEPTH, LF, LL = 1990, 900, 16, 10, 36
RHO = Fraction("1.294934")
S0 = Fraction("5.1797566")
S1 = Fraction("0.0000001")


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


def criterion(p, groups, q, S, Splus):
    from check_ranges import PHI, round_down, entropies, excluded
    data = json.loads((MONOTONE.parent/"tree"/"design.json").read_text())
    rounds = data["R"]
    require(data["tau"]=="1/21" and rounds==350,"same field and rounds")
    h = data["h"]
    L = h*data["n"]
    require(L > 2*(rounds+1)+1 and h % 2 == 0, "joint ball diameter")
    radius = h*data["N"]//2 + rounds + 1
    nu, bias = Fraction("398741/5000000"), Fraction("3/1250000")
    c = 3*nu/2
    K = len(p.stages)
    read = 3 * 2**(radius + 1)
    require(K == 128 and 196 * 14 * K * read * 10**10 < q, "all 128 deviations")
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
    theta = 2*bias*qp + Fraction(q,10**5) + (A+1)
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
    criterion(p,groups,q,S,S+inc)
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
    print("S and S-plus",S,S+inc)
    print("ceiling of error in units of 2^-60",ceil(error*2**60))
    print("All checks passed.")


if __name__ == "__main__":
    main()
