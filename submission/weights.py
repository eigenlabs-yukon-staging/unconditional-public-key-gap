"""Check the subprobabilities, their directional limits and the numerical logarithms."""
from itertools import product
from fractions import Fraction as F
from math import isqrt

k = F("1.03527")
lam = F("1.01957")
ext = (k,k)
a = (F("1.19059"),F("0.82946"))
b = (F("1.35755"),F("0.61596"))
weight = {(0,0):(a,126795),(0,1):(a,119385),(0,2):(a,115000),
          (1,0):(b,130000),(1,1):(a,125834),(2,0):(b,130237)}
arguments = (ext,a,b,a[::-1],b[::-1])
upper = {ext:F("0.640"),a:F("0.682"),b:F("0.766")}
checked = 0


def test(Z,probs):
    assert 0 < sum(probs) <= 1
    assert F(1,16) <= min(probs) <= max(probs) <= upper[tuple(sorted(Z,reverse=True))]


for (rank,children),(child_pair,top) in weight.items():
    for is_top in (False,True):
        w = (F(top,100000),F(200000-top,100000)) if is_top else child_pair
        assert w[0] <= 4*w[1]
        if is_top:
            assert sum(w)==2 and max(w)/2<=F('0.652')
        for Y,Z in product(arguments,repeat=2):
            if children != (Y!=ext)+(Z!=ext):
                continue
            if rank>0 and Y!=ext or rank==2 and Z!=ext:
                continue
            checked += 1
            if rank==0:
                d = [[Y[y]*Z[z]/(4*w[y*z]) for z in (0,1)] for y in (0,1)]
                margin = [sum(row) for row in d]
                test(Y,margin)
                if Y==ext:
                    assert min(margin)>=F(".25") and max(margin)<=F('0.598')
                for row in d:
                    test(Z,[p/sum(row) for p in row])
            if rank==1:
                # Use a dyadic interval enclosing the square root.
                prod = w[0]*w[1]
                low = F(isqrt(prod.numerator*2**160//prod.denominator),2**80)
                hi = low + F(1,2**80)
                assert low*low<=prod<hi*hi
                probs = [k*lam*Z[0]/(2*w[0]),k*lam*Z[1]/(2*low)]
                assert k*lam*Z[1]/(2*hi) >= F(1,16)
                test(Z,probs)
                if rank==1:
                    assert min(probs[0], k*lam*Z[1]/(2*hi)) >= F(".25")
                bound = "0.598" if not children else ("0.744" if is_top else "0.721")
                assert max(probs) <= F(bound)
            if rank==2:
                assert (k*lam)**8 <= w[0]**3*w[1]

assert F('.744')*F('.652')<F(1,2)
assert F('.721')*F('.682')<F(1,2)
assert F('.598')*F('.766')<F(1,2)
assert F(".598")*F(".652")*F("1.05")<F(1,2)
assert (1-F(".25")*F(".348"))*F("1.05")<1
assert F("1.05")**20>2
# Boost restrictions in the sign-dependent movement proof.
assert F(".744")*F(".652")*F("1.022")<F(1,2)
assert F(".598")*F(".766")*F("1.022")<F(1,2)
assert F(".744")*F(".630")*F("1.05")<F(1,2)
assert F(".598")*F(".652")*F("1.091")<F(1,2)
assert (1-F(".25")*F(".234"))*F("1.05")<1
assert (1-F(".25")*F(".348"))*F("1.091")<1
assert F("1.022")**100>8 and F("1.05")**50>8 and F("1.091")**8>2
assert k**10000 > 2**499
assert (k*k*lam)**10000>2**1279
assert (k*k*lam)**2<2
assert 3**5<2**8
print("Oriented gate cases checked:",checked)
print("Subprobabilities, single-edge limits, product limits and logarithms passed.")
