"""Check the subprobabilities, their directional limits and the numerical logarithms."""
from itertools import product
from fractions import Fraction as F
from math import isqrt

k = F("1.035")
lam = F("1.019")
ext = (k,k)
a = (F("1.19"),F("0.83"))
b = (F("1.34"),F("0.64"))
weight = {(0,0):(a,125),(0,1):(a,120),(0,2):(a,115),
          (1,0):(b,130),(1,1):(a,125),(2,0):(b,130)}
arguments = (ext,a,b,a[::-1],b[::-1])
upper = {ext:F("0.630"),a:F("0.683"),b:F("0.759")}
checked = 0


def test(Z,probs):
    assert 0 < sum(probs) <= 1
    assert F(1,16) <= min(probs) <= max(probs) <= upper[tuple(sorted(Z,reverse=True))]


for (rank,children),(child_pair,top) in weight.items():
    for is_top in (False,True):
        w = (F(top,100),F(200-top,100)) if is_top else child_pair
        assert w[0] <= 4*w[1]
        if is_top:
            assert sum(w)==2 and max(w)/2<=F('0.650')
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
                    assert max(margin)<=F('0.590')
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
                bound = "0.590" if not children else ("0.730" if is_top else "0.712")
                assert max(probs) <= F(bound)
            if rank==2:
                assert (k*lam)**8 <= w[0]**3*w[1]

assert F('.730')*F('.650')<F(1,2)
assert F('.712')*F('.683')<F(1,2)
assert F('.590')*F('.759')<F(1,2)
assert (k*k*lam)**10000>2**1264
assert (k*k*lam)**2<2
assert 3**5<2**8
print("Oriented gate cases checked:",checked)
print("Subprobabilities, single-edge limits, product limits and logarithms passed.")
