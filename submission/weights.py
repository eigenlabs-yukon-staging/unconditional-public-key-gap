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
gamma = F('1')
# Only the factors paid for child arguments, not a gate's own
# denominator, are multiplied by gamma.
a = tuple(t*gamma for t in a)
b = tuple(t*gamma for t in b)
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
                    assert min(margin)>=F(".401") and max(margin)<=F('0.598')
                    assert margin[1] <= F(".57735")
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
                if Z==ext:
                    assert min(probs[0],k*lam*Z[1]/(2*hi)) >= F(".401")
            if rank==2:
                assert (k*lam)**8 <= w[0]**3*w[1]

# Unary joint weights. When a top credit is used, charge at the conditional
# mean of the product instead of the realized product.
r2 = F(".5571")
assert (2*r2)**4 >= F("1.30237")**3*F(".69763")
# Sums over the three valid symbols at a top:
assert k*lam*(b[1]+2*b[0])/4 <= F(".880")
assert a[1]+2*a[0] <= b[1]+2*b[0]
assert k*lam*k*3/4 <= F(".820")
assert r2*(2-F(".401")) <= F(".891")
assert r2*F("1.5") <= F(".836")
assert max(k*lam*b[0]/4,r2*F(".598")) <= F(".360")
# Child, either own incoming z is external or it comes from a child.
assert F(".598")*F(".766") < F(".459")
assert F(".721")*F(".682") < F(".492")
assert 1-F(".401")*(1-F(".766")) < F(".907")
assert 1-F(".25")*(1-F(".766")) < F(".942")

# r, numerator of bonus in thousandths, upper sum, upper point weight.
for num, upper_sum, point in [
        (0, ".942", ".492"), (150, ".891", ".360"),
        (115, ".907", ".459"), (165, ".891", ".360"),
        (248, ".836", ".360")]:
    assert F(upper_sum)**1000 * 2**num <= 1
    # total saving = 2+log2(boosted probability) <= 1.
    assert F(point)**1000 * 2**(1000+num) <= 1

assert F(".402") + F(".598")*F("1.071774") < F("1.043")
assert F("1.071774")**10>=2
assert F("1.043")**1000 <= 2**61
assert F("1.064371")**100>=2**9
assert 1+F(".57735")*(F("1.064371")-1) <= F("1.037168")
assert F("1.037168")**20000 <= 2**1053
assert k**10000 > 2**499
assert (k*k*lam)**10000 > 2**1279
assert gamma==1
assert (k*k*lam)**2 < 2
assert 3**5 < 2**8
assert 3**200 < 2**317
print("Oriented gate cases checked:",checked)
print("Child factors, single-edge bounds, ternary weights and logarithms passed.")
