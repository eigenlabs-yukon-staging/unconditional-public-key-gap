"""Exact instance and count. Only emit_protocol attempts to enumerate the circuit."""
from fractions import Fraction as Q
from math import gcd, isqrt
from parameters import Parameters, ball, decoder_gates, karatsuba, multiplication_gates

A = 263000
RHO = Q(130049,100000)
LIMIT = Q(5202,1000)
r = 65536
e = 30
B = 2**e
K = 4*B
lam = 4*r
I = (r//2)*(r-3)
b = 2*I + 1
L = lam*b
mask = 2*(r+e)+2
m = 2*3**14
w = v = m
f = 7
C = 3**A
eta = 2*A+120
W = A
k1 = 128
samp = mask + w
seed = 2*samp + 2*m
pergroup = B * 2**r * L
budget = 2**A


def up(x,y):
    return (x+y-1)//y


def fixed_costs():
    code = lam*(3*I + r//2)
    routing = e*(4*lam+4*r+2*e-1)
    alice = 2**(r+1)*r + (r+4)*ball(r,2)+(4*r+2)*(r+1)+5*r
    bob = 2**r*r+r+sum((4*h-1)*((W+k1)//h)+6*h*h+3*h-3 for h in range(2,r+1))
    saved = (r//2)*(2**(r+1)-ball(r,2)-r-1)
    base = r+(2*r+3)*2+3*r*r+4*r-2+2*(mask+5*e+2)
    base += 2*(decoder_gates(r-1)+(2**(r+1)+1)*(lam+e)+1+lam)
    hulls = 2*B*sum([0,4*r+2,14*r+4,24*r+8])
    revealed = sum(16*2**(2*e-i-1)*(4*(r+e-i)+2) for i in range(1,e+1))
    return (pergroup + B*(2**r*(2*code+routing)+alice+bob-saved)
            +K*base+hulls+revealed)


FIXED = fixed_costs()
stride = isqrt(C)+1
kar,rec = karatsuba(m)
mul = multiplication_gates(m)
hash0 = f*((stride-1+up(C,stride))*mul-(stride//2)*(kar+rec)+eta*(2*m-2))
hash0 += (f+2)*(kar-m)
hash1 = 2*f*kar + kar-m


def cost(groups):
    masks = w*(2+mask*(W-e+1)) + mask*groups
    pack = groups*lam
    d = up(lam*groups,m)
    end = sum(num*(up(out,v)*mul + out + offset)
              for num,out,offset in [(K-2,seed,samp),
                                     (1,samp+2*m+128,samp),(1,128,128)])
    return seed + groups*FIXED + 2*(K*(masks+pack+hash0+hash1*d)+end)


# Count at G=1 and G=0 bounds the slope from above, since ceil(G*x)<=G*ceil(x).
groups = (budget-cost(0))//(cost(1)-cost(0))
q = pergroup*groups
n = q+seed


def emit_protocol(emit):
    from circuit import build
    params = {"r":r,"lambda":lam,"g":0,"c0":0,
              "classes":[format(i,"0%db"%e) for i in range(B)],
              "theta":2,"W":W,"k1":k1,"d0":1,"kappa":0,"key_bits":128}
    stage = {"sampler_field":[w,w//2,0],"mu":1,"f":f,"m":[m,m//2],
             "v":[v,v//2],"eta":eta,"log3_C":A}
    params["stages"] = [stage]*K
    return build(Parameters(params),groups,emit)


def main():
    assert groups>0 and B*groups<=2**W and w>=max(mask,W-e)
    assert C>=3 and 0<=eta<=m and v+seed<=f*m
    assert up(lam*groups,m)*gcd(2*C//3,m)<=2*C//3
    total = cost(groups)
    assert total<=budget and RHO*budget<=LIMIT*q
    assert q>=2**262980 and seed*2**150<q
    assert B*groups*r*2**108 <= 2**(W+k1+1)
    # Extraction with pairwise independence and the cutoff 2^-108.
    nu = 2**120
    chi = 5*r+120
    T = f*m-v+(up(seed,v)-1).bit_length()+43
    assert (T+108)*2<=nu*chi
    assert (f-1)*C*2**108<=2**eta
    assert 152*C*2**(T+(f-1)*eta+108)<=2**(f*m)
    assert (nu*chi*2**mask+216)*2**40 < q
    assert 2**40 < L and (K+6)*2**100 < 2**r
    # Bounds on both directional hidden lengths at each input passing the code test.
    edges = 3*Q(4202002,10**6)
    savings = Q(1263,10000)
    hidden = Q(499998,10**6)-Q(400593,10**7)*(edges-savings)
    assert hidden > Q(69,10**6)
    assert 2*(Q(17,16)*(Q(1,2**45)+K*Q(1,2**100))+2*Q(1,2**108)) < Q(1,2**40)
    print("A, gap, circuit coefficient:",A,RHO,LIMIT)
    print("r, formulas, internal vertices, b, L:", r,r//2,I,b,L)
    print("K, m, initial seed, mask:",K,m,seed,mask)
    print("T upper, group count bit length:",T,groups.bit_length())
    print("floor(10^12 q / budget):",10**12*q//budget)
    print("total bits of count, unused budget bit length:",total.bit_length(),(budget-total).bit_length())
    print("ceil(10^12 total/q):",up(total*10**12,q))
    print("floor(10^12 LIMIT*q/budget):",10**12*LIMIT.numerator*q//(LIMIT.denominator*budget))
    print("floor(10^12 expected hidden/n) lower:",int(hidden*10**12))
    print("PASS")


if __name__=="__main__":
    main()
