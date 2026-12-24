"""Instantiate Construction 8.6 and verify Theorem 13.4(b) at one exact size."""
from fractions import Fraction
from math import ceil

from check_ranges import advantage, check_criterion, check_valid, require
from parameters import Parameters, load, nodes, size, transcript_bits

A = Fraction("8039/200")
RHO = Fraction("100001/100000")
GROUPS = 90673
DATA = {'r': 7,
 'g': 0,
 'c0': 0,
 'theta': 30,
 'W': 20,
 'k1': 53,
 'd0': 13,
 'kappa': 11,
 'key_bits': 128,
 'classes': ['000', '001', '100', '101', '01', '11'],
 'labels': [['00', '01', '10', '11'], ['00', '01', '1'], ['0', '1'], ['0', '1'], ['00', '01', '1'], ['00', '1', '01']],
 'lambda': 30,
 'stages': [{'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 6,
             'm': [415, 102],
             'v': [375, 16],
             'eta': 60,
             'log3_C': 6,
             'chi': '28.75',
             'nu': '173.905'},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 6,
             'm': [415, 102],
             'v': [375, 16],
             'eta': 60,
             'log3_C': 6,
             'chi': '29.25',
             'nu': '171.781'},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 6,
             'm': [415, 102],
             'v': [375, 16],
             'eta': 60,
             'log3_C': 6,
             'chi': '29.625',
             'nu': '170.154'},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 6,
             'm': [415, 102],
             'v': [375, 16],
             'eta': 60,
             'log3_C': 6,
             'chi': '30.25',
             'nu': '167.71'},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 6,
             'm': [409, 87],
             'v': [375, 16],
             'eta': 60,
             'log3_C': 6,
             'chi': '28.75',
             'nu': '170.911'},
            {'sampler_field': [22, 1, 0],
             'mu': 26,
             'f': 5,
             'm': [473, 200],
             'v': [313, 79],
             'eta': 60,
             'log3_C': 6,
             'chi': '29.25',
             'nu': '167.484'},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 6,
             'm': [406, 141],
             'v': [383, 90],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.75',
             'nu': '166.543'},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 6,
             'm': [407, 71],
             'v': [383, 90],
             'eta': 62,
             'log3_C': 7,
             'chi': '28.75',
             'nu': '170.054'},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 5,
             'm': [473, 200],
             'v': [321, 31],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.25',
             'nu': '167.236'},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 6,
             'm': [401, 152],
             'v': [383, 90],
             'eta': 62,
             'log3_C': 7,
             'chi': '28.75',
             'nu': '167.656'},
            {'sampler_field': [21, 2, 0],
             'mu': 13,
             'f': 6,
             'm': [394, 135],
             'v': [383, 90],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.25',
             'nu': '163.524'},
            {'sampler_field': [20, 3, 0],
             'mu': 13,
             'f': 5,
             'm': [455, 38],
             'v': [321, 31],
             'eta': 62,
             'log3_C': 7,
             'chi': '28.75',
             'nu': '162.599'},
            {'sampler_field': [20, 3, 0],
             'mu': 13,
             'f': 5,
             'm': [455, 38],
             'v': [321, 31],
             'eta': 62,
             'log3_C': 7,
             'chi': '29.25',
             'nu': '160.622'},
            {'sampler_field': [19, 5, 2, 1, 0],
             'mu': 6,
             'f': 5,
             'm': [449, 134],
             'v': [327, 34],
             'eta': 63,
             'log3_C': 8,
             'chi': '29.75',
             'nu': '157.908'},
            {'sampler_field': [20, 3, 0],
             'mu': 13,
             'f': 5,
             'm': [418, 199],
             'v': [327, 34],
             'eta': 63,
             'log3_C': 8,
             'chi': '28.75',
             'nu': '152.046'},
            {'sampler_field': [19, 5, 2, 1, 0],
             'mu': 6,
             'f': 4,
             'm': [329, 50],
             'v': [263, 93],
             'eta': 63,
             'log3_C': 8,
             'chi': '29.25',
             'nu': '114.033'},
            {'sampler_field': [20, 3, 0],
             'mu': 13,
             'f': 2,
             'm': [151, 3],
             'v': [174, 13],
             'eta': 61,
             'log3_C': 8,
             'chi': '29.75',
             'nu': '59.098'}],
 'S0': '4.473885514246',
 'S1': '0.008123046098916',
 'row': 6,
 'vartheta': ['0.001691467006295',
              '0.003776573504782',
              '0.006346927578405',
              '0.009515456413065',
              '0.01342136769552',
              '0.0182362656316',
              '0.02417169028884'],
 'inverse_alpha': [482, 444, 412, 390, 365, 343, 317, 290, 269, 248, 230, 204, 180, 154, 127, 90, 46],
 'ten_beta': [67, 65, 63, 60, 58, 56, 54, 52, 49, 47, 45, 43, 41, 39, 37, 35, 33]}


def instance():
    return Parameters(DATA), GROUPS


from gates import Builder, Constants, XOR, AND, constant
from parameters import split_cost

def check_maps():
    """Check the fixed XOR programs as maps over F_2[X]."""
    def symbolic(width, program, outputs):
        rows = [[int(i == j) for j in range(width)] for i in range(width)]
        for i, a, j, b in program:
            rows.append([(x << a) ^ (y << b) for x, y in zip(rows[i], rows[j])])
        return [rows[i] for i in outputs]

    def product(a, b):
        c = 0
        while a:
            if a & 1:
                c ^= b
            a >>= 1
            b <<= 1
        return c

    forward = symbolic(5, Builder.SPLIT, Builder.SPLIT_END)
    reverse = symbolic(9, Builder.JOIN, Builder.JOIN_END)
    require(len(Builder.SPLIT) == 24 and len(Builder.JOIN) == 70, "program lengths")
    require(forward[:3] == [[1,0,0,0,0],[0,0,0,0,1],[1]*5], "first three rows")
    require(max(x.bit_length() for line in forward for x in line) == 5, "degree")
    for i in range(9):
        for u in range(5):
            for v in range(5):
                coefficient = 0
                for j, row in enumerate(forward):
                    coefficient ^= product(reverse[i][j], product(row[u], row[v]))
                require(coefficient == ([1,260,1560,1560,1560,1560,1560,260,1][i] if u + v == i else 0), "interpolation identity")
    print("225 identities for the split multiplication maps")

class Counting(Constants):
    def __init__(self):
        self.gates = 0

    def gate(self, kind, x, y):
        self.gates += 1
        return super().gate(kind, x, y)


def sample(m):
    product = 0
    x = (1 << m) - 1 - (1 << (m // 2))
    y = (1 << (m - 1)) + (1 << (m // 4)) + 1
    for i in range(m):
        if y >> i & 1:
            product ^= x << i
    u = Counting()
    left = u.split_expand(constant(x, m))
    right = u.split_expand(constant(y, m))
    rank, expansion, recombination = split_cost(m)
    require(len(left) == len(right) == rank and u.gates == 2 * expansion, "expansion")
    raw = u.split_recombine([a & b for a,b in zip(left,right)], m)
    require(raw == constant(product, 2*m - 1) and u.gates == 2*expansion + recombination, "recombination")
    print("split counts", m, rank, expansion, recombination)

def main():
    check_maps()
    for length in sorted({stage['m'][0] for stage in DATA['stages']}):
        sample(length)
    p, g = instance()
    require(g > 0, "positive number of groups")
    # Direct field certification. A tuple lists all nonzero exponents.
    from check_algebra import irreducible
    fields = set()
    for st in DATA["stages"]:
        fields.add(tuple(st["sampler_field"]))
        for key in ("m", "v"):
            degree, middle = st[key]
            require(0 < middle < degree, "trinomial")
            fields.add((degree, middle, 0))
    for exponents in sorted(fields):
        require(tuple(sorted(set(exponents), reverse=True)) == exponents, "ordered exponents")
        require(exponents[-1] == 0, "nonzero constant term")
        modulus = sum(1 << i for i in exponents)
        require(irreducible(modulus), "Rabin test")
        print("irreducible over F2, exponents", *exponents)
    require(p.r == 7 and p.code.b == 101 and p.code.and_gates == 50, "base code")
    from check_algebra import check_block_code
    check_block_code(p.r)
    require(all(len(l) == len(r) == 3 for l, r in p.code.formulas), "shape")
    require(len(p.code.formulas) == 10, "formula count")
    check_valid(p, g)
    a, b = nodes(p, g)
    n_power = 2 ** A.numerator
    require((a + b) ** A.denominator <= n_power < size(p, g + 1) ** A.denominator, "exact size comparison")
    q = p.group_bits * g
    S0, S1 = Fraction(DATA["S0"]), Fraction(DATA["S1"])
    S = ceil(S0 * q)
    increment = ceil(S1 * q)
    require(S0 * q > q + p.first_seed_bits, "input length")
    require(RHO ** A.denominator * n_power <= (S0 * q) ** A.denominator and S0 * q <= S <= 2 ** (ceil(A) + 1), "threshold and logarithm")
    require(0 < increment <= Fraction(q, 10), "rounded increment")
    error = advantage(p, g)
    require(error <= Fraction(1, 2 ** 40), "total advantage")
    theta, xi, y, needed = check_criterion(p, DATA, g, ceil(A) + 1)
    print("A rho", A, RHO)
    print("r b lambda stages", p.r, p.code.b, p.lam, len(p.stages))
    print("groups, public bits per group", g, p.group_bits)
    print("q, initial seed bits, transcript bits", q, p.first_seed_bits, transcript_bits(p, g))
    print("Alice, Bob, total nodes", a, b, a + b)
    print("size at one more group", size(p, g + 1))
    print("size powers bracket 2^A.numerator")
    print("S0, S1", S0, S1)
    print("S, S-plus", S, S + increment)
    print("exact threshold check passed")
    print("upper bound on total advantage in units of 2^-60", ceil(error * 2 ** 60))
    print("cut row, number of intervals", DATA["row"], len(DATA["vartheta"]))
    print("ceiling of 10^9 Theta_0/q", ceil(theta * 10 ** 9))
    print("floor of 10^9 Xi_K1/q", xi * 10 ** 9 // 1)
    print("floor of 10^9 min y_0/q", y * 10 ** 9 // 1)
    print("ceiling of 10^9 required y_0/q bound", ceil(needed * 10 ** 9))
    print("All checks passed.")


if __name__ == "__main__":
    main()
