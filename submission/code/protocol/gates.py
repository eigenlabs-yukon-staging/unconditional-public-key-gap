"""Circuit components of Section 9.

A wire is an integer: 0 and 1 are the constants, and nodes are numbered from 2.
A vector or a number is a list of wires, least significant bit first.
A gate of type f on the wires x, y has as its value bit 2x + y of f.
"""
from itertools import combinations
from math import isqrt

from parameters import karatsuba, split_widths

XOR, AND, OR, NOR, AND_NOT, EQUAL = 6, 8, 14, 1, 4, 9


def constant(value, length):
    return [value >> i & 1 for i in range(length)]


def sampler_columns(bucket, stage, theta):
    """The field elements bucket^h X^i by which the bits of the sampler seed are multiplied."""
    columns = []
    power = bucket
    for _ in range(theta - 1):
        column, power = power, 0
        for i in range(stage.w):
            columns.append(column)
            if bucket >> i & 1:
                power ^= column
            column <<= 1
            if column >> stage.w:
                column ^= stage.sampler_modulus
    return columns


def monomials(variables, degree):
    """The sets of at most 'degree' of the given variables, as integers."""
    return [sum(1 << i for i in subset)
            for size in range(degree + 1) for subset in combinations(variables, size)]


class Circuit:
    """Numbers the nodes and passes each of them to the function emit."""

    def __init__(self, emit):
        self.emit = emit
        self.last = 1

    def node(self, *description):
        self.emit(description)
        self.last += 1
        return self.last


class Builder:
    """Adds nodes of one party to a circuit."""

    def __init__(self, circuit, owner):
        self.circuit = circuit
        self.owner = owner

    def coins(self, count):
        return [self.circuit.node("c", self.owner) for _ in range(count)]

    def gate(self, kind, x, y):
        return self.circuit.node("g", self.owner, kind, x, y)

    # Vectors. Of two vectors of different lengths, the longer is truncated.

    def add(self, u, v):
        return [self.gate(XOR, x, y) for x, y in zip(u, v)]

    def scale(self, bit, v):
        return [self.gate(AND, bit, x) for x in v]

    def add_if(self, u, bit, v):
        return [self.gate(XOR, x, self.gate(AND, bit, y)) for x, y in zip(u, v)]

    def equal(self, u, v, result=1):
        for x, y in zip(u, v):
            result = self.gate(AND, result, self.gate(EQUAL, x, y))
        return result

    def add_inner_product(self, bit, u, v):
        for x, y in zip(u, v):
            bit = self.gate(XOR, bit, self.gate(AND, x, y))
        return bit

    def swap_if(self, bit, u, v):
        return self.swap_given_sum(bit, u, self.add(u, v))

    def swap_given_sum(self, bit, u, total):
        first = self.add_if(u, bit, total)
        return first, self.add(first, total)

    def decode(self, address):
        """The indicator vector of an address."""
        if not address:
            return [1]
        if len(address) == 1:
            return [self.gate(XOR, address[0], 1), address[0]]
        half = (len(address) + 1) // 2
        low = self.decode(address[:half])
        high = self.decode(address[half:])
        return [self.gate(AND, x, y) for y in high for x in low]

    def select(self, indicator, vectors):
        result = self.scale(indicator[0], vectors[0])
        for bit, vector in zip(indicator[1:], vectors[1:]):
            result = self.add_if(result, bit, vector)
        return result

    def tabulate(self, coefficients, degree, count, prefix=0):
        """The values at 0, ..., count - 1 of a polynomial map.

        coefficients[prefix + S] is the coefficient vector of the monomial S."""
        if degree == 0:
            return [coefficients[prefix]] * count
        if count == 1:
            value = coefficients[prefix]
            for _ in range(degree):  # so that the number of gates is exactly as in the paper
                value = self.add(value, [0] * len(value))
            return [value]
        top = 2 ** ((count - 1).bit_length() - 1)
        lower = self.tabulate(coefficients, degree, top, prefix)
        derivative = self.tabulate(coefficients, degree - 1, count - top, prefix + top)
        return lower + [self.add(u, v) for u, v in zip(lower, derivative)]

    # Affine maps, given by the constant term and the columns.

    def all_values(self, columns):
        coefficients = {2 ** i // 2: column for i, column in enumerate(columns)}
        return self.tabulate(coefficients, 1, 2 ** (len(columns) - 1))

    def value_or_coins(self, columns, x, irregular):
        """The value at x, plus fresh coins if the wire 'irregular' is 1."""
        value = columns[0]
        fresh = self.coins(len(value))
        for bit, column in zip(x + [irregular], columns[1:] + [fresh]):
            value = self.add_if(value, bit, column)
        return value

    def candidates(self, h, count, vector, track):
        # Last drawn has priority. Return the initial vector if all draws vanish.
        missing = None
        for _ in range(count):
            candidate = self.coins(h)
            zero = self.gate(NOR, *candidate[:2])
            for bit in candidate[2:]:
                zero = self.gate(AND_NOT, zero, bit)
            vector = self.add_if(candidate, zero, vector)
            if track:
                missing = zero if missing is None else self.gate(AND, missing, zero)
        return vector, missing

    def next_vector(self, h, new_batch):
        m = (20+h-1)//h
        if new_batch:
            r = (75+h-1)//h - m
            default = [0] * (h-1) + [1]
            v = [self.candidates(h, r, default, False)[0] for _ in range(4)]
            u = self.add(v[0], v[1])
            w = self.add(v[0], v[2])
            t = self.add(self.add(u, v[2]), v[3])
            self.reserve[h] = (v[0], u, w, t, 0, 0)
        x, u, w, t, low, high = self.reserve[h]
        both = self.gate(AND, low, high)
        initial = self.add_if(self.add_if(self.add_if(x, low, u), high, w), both, t)
        vector, missing = self.candidates(h, m, initial, True)
        next_low = self.gate(XOR, low, missing)
        next_high = self.gate(XOR, high, self.gate(AND, low, missing))
        self.reserve[h] = (x, u, w, t, next_low, next_high)
        return vector

    def draw_involutions(self, dimension, draw_bits):
        involutions = []
        batched = self.p.r == 7
        if batched:
            if not hasattr(self, 'order_count'):
                self.order_count = 0
                self.reserve = {}
            new_batch = self.order_count % 240 == 0
            self.order_count += 1
        for h in range(2, dimension + 1):
            if batched:
                vector = self.next_vector(h, new_batch)
            else:
                default = [0] * (h - 1) + [1]
                vector = self.candidates(h, draw_bits // h + 1, default, False)[0]
            vector[-1] = self.gate(XOR, vector[-1], 1)
            searching = vector[-1]
            first_one = []
            for bit in vector[:-1]:
                first_one.append(self.gate(AND, searching, bit))
                searching = self.gate(AND_NOT, searching, bit)
            involutions.append((self.coins(h - 1), None))
            involutions.append((first_one, vector))
        return involutions

    def apply_involutions(self, involutions, x):
        for form, vector in involutions:
            h = len(form)
            bit = self.add_inner_product(x[h], form, x)
            if vector is None:
                x = x[:h] + [bit] + x[h + 1:]
            else:
                x = self.add_if(x, bit, vector) + x[h + 1:]
        return x

    # The encoding.

    def code_bit(self, code, block, form_values, shift):
        """The code bit of a block at a position plus the constant 'shift'."""
        bits = iter(block)
        result = next(bits)
        for formula in code.formulas:
            children = []
            for leaves in formula:
                value = None
                for leaf in leaves:
                    negated = (code.forms[leaf] & shift).bit_count() % 2
                    term = self.gate(EQUAL if negated else XOR, form_values[leaf], next(bits))
                    if value is not None:
                        term = self.gate(XOR, self.gate(AND, value, term), next(bits))
                    value = term
                children.append(value)
            result = self.gate(XOR, result, self.gate(AND, *children))
        return result

    # The field F_2[X]/(X^m + X^middle + 1).

    def expand(self, u):
        """The kar(m) linear forms of Karatsuba's method; the last is the top coefficient."""
        if len(u) == 1:
            return u
        half = (len(u) + 1) // 2
        mixed = self.expand(self.add(u, u[half:]) + u[len(u) - half:half])
        if len(u) % 2:
            mixed = mixed[:-1]
        return mixed + self.expand(u[:half]) + self.expand(u[half:])

    def recombine(self, products, m):
        """The 2m - 1 coefficients of a product, from the products of the linear forms."""
        if m == 1:
            return list(products)
        half = (m + 1) // 2
        count = karatsuba(half)[0]
        start = count - m % 2
        low = products[start:start + count]
        mixed = self.recombine(products[:start] + low[start:], half)
        low = self.recombine(low, half)
        high = self.recombine(products[start + count:], m - half)
        mixed = self.add(self.add(mixed[:m - 1], low), high + [0])
        return (low[:half] + self.add(low[half:], mixed) + [mixed[half - 1]]
                + self.add(high, mixed[half:]) + high[m - half - 1:])

    def reduce(self, polynomial, m, middle):
        while len(polynomial) > m:
            top = polynomial.pop()
            for exponent in (middle, 0):
                polynomial[exponent - m] = self.gate(XOR, polynomial[exponent - m], top)
        return polynomial

    def sum_of_products(self, pairs, m, middle):
        """The sum of the products of pairs of expanded elements, and its expansion."""
        total = None
        for u, v in pairs:
            products = [self.gate(AND, x, y) for x, y in zip(u, v)]
            total = products if total is None else self.add(total, products)
        value = self.reduce(self.recombine(total, m), m, middle)
        return value, self.expand(value)

    def square(self, u, middle):
        spread = [y for x in u for y in (x, 0)]
        return self.reduce(spread[:-1], len(u), middle)

    # Masks.

    def masks(self, seed, buckets, stage, p):
        degree = stage.theta.bit_length() - 1
        bits = seed[stage.mask_bits:stage.sampler_bits]
        bits += [0] * (-len(bits) % p.d0)
        tables = [self.all_values([[x] for x in [0] + bits[i:i + p.d0]])
                  for i in range(0, len(bits), p.d0)]
        columns, coefficients = {}, {}
        for monomial in monomials(range(p.W - stage.e), degree):
            columns[monomial] = sampler_columns(monomial, stage, stage.theta)
            total = [0] * len(columns[monomial])
            for point in monomials([i for i in range(p.W) if monomial >> i & 1], degree):
                total = [x ^ y for x, y in zip(total, columns[point])]
            value = [0] * stage.mask_bits if monomial else seed[:stage.mask_bits]
            for number, table in enumerate(tables):
                part = total[number * p.d0:(number + 1) * p.d0]
                entries = [sum((x >> k & 1) << i for i, x in enumerate(part))
                           for k in range(stage.mask_bits)]
                value = self.add(value, [table[entry][0] for entry in entries])
            coefficients[monomial] = value
        return self.tabulate(coefficients, degree, buckets)

    # Compaction and hashing.

    def compact(self, words, depth, mu):
        """Each word is the success bit of a bucket followed by its symbol."""
        if depth == 0:
            result = []
            for start in range(0, len(words), mu):
                total = [0] * (len(words[0]) - 1)
                for word in words[start:start + mu]:
                    total = self.add(word[1:], total)
                result += total
            return result
        parity = 0
        pairs = []
        for u, v in zip(words[::2], words[1::2]):
            swap = self.gate(EQUAL, parity, u[0])
            parity = self.gate(EQUAL, swap, v[0])
            if self.p.r == 7:
                total = self.add(u, v)
                left = self.add_if(u, swap, total)
                right = [self.gate(XOR, left[0], total[0])] + total[1:]
                pairs.append((left, right))
            else:
                pairs.append(self.swap_if(swap, u, v))
        first = self.compact([u for u, _ in pairs], depth - 1, mu)
        second = self.compact([v for _, v in pairs], depth - 1, mu)
        return first + second

    SPLIT = (
        (1, 0, 3, 0), (0, 0, 2, 0), (4, 0, 5, 0), (6, 0, 7, 0), (1, 0, 2, 0),
        (2, 0, 3, 0), (0, 1, 1, 0), (0, 0, 1, 1), (3, 1, 4, 0), (3, 0, 4, 1),
        (5, 1, 8, 0), (5, 0, 8, 1), (2, 0, 11, 1), (2, 0, 14, 1), (9, 0, 11, 1),
        (9, 0, 16, 1), (10, 0, 14, 1), (10, 0, 16, 1), (12, 0, 18, 2), (12, 0, 20, 2),
        (13, 0, 17, 2), (13, 0, 22, 2), (15, 0, 19, 2), (15, 0, 21, 2),
    )
    SPLIT_END = (0, 4, 8, 25, 27, 23, 24, 28, 26)

    JOIN = (
        (0, 0, 1, 0), (3, 0, 4, 0), (5, 0, 6, 0), (7, 0, 8, 0), (9, 0, 9, 2),
        (2, 0, 2, 1), (10, 0, 12, 0), (11, 0, 15, 0), (9, 4, 13, 0), (3, 0, 8, 0),
        (5, 0, 7, 0), (2, 1, 16, 0), (0, 0, 0, 2), (1, 0, 1, 2), (10, 0, 19, 0),
        (11, 0, 18, 0), (4, 3, 6, 0), (14, 0, 14, 6), (17, 0, 17, 7), (12, 0, 27, 0),
        (10, 1, 20, 0), (14, 0, 16, 1), (23, 1, 24, 0), (1, 2, 11, 0), (25, 0, 26, 2),
        (30, 2, 31, 0), (10, 3, 11, 0), (12, 3, 28, 0), (0, 4, 21, 0), (2, 4, 14, 0),
        (34, 0, 38, 6), (0, 0, 2, 0), (0, 0, 19, 0), (1, 0, 2, 0), (4, 0, 7, 0),
        (4, 0, 33, 0), (5, 0, 36, 0), (6, 0, 8, 0), (8, 0, 22, 0), (12, 0, 26, 0),
        (25, 0, 27, 0), (32, 0, 48, 0), (33, 0, 37, 0), (35, 0, 43, 0), (36, 0, 44, 0),
        (6, 0, 23, 1), (7, 0, 19, 1), (15, 1, 47, 0), (18, 0, 20, 1), (18, 0, 56, 1),
        (20, 0, 45, 1), (24, 0, 53, 1), (29, 1, 32, 0), (29, 0, 49, 1), (35, 0, 51, 1),
        (46, 1, 52, 0), (50, 0, 55, 1), (3, 2, 39, 0), (11, 2, 39, 0), (41, 2, 57, 0),
        (59, 0, 66, 2), (62, 0, 67, 2), (63, 0, 64, 2), (58, 0, 65, 3), (1, 4, 22, 0),
        (54, 4, 60, 0), (37, 8, 71, 0), (40, 8, 68, 0), (42, 8, 61, 0), (72, 0, 73, 8),
    )
    JOIN_END = (0, 77, 75, 70, 74, 69, 78, 76, 1)

    def shifted_sums(self, values, program, outputs, n):
        """Each entry is an XOR of two polynomials shifted by the given amounts."""
        rows = [(v + [0] * n)[:n] for v in values]
        for i, a, j, b in program:
            rows.append(self.add(([0] * a + rows[i])[:n], ([0] * b + rows[j])[:n]))
        return [rows[i] for i in outputs]

    def split_expand(self, value):
        widths = split_widths(len(value))
        h = widths[0]
        pieces = [value[i*h:(i+1)*h] for i in range(5)]
        raw = self.shifted_sums(pieces, self.SPLIT, self.SPLIT_END, h + 4)
        return [x for u, w in zip(raw, widths) for x in self.expand(u[:w])]

    def split_recombine(self, products, m):
        widths = split_widths(m)
        h, last = widths[:2]
        start = 0
        values = []
        for w in widths:
            end = start + karatsuba(w)[0]
            values.append(self.recombine(products[start:end], w))
            start = end
        assert start == len(products)
        pieces = self.shifted_sums(values, self.JOIN, self.JOIN_END, 2 * h + 2)
        n = 2 * h - 1
        for i in range(1, 8):
            power = 2 if i in (1, 7) else 3
            u = pieces[i][power:power + n]
            for k in ((6,) if power == 2 else (6, 1)):
                for j in range(k, n):
                    u[j] = self.gate(XOR, u[j], u[j-k])
            pieces[i] = u
        pieces[0] = pieces[0][:n]
        pieces[7] = pieces[7][:h + last - 1]
        pieces[8] = pieces[8][:2 * last - 1]
        result = pieces[0]
        for i in range(1, 9):
            overlap = len(result) - i * h
            result = result[:i*h] + self.add(result[i*h:], pieces[i]) + pieces[i][overlap:]
        assert len(result) == 2 * m - 1
        return result

    def split_sum(self, pairs, m, middle):
        total = None
        for left, right in pairs:
            term = [self.gate(AND, x, y) for x, y in zip(left, right)]
            total = term if total is None else self.add(total, term)
        value = self.reduce(self.split_recombine(total, m), m, middle)
        return value, self.split_expand(value)

    def hash(self, seed, string, stage):
        """The next seed; 'seed' is the current seed without its sampler seed."""
        m, v = stage.m, stage.v
        point, multiplier, offset = seed[:m], seed[m:m + v], seed[m + v:]
        string = string + [0] * (-len(string) % m)
        large_split = self.p.r == 7
        expand = self.split_expand if large_split else self.expand
        combine = self.split_sum if large_split else self.sum_of_products
        constants = Constants(None, None)
        fixed = constants.split_expand if large_split else constants.expand
        coefficients = [expand(string[i:i + m]) for i in range(0, len(string), m)]
        stride = isqrt(stage.C) + 1
        one = fixed(constant(1, m))
        condensed = []
        for k in range(stage.f):
            values, powers = [None, point], [one, expand(point)]
            for exponent in range(2, stride + 1):
                if exponent % 2:
                    value, forms = combine([(powers[-1], powers[1])], m, stage.m_middle)
                else:
                    value = self.square(values[exponent // 2], stage.m_middle)
                    forms = expand(value)
                values.append(value)
                powers.append(forms)
            factor = pow(2, (m - stage.eta) * k, stage.C)
            terms = [[] for _ in range(0, stage.C, stride)]
            for h, coefficient in enumerate(coefficients):
                quotient, remainder = divmod(h * factor % stage.C, stride)
                terms[quotient].append((coefficient, powers[remainder]))
            expanded = [0] * len(one)
            for pairs in reversed(terms):
                pairs.append((expanded, powers[stride]))
                value, expanded = combine(pairs, m, stage.m_middle)
            condensed += value
            for _ in range(stage.eta):
                point = self.square(point, stage.m_middle)
        expanded, multiplier = self.expand(condensed[:v]), self.expand(multiplier)
        products = []
        while len(products) < stage.output_bits:
            value, expanded = self.sum_of_products([(expanded, multiplier)], v, stage.v_middle)
            products += value
        result = self.add(condensed[v:v + stage.output_bits], products)
        return self.add(result, offset) + result[stage.offset_bits:]


class Constants(Builder):
    """Computes with the constants 0 and 1, and adds no nodes."""

    def gate(self, kind, x, y):
        return kind >> 2 * x + y & 1
