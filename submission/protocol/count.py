"""Parameters of the protocol and the exact number of its nodes (Section 9)."""
from functools import lru_cache
from math import ceil, comb, isqrt


class Formulas:
    """Omit corresponding coordinates from the two halves."""
    def __init__(self, r):
        self.h = r // 2

    def __len__(self):
        return self.h*(self.h-1)//2

    def __iter__(self):
        h = self.h
        for i in range(h):
            for k in range(i+1,h):
                left = [j for j in range(h) if j != i and j != k]
                yield (left, [h+j for j in left])


class BaseCode:
    """The linear forms and the formulas that encode a block."""

    def __init__(self, r):
        data = {"sums": [], "formulas": Formulas(r)}
        self.r = r
        self.sums = data["sums"]
        self.formulas = data["formulas"]
        self.forms = [1 << i for i in range(r)]
        for i, j in self.sums:
            self.forms.append(self.forms[i] ^ self.forms[j])
        self.and_gates = sum(len(left) + len(right) - 1 for left, right in self.formulas)
        self.b = 2 * self.and_gates + 1
        self.gates = 3 * self.and_gates + len(self.formulas)


FOUR_LABELS = ["00", "01", "10", "11"]


class Stage:
    def __init__(self, p, word, index, data):
        self.data = data
        self.word = word    # the class
        self.index = index  # i_j, the number of earlier stages of the class
        self.label = p.labels[word][index]
        self.earlier_classes = p.classes[:p.classes.index(word)]
        self.e = len(word)
        self.buckets_per_group = 2 ** (p.e_max - self.e)
        self.mask_bits = 2 * (p.r + p.c0 + self.e) + len(self.label)
        self.sampler_modulus = sum(1 << i for i in data["sampler_field"])
        self.w = max(data["sampler_field"])
        self.sampler_bits = self.mask_bits + (p.theta - 1) * self.w
        self.mu = data["mu"]
        self.f = data["f"]
        self.m, self.m_middle = data["m"]
        self.v, self.v_middle = data["v"]
        self.eta = data["eta"]
        self.C = 3 ** data["log3_C"]
        self.chi = data.get("chi")  # chi and nu are used only in the analysis
        self.nu = data.get("nu")
        self.offset_bits = None  # set by Parameters
        self.output_bits = None


class Parameters:
    """All parameters except the number of groups."""

    def __init__(self, data):
        self.r = data["r"]
        self.lam = data["lambda"]
        self.g = data["g"]
        self.c0 = data["c0"]
        self.classes = data["classes"]
        self.labels = dict(zip(self.classes, data.get("labels", [FOUR_LABELS] * len(self.classes))))
        self.parents = [y[:-1] for y in self.classes  # the y for which y0 and y1 are classes
                        if y[-1] == "0" and y[:-1] + "1" in self.classes]
        self.theta = data["theta"]
        self.W = data["W"]
        self.k1 = data["k1"]
        self.d0 = data["d0"]
        self.kappa = data["kappa"]
        self.key_bits = data["key_bits"]
        self.code = BaseCode(self.r)
        self.e_max = len(self.classes[0])
        self.a = self.c0 + self.r - self.g
        self.row_bits = self.lam * self.code.b
        self.unit_blocks = self.lam * 2 ** self.g
        self.group_bits = self.row_bits * 2 ** (self.g + self.e_max + self.a)
        names = [(word, i) for word in self.classes for i in range(len(self.labels[word]))]
        self.stages = [Stage(self, *name, stage)
                       for name, stage in zip(names, data["stages"], strict=True)]
        seed_bits = offset_bits = self.key_bits
        for stage in reversed(self.stages):
            stage.output_bits = seed_bits
            stage.offset_bits = offset_bits
            seed_bits = stage.sampler_bits + stage.m + stage.v + offset_bits
            offset_bits = stage.sampler_bits
        self.first_seed_bits = seed_bits


def first_difference(word, other):
    return next(i + 1 for i, (x, y) in enumerate(zip(word, other)) if x != y)


def ball(dimension, weight):
    return sum(comb(dimension, i) for i in range(weight + 1))


@lru_cache(None)
def decoder_gates(bits):
    if bits < 2:
        return bits
    return 2 ** bits + decoder_gates((bits + 1) // 2) + decoder_gates(bits // 2)


@lru_cache(None)
def karatsuba(m):
    """kar(m) and rec(m): the number of products, and of gates that recombine them."""
    if m == 1:
        return 1, 0
    low, high = karatsuba((m + 1) // 2), karatsuba(m // 2)
    return 2 * low[0] + high[0] - m % 2, 2 * low[1] + high[1] + 3 * m - 4


def multiplication_gates(m):
    products, recombination = karatsuba(m)
    return 2 * products + recombination + m - 2


"""Circuit components of Section 9.

A wire is an integer: 0 and 1 are the constants, and nodes are numbered from 2.
A vector or a number is a list of wires, least significant bit first.
A gate of type f on the wires x, y has as its value bit 2x + y of f.
"""
from itertools import combinations
from math import isqrt


XOR, AND, OR, NOR, AND_NOT, EQUAL = 6, 8, 14, 1, 4, 9


def constant(value, length):
    return [value >> i & 1 for i in range(length)]


def sampler_columns(bucket, stage, theta):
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
    return [sum(1 << i for i in subset)
            for size in range(degree + 1) for subset in combinations(variables, size)]


class Circuit:

    def __init__(self, emit):
        self.emit = emit
        self.last = 1

    def node(self, *description):
        self.emit(description)
        self.last += 1
        return self.last


class Builder:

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
        value = columns[0]
        fresh = self.coins(len(value))
        for bit, column in zip(x + [irregular], columns[1:] + [fresh]):
            value = self.add_if(value, bit, column)
        return value

    def draw_involutions(self, dimension, draw_bits):
        involutions = []
        for h in range(2, dimension + 1):
            vector = [0] * (h - 1) + [1]
            for _ in range(draw_bits // h + 1):  # from the last candidate to the first
                candidate = self.coins(h)
                zero = self.gate(NOR, *candidate[:2])
                for bit in candidate[2:]:
                    zero = self.gate(AND_NOT, zero, bit)
                vector = self.add_if(candidate, zero, vector)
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
        if len(u) == 1:
            return u
        half = (len(u) + 1) // 2
        mixed = self.expand(self.add(u, u[half:]) + u[len(u) - half:half])
        if len(u) % 2:
            mixed = mixed[:-1]
        return mixed + self.expand(u[:half]) + self.expand(u[half:])

    def recombine(self, products, m):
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
        degree = p.theta.bit_length() - 1
        bits = seed[stage.mask_bits:stage.sampler_bits]
        bits += [0] * (-len(bits) % p.d0)
        tables = [self.all_values([[x] for x in [0] + bits[i:i + p.d0]])
                  for i in range(0, len(bits), p.d0)]
        columns, coefficients = {}, {}
        for monomial in monomials(range(p.W - stage.e), degree):
            columns[monomial] = sampler_columns(monomial, stage, p.theta)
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
            pairs.append(self.swap_if(swap, u, v))
        first = self.compact([u for u, _ in pairs], depth - 1, mu)
        second = self.compact([v for _, v in pairs], depth - 1, mu)
        return first + second

    def hash(self, seed, string, stage):
        m, v = stage.m, stage.v
        point, multiplier, offset = seed[:m], seed[m:m + v], seed[m + v:]
        string = string + [0] * (-len(string) % m)
        coefficients = [self.expand(string[i:i + m]) for i in range(0, len(string), m)]
        stride = isqrt(stage.C) + 1
        one = Constants(None, None).expand(constant(1, m))
        condensed = []
        for k in range(stage.f):
            values, powers = [None, point], [one, self.expand(point)]
            for exponent in range(2, stride + 1):
                if exponent % 2:
                    value, forms = self.sum_of_products([(powers[-1], powers[1])], m, stage.m_middle)
                else:
                    value = self.square(values[exponent // 2], stage.m_middle)
                    forms = self.expand(value)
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
                value, expanded = self.sum_of_products(pairs, m, stage.m_middle)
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

    def gate(self, kind, x, y):
        return kind >> 2 * x + y & 1


"""Construction 8.6 with the parameters of count.py. Call build(p, groups, emit).

Nodes are numbered from 2 in the order of printing. "c P" is a coin of party P,
and "g P f x y" is a gate of P (see gate conventions above). The last line lists the key
wires of Alice and then those of Bob.
"""
from itertools import combinations



class Bucket:

    def __init__(self, word, group, index):
        self.word = word
        self.group = group
        self.index = index  # of its segment within a tile
        self.stored = []    # for each tile, the code bits of a unit and e switch bits
        self.hull = []      # pairs (p, x), with repetitions
        self.descents = []  # one for each finished stage


class Party(Builder):
    def __init__(self, circuit, owner, p):
        super().__init__(circuit, owner)
        self.p = p
        self.buckets = {}
        self.seed = None

    def precompute(self, group, randomiser):
        p = self.p
        buckets = [Bucket(word, group, index)
                   for word in p.classes for index in range(2 ** (p.e_max - len(word)))]
        maps = {(b.word, b.index): self.draw_positions(b) for b in buckets}
        for (word, index), coefficients in maps.items():
            if word[:-1] in p.parents and word[-1] == "1":  # replace it by the sum of two maps
                for monomial, vector in maps[word[:-1] + "0", index].items():
                    coefficients[monomial] = self.add(coefficients[monomial], vector)
        tables = {name: self.tabulate(maps[name], self.degree, 2 ** p.a) for name in maps}
        prefixes = {word[:i] for word in p.classes for i in range(len(word))}
        switches = [(prefix, index) for prefix in sorted(prefixes, key=lambda y: (len(y), y))
                    for index in range(2 ** (p.e_max - len(prefix) - 1))]
        for tile in range(2 ** p.a):
            bits = dict(zip(switches, self.coins(len(switches))))
            down = {name: table[tile] for name, table in tables.items()}
            for y, i in reversed(switches):
                swap = self.swap_given_sum if y in p.parents else self.swap_if
                pair = swap(bits[y, i], down[y + "0", i], down[y + "1", i])
                down[y, 2 * i], down[y, 2 * i + 1] = pair
            up = {}
            for unit in range(2 ** p.e_max):
                first = ((group * 2 ** p.a + tile) * 2 ** p.e_max + unit) * p.unit_blocks
                up["", unit] = self.encode(randomiser[first:first + p.unit_blocks], down["", unit])
            for y, i in switches:
                left, right = self.swap_if(bits[y, i], up[y, 2 * i], up[y, 2 * i + 1])
                up[y + "0", i] = left + [bits[y, i]]
                up[y + "1", i] = right + [bits[y, i]]
            for bucket in buckets:
                bucket.stored.append(up[bucket.word, bucket.index])
        for bucket in buckets:
            self.buckets[bucket.word, group, bucket.index] = bucket

    def encode(self, blocks, position):
        values = list(position)
        for i, j in self.p.code.sums:
            values.append(self.gate(XOR, values[i], values[j]))
        return [self.code_bit(self.p.code, block, values, self.shift(i // self.p.lam))
                for i, block in enumerate(blocks)]

    def in_a_hull(self, bucket, point, tile):
        result = 0
        for pair in bucket.hull:
            hit = self.gate(OR, self.equal(pair, point), self.equal(pair[self.p.a:], tile))
            result = self.gate(OR, result, hit)
        return result

    def update_hull(self, bucket, index, pair, irregular):
        if index == 0:
            bucket.hull.append(pair)
        elif index + 1 < len(self.p.labels[bucket.word]):
            direction = [self.gate(AND_NOT, x, irregular) for x in self.add(pair, bucket.hull[0])]
            bucket.hull += [self.add(old, direction) for old in bucket.hull]


class Alice(Party):
    degree = 2  # of her position as a function of the tile

    def shift(self, row):
        return row

    def draw_positions(self, bucket):
        p, gate = self.p, self.gate
        bucket.positions = {label: self.coins(p.r) for label in p.labels[bucket.word]}
        z00, z01, z10, z11 = (bucket.positions[value if value in bucket.positions else value[0]]
                              for value in FOUR_LABELS)
        first, second = self.add(z00, z10), self.add(z00, z01)
        both = self.add(first, self.add(z01, z11))
        columns = bucket.affine_map = [self.coins(2) for _ in range(p.a + 1)]
        coefficients = {}
        # The coefficient of x_i x_j in the product of the two bits of lab(x), where x_0 = 1.
        for i, j in [(0, 0)] + list(combinations(range(p.a + 1), 2)):
            factor = gate(XOR, columns[i][1], columns[j][1] if i == 0 else 0)
            bit = gate(XOR, gate(AND, columns[i][0], columns[j][1]), gate(AND, columns[j][0], factor))
            value = self.scale(bit, both)
            if i == 0:
                value = self.add_if(self.add_if(value, columns[j][0], first), columns[j][1], second)
            coefficients[2 ** i // 2 + 2 ** j // 2] = value
        coefficients[0] = self.add(coefficients[0], z00)
        return coefficients


class Bob(Party):
    degree = 1

    def shift(self, row):
        return 0

    def draw_positions(self, bucket):
        p = self.p
        bucket.involutions = self.draw_involutions(p.a, p.W + p.k1)
        bucket.translation = self.coins(p.a)
        bucket.affine_map = [self.coins(p.g) for _ in range(p.a + 1)]
        columns = [bucket.translation]
        for i in range(p.a):
            involutions = [pair for pair in bucket.involutions if len(pair[0]) >= i]
            columns.append(self.apply_involutions(involutions, constant(1 << i, p.a)))
        return {2 ** i // 2: (bucket.affine_map[i] + columns[i])[:p.r] for i in range(p.a + 1)}


class Descent:

    def __init__(self, party, bucket, stage, position, point, reply, irregular, label):
        p = party.p
        tile = reply[p.g:]
        self.party = party
        self.word = stage.word
        party.update_hull(bucket, stage.index, point + tile, irregular)
        right_label = party.gate(1 << int(stage.label[0] + stage.label[-1], 2), label[0], label[-1])
        self.active = party.gate(AND_NOT, right_label, irregular)
        indicator = party.decode(tile[1:])
        even, odd = (party.select(indicator, bucket.stored[i::2]) for i in (0, 1))
        self.stored = party.add_if(even, tile[0], party.add(even, odd))
        self.row = party.add(position[:p.g], reply)
        self.tile = tile
        self.halves = constant(bucket.index, p.e_max - stage.e)[::-1]  # from the tile downwards
        self.revealed = {}
        self.earlier = []
        for word in stage.earlier_classes:
            index = bucket.index >> (len(word) - stage.e)
            self.earlier += party.buckets[word, bucket.group, index].descents
        bucket.descents.append(self)

    def send(self, h, mask_bit):
        gate = self.party.gate
        for other in self.earlier:
            if first_difference(other.word, self.word) == h + 1:
                start = self.party.p.e_max - len(other.word)
                hit = self.party.equal(self.tile + self.halves[start:],
                                       other.tile + other.halves[start:], other.revealed[h])
                self.active = gate(AND_NOT, self.active, hit)
        self.revealed[h] = self.active
        noise = gate(AND_NOT, self.party.coins(1)[0], self.active)
        switch = self.stored[self.party.p.unit_blocks + h]
        bit = gate(EQUAL if self.word[h] == "1" else XOR, switch, noise)
        self.halves.append(bit)
        return gate(XOR, bit, mask_bit)

    def receive(self, masked_bit, mask_bit):
        gate = self.party.gate
        agree = gate(EQUAL, self.halves[-1], gate(XOR, masked_bit, mask_bit))
        self.active = gate(AND, self.active, agree)

    def result(self):
        party, p = self.party, self.party.p
        rows = [self.stored[i:i + p.lam] for i in range(0, p.unit_blocks, p.lam)]
        return [self.active] + party.select(party.scale(self.active, party.decode(self.row)), rows)


def exchange(alice, bob, stage, number, mask_a, mask_b):
    p = alice.p
    name = (stage.word, *divmod(number, stage.buckets_per_group))
    bucket_a, bucket_b = alice.buckets[name], bob.buckets[name]
    reply_start = p.r + p.c0  # places in the mask
    label_start = 2 * reply_start

    position_a = bucket_a.positions[stage.label]
    position_b = bob.add(alice.add(position_a, mask_a), mask_b)
    point_a = position_a[p.g:] + mask_a[p.r:reply_start]
    point_b = position_b[p.g:] + mask_b[p.r:reply_start]

    fresh = bob.coins(p.a)
    irregular_b = bob.in_a_hull(bucket_b, point_b, fresh)
    tile = bob.add(point_b, bucket_b.translation)
    tile = bob.apply_involutions(bucket_b.involutions[::-1], tile)
    tile = bob.add_if(tile, irregular_b, bob.add(tile, fresh))
    reply_b = bob.value_or_coins(bucket_b.affine_map, tile, irregular_b) + tile
    reply_a = alice.add(bob.add(reply_b, mask_b[reply_start:]), mask_a[reply_start:])

    irregular_a = alice.in_a_hull(bucket_a, point_a, reply_a[p.g:])
    label_map = [column[:len(stage.label)] for column in bucket_a.affine_map]
    label_a = alice.value_or_coins(label_map, reply_a[p.g:], irregular_a)
    label_b = bob.add(alice.add(label_a, mask_a[label_start:]), mask_b[label_start:])

    descent_a = Descent(alice, bucket_a, stage, position_a, point_a, reply_a, irregular_a, label_a)
    descent_b = Descent(bob, bucket_b, stage, position_b, point_b, reply_b, irregular_b, label_b)
    for h in reversed(range(stage.e)):
        place = label_start + len(stage.label) + 2 * h
        sent_a = descent_a.send(h, mask_a[place])
        sent_b = descent_b.send(h, mask_b[place + 1])
        descent_a.receive(sent_b, mask_a[place + 1])
        descent_b.receive(sent_a, mask_b[place])
    return descent_a.result(), descent_b.result()


def build(p, groups, emit):
    circuit = Circuit(emit)
    alice, bob = Alice(circuit, "A", p), Bob(circuit, "B", p)
    randomiser = [alice.coins(p.code.b) for _ in range(groups * p.group_bits // p.code.b)]
    alice.seed = bob.seed = alice.coins(p.first_seed_bits)
    for party in (alice, bob):
        for group in range(groups):
            party.precompute(group, randomiser)
    for stage in p.stages:
        buckets = groups * stage.buckets_per_group
        masks_a = alice.masks(alice.seed, buckets, stage, p)
        masks_b = bob.masks(bob.seed, buckets, stage, p)
        results = [exchange(alice, bob, stage, i, masks_a[i], masks_b[i]) for i in range(buckets)]
        padding = [[0] * (p.lam + 1)] * (-buckets % 2 ** p.kappa)
        for party, words in zip((alice, bob), zip(*results)):
            string = party.compact(list(words) + padding, p.kappa, stage.mu)
            party.seed = party.hash(party.seed[stage.sampler_bits:], string, stage)
    return alice.seed, bob.seed


"""Exact instance and count. Only emit_protocol attempts to enumerate the circuit."""
from fractions import Fraction as Q
from math import gcd, isqrt

A = 131072
RHO = Q("1.323520")
LIMIT = Q("5.2941008")
r = 65380
e = 48
B = 2**e
K = 4*B
lam = 4*r
numform = (r//2)*(r//2-1)//2
I = numform*(r-5)
b = 2*I + 1
L = lam*b
mask = 2*(r+e)+2
m = 2*3**13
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
    code = lam*(3*I + numform)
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
    assert total<=budget and (RHO+Q(".0000001"))*budget<=LIMIT*q
    assert q>=2**7870 and seed*2**150<q
    assert B*groups*r*2**108 <= 2**(W+k1+1)
    # Extraction with pairwise independence and the cutoff 2^-108.
    nu = 2**120
    chi = 5*r+120
    T = f*m-v+(up(seed,v)-1).bit_length()+43
    assert (T+108)*2<=nu*chi
    assert (f-1)*C*2**108<=2**eta
    assert 152*C*2**(T+(f-1)*eta+108)<=2**(f*m)
    assert (nu*chi*2**mask+216)*2**40 < q
    assert 2**38 < L and (K+6)*2**100 < 2**r
    # Replay, small cells, martingale and local dependence.
    eps=Q(1,10**9)
    assert 16*up(200*n,K)*10**12 < 3*n
    assert Q(1,2**36)+Q(2,2**100)+Q(108,n) < eps/20
    assert Q(seed+1,n)+Q(3,10**12)+eps/20<eps/10
    assert 2*n>120*10**18*2**7772*13*32**2 and n>121*12*10**18
    assert 6*isqrt(n)+7 < n//10**11
    assert 4*up(n,10**10) < n//4 and 2*up(n,10**9)<n//4
    assert 3*(LIMIT+eps/5-1+eps+Q(1,n))<13
    # Bounds on both directional hidden lengths at each input passing the code test.
    p0 = Q(".0791989")/2
    neg, pos = Q(".0006415"), Q(".0010574")
    g, delta = pos+neg, pos-neg
    cap, other = Q(".0027089"), Q(".0071125")
    drift = Q(".001513")
    # H bounds every actual neutral rate from above, p bounds the code multiplier below.
    H = drift/3-delta/6
    decay = Q(".00012")
    assert H-decay>=delta/2
    assert drift>=(3+eps)*delta and 3*decay<=drift-delta/2
    low = cap-H
    h = low+drift
    high = h+drift
    reserve = H/cap
    assert pos>neg>0 and low>=max(g,2*pos)
    assert low<=cap*(1-reserve) and high<=other*(1-reserve) and g+H<=cap
    assert max(high/10,Q(".393")*drift)<=neg
    assert drift>=(1+eps)*delta
    p = p0-h-H
    alpha = Q(".205")*h
    beta = Q(".0044")*p
    unit = alpha+beta
    assert p==Q(".03537755") and 0<h<=Q(".12")*p and low<=Q(".10")*p
    assert Q(".410")*low>=unit and Q(".09")*h>=2*beta
    deficit = 2*alpha+beta-g
    assert deficit>0 and g>unit and Q("1.30237")**5<4
    assert (Q(".598")/Q(".64"))**2500*2**123 < 1
    J = max(2*high+g,3*H,drift+3*H)
    affine = 2*drift+unit
    assert p >= drift+2*J+affine
    assert Q(".6")*p >= J+3*H+2*drift+affine
    for ell, bonuses in enumerate([(".028",".180"),(".145",".183"),(".248",".248")]):
        for k, bonus in enumerate(bonuses,1):
            for missing in range(3-ell):
                bn=Q(".145") if (ell,k)==(0,1) and missing else Q(bonus)
                charge = 3+missing if missing else 1+(ell>0)
                assert g*(1-ell+missing)+p*bn >= unit*charge+delta*ell+drift*k
    x,y=Q(".12796999"),Q(".04975")
    assert x*decay>=deficit
    assert p*y+Q(".205")*low-g>=delta+max(0,beta-Q(".045")*low)/2+deficit/2
    assert 1-Q(".5000009")-3*p0 > 2*delta+drift
    bad = Q("1.2")*eps
    assert (1-eps)*Q(".12797")-2*eps-3*bad-Q(1,10**11)>x
    edges = 3*(LIMIT-1+eps/5)
    hidden = (Q(".4999991") - p0*edges + g*(LIMIT-3-7*bad)
              + p*x + 2*alpha + beta*(1-eps) - h*eps
              - (6*unit+6*delta+4*drift)*bad)
    assert hidden>4*eps
    assert 2*(Q(17,16)*(Q(1,2**45)+K*Q(1,2**100))+2*Q(1,2**108)) < Q(1,2**40)
    print("A, gap, circuit coefficient:",A,RHO,LIMIT)
    print("r, formulas, internal vertices, b, L:", r,numform,I,b,L)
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
