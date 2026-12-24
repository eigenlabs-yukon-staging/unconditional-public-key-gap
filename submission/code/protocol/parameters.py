"""Parameters of the protocol and the exact number of its nodes (Section 3).

Shared by test_circuit.py (small toy circuits built explicitly) and
check_protocol.py (exact verification of Pi_2100000).
"""
import json
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path


def ceil_div(num, den):
    """Exact integer ceiling ceil(num / den) for integers num >= 0, den > 0."""
    return (num + den - 1) // den


@lru_cache(None)
def pow3(n):
    return pow(3, n)


@lru_cache(None)
def load(name):
    return json.loads((Path(__file__).parent / "data" / name).read_text())


class BaseCode:
    """The linear forms and the formulas that encode a block (Definition 2.1)."""

    def __init__(self, r, single_formula=False):
        self.r = r
        if single_formula:
            assert r >= 4
            self.sums = []
            # Canonical left-caterpillar binary tree [[0, 1, ..., r - 4], [r - 3]] (Section 8.1)
            self.formulas = None
            self.forms = None
            self.and_gates = r - 3
            self.b = 2 * self.and_gates + 1
            self.gates = 3 * self.and_gates + 1
        else:
            data = load("blocks.json")[str(r)]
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
        if "w" in data:
            self.w = data["w"]
            self.sampler_modulus = None
        else:
            self.sampler_modulus = sum(1 << i for i in data["sampler_field"])
            self.w = max(data["sampler_field"])
        self.sampler_bits = self.mask_bits + (p.theta - 1) * self.w
        self.mu = data["mu"]
        self.f = data["f"]
        self.m, self.m_middle = data["m"]
        self.v, self.v_middle = data["v"]
        self.eta = data["eta"]
        self.log3_C = data["log3_C"]
        self.C = pow3(self.log3_C)
        self.offset_bits = None  # set by Parameters
        self.output_bits = None


class Parameters:
    """All parameters except the number of groups Gamma."""

    def __init__(self, data, single_formula=False):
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
        self.code = BaseCode(self.r, single_formula=single_formula)
        self.e_max = len(self.classes[0])
        self.a = self.c0 + self.r - self.g
        self.row_bits = self.lam * self.code.b
        self.unit_blocks = self.lam * (1 << self.g)
        self.group_bits = self.row_bits << (self.g + self.e_max + self.a)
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
    return (1 << bits) + decoder_gates((bits + 1) // 2) + decoder_gates(bits // 2)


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


def secret_nodes(p):
    """Nodes of Alice and of Bob for the secrets of one bucket."""
    a, r = p.a, p.r
    alice = (r << (a + 1)) + (r + 4) * ball(a, 2) + (4 * r + 2) * (a + 1) + 5 * r
    bob = (r << a) + a + (a + 1) * p.g
    bob += sum((4 * h - 1) * ((p.W + p.k1) // h) + 6 * h * h + 3 * h - 3 for h in range(2, a + 1))
    return alice, bob


def saved_gates(p):
    """Gates that Alice and Bob save in one group at the switches between two classes."""
    pairs = sum(1 << (p.e_max - len(y) - 1) for y in p.parents)
    return [pairs * p.r * ((1 << p.a) - ball(p.a, degree)) for degree in (2, 1)]


def routing_nodes(p, e):
    """Nodes of either party for the switches that are counted for a bucket."""
    return (e * (4 * p.unit_blocks + 4 * p.r + 2 * e - 1)) << (p.a - 1)


def bucket_nodes(p, stage):
    """Nodes of Alice and of Bob for one bucket in one stage."""
    a, r, g, e, blocks = p.a, p.r, p.g, stage.e, p.unit_blocks
    selection = decoder_gates(a - 1) + ((1 << (a + 1)) + 1) * (blocks + e)
    selection += g + decoder_gates(g) + (1 << g) + 2 * blocks - p.lam
    messages = stage.mask_bits - p.c0 + 5 * e + 2
    hulls = (0, 4 * a + 2, 14 * a + 4, 24 * a + 8)[stage.index]
    revealed = sum(len(p.labels[y]) * (2 * (a + len(y) - first_difference(y, stage.word)) + 1)
                   for y in stage.earlier_classes)
    common = selection + messages + hulls + revealed
    return (common + r + (2 * a + 3) * len(stage.label),
            common + 3 * a * a + 4 * a - 2 + (2 * a + 3) * g)


@lru_cache(None)
def _hash_stride_terms(log3_C, m):
    C = pow(3, log3_C)
    stride = isqrt(C) + 1
    mul_m = multiplication_gates(m)
    kar_m, rec_m = karatsuba(m)
    return (stride - 1 + ceil_div(C, stride)) * mul_m - (stride // 2) * (kar_m + rec_m)


def stage_nodes(p, stage, groups):
    """Exact nodes of either party for the masks, the compaction and the hash of a stage."""
    buckets = groups * stage.buckets_per_group
    degree = p.theta.bit_length() - 1
    tables = ceil_div((p.theta - 1) * stage.w, p.d0)
    masks = tables * ((1 << p.d0) + stage.mask_bits * ball(p.W - stage.e, degree))
    masks += degree * stage.mask_bits * buckets

    lists = 1 << p.kappa
    length = ceil_div(buckets, lists)
    windows = ceil_div(buckets, stage.mu * lists)
    compaction = lists * length * (p.kappa * (2 * p.lam + 3) + p.lam)

    m, v = stage.m, stage.v
    coefficients = ceil_div(windows * p.lam * lists, m)
    kar_m = karatsuba(m)[0]
    kar_v = karatsuba(v)[0]
    forms = (coefficients + stage.f) * (kar_m - m) + 2 * (kar_v - v)
    evaluation = (2 * coefficients * kar_m + stage.eta * (2 * m - 2)
                  + _hash_stride_terms(stage.log3_C, m))
    output = ceil_div(stage.output_bits, v) * multiplication_gates(v)
    output += stage.output_bits + stage.offset_bits
    return masks + compaction + forms + stage.f * evaluation + output


def nodes(p, groups):
    """The exact numbers of nodes (coins + gates) of Alice and of Bob (Lemma 3.1)."""
    per_group = ((p.unit_blocks * p.code.gates + len(p.code.sums)) << (p.a + p.e_max))
    per_group += sum(routing_nodes(p, len(y)) << (p.e_max - len(y)) for y in p.classes)
    common = groups * per_group + sum(stage_nodes(p, s, groups) for s in p.stages)
    sec_a, sec_b = secret_nodes(p)
    sav_a, sav_b = saved_gates(p)
    bkt_a = sum(s.buckets_per_group * bucket_nodes(p, s)[0] for s in p.stages)
    bkt_b = sum(s.buckets_per_group * bucket_nodes(p, s)[1] for s in p.stages)
    alice = (sec_a << p.e_max) - sav_a + bkt_a
    bob = (sec_b << p.e_max) - sav_b + bkt_b
    return groups * (p.group_bits + alice) + p.first_seed_bits + common, groups * bob + common


def size(p, groups):
    return sum(nodes(p, groups))


def transcript_bits(p, groups):
    messages = sum(s.buckets_per_group * (s.mask_bits - p.c0) for s in p.stages)
    return groups * (p.group_bits + messages) + p.first_seed_bits


def message_bound(p):
    return 1 + sum(2 + 2 * ((s.e + 1) // 2) for s in p.stages)


def pi_2100000_spec():
    """The explicit parameter set for Pi_2100000 (Section 8)."""
    L_EXP = 2100000
    m = 2 * (3 ** 15)   # 28,697,814; X^m + X^(m/2) + 1 is irreducible over F_2
    log3_C = 1324953    # 3^1324953 > 2^2100000 > 3^1324952
    classes = [format(i, "04b") for i in range(16)]
    stage_data = {
        "w": m,
        "mu": 1,
        "f": 7,
        "m": [m, m // 2],
        "v": [m, m // 2],
        "eta": L_EXP + 70,
        "log3_C": log3_C,
    }
    return {
        "r": 1000000,
        "lambda": 1000000,
        "g": 0,
        "c0": 0,
        "theta": 2,
        "W": L_EXP,
        "k1": 64,
        "d0": 1,
        "kappa": 0,
        "key_bits": 128,
        "classes": classes,
        "labels": [FOUR_LABELS] * 16,
        "stages": [stage_data] * 64,
    }
