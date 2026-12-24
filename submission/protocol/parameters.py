"""Parameters of the protocol and the exact number of its nodes (Section 9)."""
from functools import lru_cache
from math import ceil, comb, isqrt


class Formulas:
    """Omit corresponding coordinates from the two halves."""
    def __init__(self, r):
        self.h = r // 2

    def __len__(self):
        return self.h

    def __iter__(self):
        h = self.h
        for i in range(h):
            left = [j for j in range(h) if j != i]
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
