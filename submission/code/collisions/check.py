"""Verifies the bound on the entropy loss upsilon of the base code with r = 7 or r = 8 (extended Lemma 10.4).

Usage: python3 check.py ./count 7  (omit 7 for the historical r = 8)

A vector over F_2 is an integer.  A multilinear polynomial has one bit for each monomial,
and leaf v of formula t has the number 6 t + v.
"""
import hashlib
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

R = 7 if len(sys.argv) == 3 and sys.argv[2] == "7" else 8
# The vertices of a formula other than the root, as sets of leaves, by weight.
VERTICES = {1: [{v} for v in range(6)], 2: [{0, 1}, {3, 4}], 3: [{0, 1, 2}, {3, 4, 5}], 4: []}
WITHOUT = [sum(1 << m for m in range(2 ** R) if not m >> i & 1) for i in range(R)]
# These two constants affect the quality of the bound and the running time only.
FUNCTIONALS = {2: 28, 3: 16, 4: 28}
EFFORT = 37
if R == 7:
    FUNCTIONALS = {2: 15, 3: 15, 4: 21}
    EFFORT = 38


def require(condition, what):
    if not condition:
        sys.exit("FAILED: " + what)


def dot(x, y):
    return (x & y).bit_count() % 2


def pack(bits):
    return sum(bit << i for i, bit in enumerate(bits))


def omega(forms, removed):
    """The part of highest possible degree of the product of the forms at the other leaves."""
    polynomial = 1
    for v in set(range(6)) - removed:
        product = 0
        for i in range(R):
            if forms[v] >> i & 1:
                product ^= (polynomial & WITHOUT[i]) << 2 ** i
        polynomial = product
    return polynomial


def kernel(pairs):
    """The kernel of a linear map, given by the pairs (basis vector, its image)."""
    pivots, result = {}, []
    for vector, image in pairs:
        while image.bit_length() in pivots:
            other_vector, other_image = pivots[image.bit_length()]
            vector, image = vector ^ other_vector, image ^ other_image
        if image:
            pivots[image.bit_length()] = vector, image
        else:
            result.append(vector)
    return result


def functionals(formulas, k):
    """A basis of the functionals in degree 6 - k that vanish on the Omega_w of weight k."""
    tops = [omega(forms, w) for forms in formulas for w in VERTICES[k]]
    monomials = [1 << m for m in range(2 ** R) if m.bit_count() == 6 - k]
    basis = kernel((m, pack(dot(m, top) for top in tops)) for m in monomials)
    require(len(basis) + len(tops) == len(monomials), "independence at weight %d" % k)
    stream = hashlib.shake_128(bytes([k])).digest(8000)  # a pseudorandom change of basis
    for a, b in zip(stream[::2], stream[1::2]):
        if (a - b) % len(basis):
            basis[a % len(basis)] ^= basis[b % len(basis)]
    return basis


def equations(formulas, k, functional):
    """For each vertex w of weight k - 1, the linear form e -> functional(Omega'_w(e))."""
    return [pack(v not in w and dot(functional, omega(forms, w | {v})) for v in range(6)) << 6 * t
            for t, forms in enumerate(formulas) for w in VERTICES[k - 1]]


def load():
    path = Path(__file__).resolve().parent.parent / "protocol" / "data" / "blocks.json"
    data = json.loads(path.read_text())[str(R)]
    forms = [1 << i for i in range(R)]
    for i, j in data["sums"]:
        forms.append(forms[i] ^ forms[j])
    if R == 7:
        require(len(data["formulas"]) == 10 and len(data["sums"]) == 15, "seven-bit instance")
        require(all(0 <= v < len(forms) for pair in data["formulas"] for part in pair for v in part), "leaf indices")
    require(all(len(left) == len(right) == 3 for left, right in data["formulas"]), "shape")
    formulas = [[forms[i] for i in left + right] for left, right in data["formulas"]]
    return formulas, Fraction(data["upsilon"])


def upper_bound(formulas, program):
    space = kernel((1 << 6 * t + v, omega(forms, {v}))
                   for t, forms in enumerate(formulas) for v in range(6))
    print("%d formulas; K has dimension %d" % (len(formulas), len(space)), flush=True)
    if R == 7:
        require(len(space) == 39, "dimension over the binary field")
    numbers = [len(space), EFFORT]
    for k in (2, 3, 4):
        basis = functionals(formulas, k)[:FUNCTIONALS[k]]
        if R == 7:
            require(len(basis) == FUNCTIONALS[k], "functional count")
        numbers += [len(basis), len(formulas) * len(VERTICES[k - 1])]
        numbers += [pack(dot(equation, e) for e in space)
                    for functional in basis for equation in equations(formulas, k, functional)]
    output = subprocess.run([program], input=" ".join(map(str, numbers)),
                            stdout=subprocess.PIPE, text=True, check=True).stdout
    return 1 + Fraction(int(output), 2 ** 40)  # the term of e = 0 is 1


def main():
    formulas, upsilon = load()
    bound = upper_bound(formulas, sys.argv[1])
    print("expected multiplicity <= %d.%06d" % divmod(-(-bound * 10 ** 6 // 1), 10 ** 6))
    if R == 7:
        require(100543 ** 128 > 2 * 100000 ** 128, "128th root bound")
        log_lower = 2 * sum(Fraction(1, (2*i+1) * 3**(2*i+1)) for i in range(8))
        require(log_lower * Fraction(14427, 10000) > 1, "natural logarithm of 2")
        adjusted = 128 * Fraction(14427, 10000) * Fraction(543, 100000) * (bound - 1)
        require(adjusted <= upsilon, "moment charge")
    else:
        require(bound ** upsilon.denominator <= 2 ** upsilon.numerator, "the bound on upsilon")
    print("upsilon <= %s: PASS" % upsilon)


if __name__ == "__main__":
    main()
