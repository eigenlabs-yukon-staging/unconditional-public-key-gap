"""The messages and colors of the local rule (Section 10.3 of proof.md)."""
M = 7
LABELS = tuple(range(-M, 0)) + tuple(range(1, M + 1))
MESSAGES = range(-M, M + 1)


def psi(label, a, b):
    """The outgoing message."""
    if abs(label) == M:
        return label
    pos = min(max(label, 0) + max(a, 0) + max(b, 0), M)
    neg = min(max(-label, 0) + max(-a, 0) + max(-b, 0), M)
    return pos - neg


def is_plus(eta, label, a, b, c):
    """Whether the color C_label(a, b, c) is +1."""
    if abs(label) == M:
        return label > 0
    sums = (a + psi(label, b, c), b + psi(label, a, c), c + psi(label, a, b))
    return sum(2 * s > eta for s in sums) >= 2
