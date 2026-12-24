"""The patterns for free stars and pairs (../stars.md), as instructions for clusters.c.

Types describe a closed lower and upper bound on the outgoing message and
the interval of possible reverse messages certified for the given pattern.
The empty pattern also accepts an unresolved arc, with bounds -6 to 6.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import product

from check import LABELS, MESSAGES, is_plus, psi
from functools import cache
psi=cache(psi)
is_plus=cache(is_plus)

END, VERTEX, EDGE = range(3)  # as in clusters.c
EMPTY = 0


class Instructions:
    def __init__(self):
        self.numbers = []
        self.types = [[(m,m,frozenset(MESSAGES)) for m in MESSAGES]+[(-6,6,frozenset(MESSAGES))]]

    def vertex(self, colour, *cases):
        """A new table: u has this color, and the two branches behind u match one of the
        given pairs of tables, in either order.  Different cases must exclude each other,
        and so must the two tables of a case unless they are the same table."""
        target, types = len(self.types), []
        for left, right in cases:
            right_sets = defaultdict(int)
            for (l, label), (i, (a, A, back_a)), (j, (b, B, back_b)) in product(
                    enumerate(LABELS), enumerate(self.types[left]), enumerate(self.types[right])):
                back = frozenset(c for c in MESSAGES if is_plus(1, label, a if colour>0 else A, b if colour>0 else B, c) == (colour > 0)
                                 and psi(label, b, c) in back_a and psi(label, a, c) in back_b and psi(label,B,c) in back_a and psi(label,A,c) in back_b)
                if back:
                    lo,hi=psi(label,a,b),psi(label,A,B)
                    if hi>lo:
                        if colour>0:hi=6
                        else:lo=-6
                    new=(lo,hi,back)
                    if new not in types:
                        types.append(new)
                    right_sets[l, types.index(new), i] |= 1 << j
            left_sets = defaultdict(int)  # collect the terms into products of two sums
            for (l, t, i), right_set in right_sets.items():
                left_sets[l, t, right_set] |= 1 << i
            self.numbers += [VERTEX, target, left, right, 1 if left == right else 2, len(left_sets)]
            for (l, t, right_set), left_set in left_sets.items():
                self.numbers += [l, left_set, right_set, t]
        assert len(types)<=30 and all(len(b)==max(b)-min(b)+1 for _,_,b in types)
        self.types.append(types)
        return target

    def edge(self, left, right):
        """Asks for the probability that the branches of an arc and of its reverse match."""
        pairs = [(i, j) for i, (a, A, back_a) in enumerate(self.types[left])
                 for j, (b, B, back_b) in enumerate(self.types[right]) if b in back_a and B in back_a and a in back_b and A in back_b]
        self.numbers += [EDGE, left, right, len(pairs)] + [i for pair in pairs for i in pair]


def free_stars_and_pairs():
    """The instructions, and for each line of their output a name and the claimed bound."""
    program = Instructions()
    vertex = program.vertex
    coloured = {s: vertex(s, (EMPTY, EMPTY)) for s in (1, -1)}

    # Here u and v have the same color s, and the name describes u.
    interior = {s: vertex(s, (coloured[s], coloured[s])) for s in (1, -1)}
    boundary = {s: vertex(s, (coloured[s], coloured[-s])) for s in (1, -1)}
    negative_not_centre = vertex(-1, (interior[-1], interior[-1]), (interior[-1], boundary[-1]),
                                 (coloured[-1], coloured[1]))
    positive_interior_not_centre = vertex(1, (interior[1], interior[1]), (interior[1], boundary[1]))

    # Here u and v have different colors.
    negative_in_no_star = vertex(-1, (negative_not_centre,) * 2)
    positive_in_no_star_or_pair = vertex(1, (positive_interior_not_centre,) * 2)

    # Boundary vertices u of the color of v, whose neighbor of the other color is as above.
    positive_end = vertex(1, (coloured[1], negative_in_no_star))
    negative_end = vertex(-1, (coloured[-1], positive_in_no_star_or_pair))

    events = [('negative star', '0.0007126', vertex(-1, (boundary[-1],) * 2), boundary[-1]),
              ('positive star', '0.0010261', vertex(1, (positive_end,) * 2), positive_end),
              ('positive pair', '0.0018432', positive_end, positive_end),
              ('negative pair', '0.0018432', negative_end, negative_end)]
    for _, _, left, right in events:
        program.edge(left, right)
    return program.numbers + [END], [(name, Fraction(bound)) for name, bound, _, _ in events]

