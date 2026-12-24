"""Small structural replay of the actual group loops, independent of security."""
from circuit import build
from parameters import Parameters, nodes
from forest import Forest


class TracedForest(Forest):
    def __init__(self):
        super().__init__(2,0,5)
        self.rows = {"A":0, "B":0}
        self.bits = {"A":0, "B":0}
        self.current = {}

    def inputs(self, party, coeffs, position):
        before = party.circuit.last
        values = super().inputs(party,coeffs,position)
        assert party.circuit.last-before == self.extra
        self.rows[party.owner] += 1
        self.current[party.owner] = values
        return values

    def bit(self, party, block, values):
        assert self.current[party.owner] is values
        before = party.circuit.last
        out = super().bit(party,block,values)
        assert party.circuit.last-before == self.gates
        self.bits[party.owner] += 1
        return out


def trace(lam):
    forest = TracedForest()
    stage = {"sampler_field":[18,9,0], "mu":1, "f":32, "m":[11,2],
             "v":[6,1], "eta":1, "log3_C":1}
    p = Parameters({"r":5, "lambda":lam, "g":0, "c0":0, "forest":forest,
                    "theta":8, "W":4, "k1":1, "d0":1, "kappa":0, "key_bits":1,
                    "classes":["0","1"], "stages":[stage]*8})
    counts = {"A":0,"B":0}
    def emit(node):
        counts[node[1]] += 1
    build(p,1,emit)
    assert (counts["A"],counts["B"]) == nodes(p,1)
    for who in "AB":
        assert forest.rows[who] == 64 and forest.bits[who] == 64*lam
        print(lam,who,forest.rows[who],forest.bits[who],counts[who])


if __name__ == "__main__":
    print("blocks per row, party, calls to inputs, calls to bit, all nodes")
    for width in (1,2,3):
        trace(width)
