"""Small structural replay of the actual group loops, independent of security."""
from count import build, Parameters, Forest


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
    for who in "AB":
        assert forest.rows[who] == 64 and forest.bits[who] == 64*lam
        print(lam,who,forest.rows[who],forest.bits[who],counts[who])


if __name__ == "__main__":
    print("blocks per row, party, calls to inputs, calls to bit, all nodes")
    for width in (1,2,3):
        trace(width)


def check_masks():
    """Test degree four at partial and complete bucket counts with a small field."""
    from types import SimpleNamespace
    from count import Builder, Circuit, ball
    w, width, e, mask = 18, 5, 1, 14
    par = SimpleNamespace(theta=16, W=width+e, d0=1)
    modulus = (1<<18) | (1<<9) | 1
    stage = SimpleNamespace(mask_bits=mask, sampler_bits=mask+15*w, e=e,
                            w=w, sampler_modulus=modulus)

    def multiply(x, y):
        v = 0
        for i in range(w):
            if (y>>i) & 1:
                v ^= x << i
        while v.bit_length() > w:
            v ^= modulus << (v.bit_length()-w-1)
        return v

    for count in (1, 13, 31, 32):
        values = [0,1]
        def emit(node):
            _, _, kind, x, y = node
            values.append((kind >> (2*values[x]+values[y])) & 1)
        party = Builder(Circuit(emit), "A")
        coefficients = [((i+1)**5 + 117*i + count**3) % (1<<w) for i in range(16)]
        coefficients[0] %= 1<<mask
        seed = [(k>>j) & 1 for i,k in enumerate(coefficients)
                for j in range(mask if i==0 else w)]
        outputs = party.masks(seed,count,stage,par)
        assert len(outputs)==count
        gates = 15*w*(2+mask*ball(width,4)) + 4*mask*count
        assert len(values)-2 == gates
        for x,vec in enumerate(outputs):
            assert len(vec)==mask
            y = 0
            for c in reversed(coefficients):
                y = c ^ multiply(x,y)
            assert sum(values[v]<<i for i,v in enumerate(vec)) == y % (1<<mask)
        print("mask buckets, gates",count,gates)


if __name__ == "__main__":
    check_masks()
