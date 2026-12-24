"""Public probe maps and complete balanced trees. See forest.md."""
from parameters import decoder_gates
from gates import AND, OR, XOR


class Forest:
    def __init__(self, depth, formula_bits, r):
        self.depth = depth
        self.F = 1 << formula_bits
        self.B = 1 << depth
        self.m = formula_bits + depth + 1
        self.t = r - self.m
        assert depth > 0 and self.t > 0
        self.and_gates = self.F * (self.B - 1)
        self.b = 2 * self.and_gates + 1
        self.gates = 3 * self.and_gates + self.F
        self.public = 2 * (self.t + 1) * self.F * self.B
        self.extra = decoder_gates(self.m) + self.b - 1 + (4*self.t+3)*self.F*self.B

    def inputs(self, party, coeffs, position):
        trial = position[:self.t]
        indicators = party.decode(position[self.t:])
        coins = iter(coeffs)
        ans = []
        gate = party.gate
        for f in range(self.F):
            # Heap labels 1 (root) through 2B-1, with leaves B,...,2B-1.
            flags = [0,0]
            for v in range(2,2*self.B):
                flags.append(gate(OR, flags[v//2], indicators[2*self.B*f+v]))
            values = []
            for v in range(self.B,2*self.B):
                a = party.add_inner_product(next(coins),[next(coins) for _ in trial],trial)
                b = party.add_inner_product(next(coins),[next(coins) for _ in trial],trial)
                values.append(gate(XOR,a,gate(AND,flags[v],gate(XOR,a,b))))
            ans.append(values)
        return ans

    def bit(self, party, block, values):
        # x0, then formula-major and within each formula, increasing heap label.
        out = block[0]
        gate = party.gate
        for f,row in enumerate(values):
            base = 1 + f*(2*self.B-2)
            v = [None]*self.B + list(row)
            for j in range(2*self.B-1,1,-1):
                term = v[j] if j >= self.B else gate(AND,v[2*j],v[2*j+1])
                v[j] = gate(XOR,term,block[base+j-2])
            out = gate(XOR,out,gate(AND,v[2],v[3]))
        return out
