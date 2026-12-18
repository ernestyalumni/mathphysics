from fractions import Fraction

# Lattice from plaquettes, indexed by base point bits and positive axis.
adj = [[0] * 64 for _ in range(64)]
for x in range(16):
    for a in range(4):
        for b in range(a + 1, 4):
            face = [4*x+a, 4*(x^(1<<a))+b, 4*(x^(1<<b))+a, 4*x+b]
            for e in face:
                for k in face:
                    if k != e:
                        adj[e][k] += 1
assert all(sum(row) == 18 for row in adj)
assert all(adj[e][k] == adj[k][e] for e in range(64) for k in range(64))
marked = {4*(1<<a)+a for a in range(4)}
off = [e for e in range(64) if e not in marked and e >= 4]
a = [sum(adj[e][k] for k in marked) for e in off]
neighbors = [[(j, adj[e][k]) for j, k in enumerate(off) if adj[e][k]] for e in off]
scale = 10**12
for e in sorted(marked):
    assert sum(adj[e][k] for k in marked) == 3
for beta in ["0.22", "0.2210", "0.221089", "0.221090", "0.2211"]:
    c = Fraction(beta)/4
    num, den = c.numerator, c.denominator
    assert 18*num < den
    low, high = [0]*len(off), [100*scale]*len(off)
    def step(values, ceiling):
        return [(num*(scale*a[i]+sum(w*values[j] for j,w in row))+ceiling*(den-1))//den
                for i,row in enumerate(neighbors)]
    assert all(x <= y for x,y in zip(step(high,1),high))
    for _ in range(2000):
        low, high = step(low,0), step(high,1)
    for e in sorted(marked):
        l = num*(3*scale+sum(adj[e][k]*low[j] for j,k in enumerate(off)))//den
        h = (num*(3*scale+sum(adj[e][k]*high[j] for j,k in enumerate(off)))+den-1)//den
        verdict = "below" if 2*h < scale else "above" if 2*l > scale else "unresolved"
        print(beta, e, l, h, "scale", scale, verdict)
