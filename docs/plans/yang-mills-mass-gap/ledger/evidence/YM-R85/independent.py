"""Independent checks of the Z2 witnesses using even subgraphs and direct plaquettes."""
from collections import deque
from fractions import Fraction
from itertools import combinations

def edges(a, b):
    return [(i, (i // b + 1) % a * b + i % b) if direction == 0 else
            (i, (i // b) * b + (i % b + 1) % b)
            for i in range(a*b) for direction in range(2)]

def cycle_histogram(a, b):
    n = a*b
    tree = [[] for _ in range(n)]
    cycles = []
    for k, (u,v) in enumerate(edges(a,b)):
        todo = deque([(u,0)])
        seen = {u}
        while todo:
            x, path = todo.popleft()
            if x == v:
                cycles.append(path ^ (1<<k))
                break
            for y, bit in tree[x]:
                if y not in seen:
                    seen.add(y)
                    todo.append((y,path^bit))
        else:
            tree[u].append((v,1<<k))
            tree[v].append((u,1<<k))
    assert len(cycles) == n+1
    hist = [0]*(2*n+1)
    mask = 0
    hist[0] = 1
    for i in range(1,1<<len(cycles)):
        mask ^= cycles[(i & -i).bit_length()-1]
        hist[mask.bit_count()] += 1
    return hist

def character_z(a,b,s):
    n = a*b
    hist = cycle_histogram(a,b)
    numerator = sum(h*(s-1)**j*(s+1)**(2*n-j) for j,h in enumerate(hist))
    spin, remainder = divmod(numerator,2**n)
    assert remainder == 0
    stripped = ((s+1)**n + (s-1)**n)*spin**2
    return Fraction(s,8)**n*stripped

def direct_z(a,b,s):
    n = a*b
    adj = edges(a,b)
    def step(x,i):
        return adj[2*x+i][1] if i<2 else x
    plaquettes = []
    for x in range(n):
        for i,j in combinations(range(4),2):
            mask = 0
            for site,axis in ((x,i),(step(x,i),j),(step(x,j),i),(x,j)):
                mask ^= 1<<(4*site+axis)
            plaquettes.append(mask)
    total = sum(s**sum((conf & face).bit_count()%2 == 0 for face in plaquettes)
                for conf in range(1<<(4*n)))
    return Fraction(total, 1<<(4*n))

def main():
    for a,b in [(1,1),(2,1),(1,2),(2,2),(4,1)]:
        assert direct_z(a,b,2) == character_z(a,b,2)
        print("all four Wilson directions, normalized Haar", a,b, "match")
    for a,b in [(1,1),(4,1)]:
        z,zt,zs,zts = (character_z(x,y,2) for x,y in
                       ((a,b),(2*a,b),(a,2*b),(2*a,2*b)))
        ratio = (zt*zs)**2 / (z**4*zts)
        print("base",a,b,"exp(mixed difference)",ratio,"approximately",float(ratio))
        assert (ratio<1) if a==1 else (ratio>1)

if __name__ == "__main__":
    main()
