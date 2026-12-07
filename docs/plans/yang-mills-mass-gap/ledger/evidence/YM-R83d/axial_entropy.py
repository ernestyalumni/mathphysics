"""Check a triangular plaquette chart in a nonabelian group, including center signs."""
from itertools import product
from fractions import Fraction as F
from math import prod
from random import Random


GROUP = tuple(product(range(6),range(2)))  # Dihedral group of order twelve.
ONE = (0,0)
CENTER = (3,0)


def mul(a,b):
    return (a[0] + (-1)**a[1]*b[0]) % 6, (a[1]+b[1]) % 2


def inv(a):
    return (-(-1)**a[1]*a[0]) % 6, a[1]


def step(x,i,n):
    y = list(x)
    y[i] = (y[i]+1) % n[i]
    return tuple(y)


def geometry(n):
    sites = list(product(*(range(v) for v in n)))
    d = len(n)
    tree = set()
    for x in sites[1:]:
        i = max(j for j,v in enumerate(x) if v)
        y = list(x)
        y[i] -= 1
        tree.add((tuple(y),i))
    operations = []
    for j in range(d):
        base = list(product(*(range(v) for v in n[:j])))
        def point(y,z):
            return (*y,z,*([0]*(d-j-1)))
        v = point((0,)*j,n[j]-1)
        operations.append((('V',j),(v,j),None))
        for level in range(n[j]-1):
            for y in base:
                p,top = point(y,level),point(y,level+1)
                for i in range(j):
                    operations.append(((p,i,j),(top,i),((p,i),)))
        for child in base[1:]:
            i = max(k for k,v in enumerate(child) if v)
            p = list(child)
            p[i] -= 1
            bottom,top = point(p,0),point(p,n[j]-1)
            target = point(child,n[j]-1)
            operations.append(((top,i,j),(target,j),((top,i),(bottom,i),(top,j))))
    edges = {(x,i) for x in sites for i in range(d)}
    generated = {target for _,target,_ in operations}
    assert generated.isdisjoint(tree) and generated|tree == edges
    assert len(operations) == len(generated) == (d-1)*len(sites)+1
    assert len({key for key,_,_ in operations}) == len(operations)
    return tree,operations


def signed(key,g,n):
    if key[0] == 'V':
        return g
    x,i,j = key
    inside = x[i]==n[i]-1 and x[j]==n[j]-1
    return mul(CENTER,g) if inside else g


def pack(field,operations,n):
    result = {}
    for key,target,_ in operations:
        if key[0] == 'V':
            value = field[target]
        else:
            x,i,j = key
            value = mul(mul(field[x,i],field[step(x,i,n),j]),
                        mul(inv(field[step(x,j,n),i]),inv(field[x,j])))
        result[key] = signed(key,value,n)
    return result


def unpack(values,tree,operations,n):
    field = {edge:ONE for edge in tree}
    for key,target,parents in operations:
        v = signed(key,values[key],n)
        if parents is None:
            result = v
        elif len(parents) == 1:
            result = mul(inv(v),field[parents[0]])
        else:
            top,bottom,vertical = (field[e] for e in parents)
            result = mul(mul(inv(top),v),mul(vertical,bottom))
        assert target not in field
        field[target] = result
    return field


def check(n,exhaustive=False):
    rng = Random(923681)
    tree,ops = geometry(n)
    keys = [key for key,_,_ in ops]
    fields = product(GROUP,repeat=len(keys)) if exhaustive else (
        [rng.choice(GROUP) for _ in keys] for _ in range(12))
    covered = set()
    for row in fields:
        raw = dict(zip(keys,row))
        field = unpack(raw,tree,ops,n)
        assert pack(field,ops,n) == raw
        if exhaustive:
            covered.add(tuple(field[target] for _,target,_ in ops))
    if exhaustive:
        assert len(covered) == len(GROUP)**len(keys)
    for _ in range(12):
        source = {e:ONE for e in tree}
        source.update((target,rng.choice(GROUP)) for _,target,_ in ops)
        assert unpack(pack(source,ops,n),tree,ops,n) == source
    print(n,"sites",prod(n),"selected independent signed plaquettes",
          len(keys)-len(n),"straight holonomies",len(n),"exhaustive states",len(covered))


def log_upper(x):
    # Small rational arguments only. 2 atanh(t) and its geometric tail.
    t = F(x-1,x+1)
    n = 60
    return 2*sum(t**(2*j+1)/(2*j+1) for j in range(n)) + (
        2*t**(2*n+1)/((2*n+1)*(1-t*t)))


def constants():
    l2,l3 = log_upper(2),log_upper(3)
    l12 = 2*l2+l3
    c0 = F(48,9)+3*l12+9*l3
    assert c0 < F(2268,100) and F(2,3)*c0 < F(1512,100)
    assert 3*l3+l12 < 6
    # W=128 at L=4; log(W L^2)=11log2. Bound log(10^4) directly.
    overhead = (4*log_upper(10)+F(9,2)+F(9,2)*11*l2)/128
    assert overhead < F(38,100) and c0+overhead-24 < -F(9,10)
    # Uniform for W>=128 and gamma=beta/W>=512 by monotonicity.
    short = (1-F(1,512))*F(2,3) - F(3,2)*(3+F(1,128))*9*l2/512
    short -= (6*7*l2+6)/(512*128)+c0/512
    double = 2*c0/512 + (6*16*l2+6)/(512*128)
    assert -2*short+double < -1
    print("certified universal exponents C0 < 22.68, cold ratio <= exp(-0.9 W),",
          "rank-four cover slope < -1 at beta >= 512 W")


if __name__ == "__main__":
    constants()
    check((2,1),exhaustive=True)
    for n in ((2,2,2,2),(4,4,4,2),(6,6,6,3)):
        check(n)
