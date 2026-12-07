"""Integer geometry checks for quantitative ribbon bounds on unequal tori."""
from itertools import combinations,product
from math import prod


def partition(n,b):
    count = n//b
    width,extra = divmod(n,count)
    bounds = [0]
    for k in range(count):
        bounds.append(bounds[-1]+width+(k<extra))
    assert bounds[-1] == n
    assert all(b<=hi-lo<=2*b for lo,hi in zip(bounds,bounds[1:]))
    return tuple(range(lo,hi) for lo,hi in zip(bounds,bounds[1:]))


def filling(r,b):
    # Positive-coordinate tree paths use axes i,j,k,l in that order.
    n = (2,r+2,b+1,2*b)
    count = longest = 0
    def xor(s,e):
        if e in s: s.remove(e)
        else: s.add(e)
    def step(x,j):
        y = list(x)
        y[j] += 1
        return tuple(y)
    def path(x):
        y = (0,)*4
        w = []
        for j in range(4):
            for _ in range(x[j]):
                w.append((y,j))
                y = step(y,j)
        return w
    for x in product(*(range(v) for v in n)):
        for i in range(4):
            if x[i]+1==n[i]:
                continue
            boundary = set()
            for e in path(x)+[(x,i)]+path(step(x,i)):
                xor(boundary,e)
            sheet = set()
            for y,j in path(x):
                if j<=i:
                    continue
                for edge in ((y,i),(y,j),(step(y,i),j),(step(y,j),i)):
                    xor(sheet,edge)
            assert sheet==boundary
            length = sum(x[i+1:])
            assert length <= r+1+4*b
            count += 1
            longest = max(longest,length)
    print("open patch r,b",r,b,"unit-chord rectangles",count,"max area",longest)


def cuts(lengths,r,b):
    k = prod(lengths)
    left,right = (partition(n,b) for n in lengths)
    where = {(x,y):(i,j) for i,a in enumerate(left) for j,c in enumerate(right)
             for x,y in product(a,c)}
    cross = 0
    for x,y in where:
        for xx,yy in (((x+1)%lengths[0],y),(x,(y+1)%lengths[1])):
            cross += r*(where[x,y] != where[xx,yy])
    assert cross <= 2*r*k/b
    print("transverse lengths",lengths,"r,b",r,b,"targets",k,"boundary faces",cross)


def discard(n,r,b):
    pairs = list(combinations(range(4),2))
    patches = []
    for plane in pairs:
        i,j = plane
        k,l = (h for h in range(4) if h not in plane)
        for bk,bl in product(partition(n[k],b),partition(n[l],b)):
            lohi = [None]*4
            lohi[i],lohi[j] = range(2),range(r+2)
            lohi[k],lohi[l] = bk,bl
            # Use a padded slab around each *other* plane, so the support of
            # any retained patch cannot touch that plane's ribbon.
            keep = all(any(not (set(lohi[h]) & (set(range(r+3))|{n[h]-1})) for h in other
                           if h not in plane) for other in pairs if other != plane)
            patches.append((plane,lohi,keep,len(bk)*len(bl)))
    for plane,box,keep,_ in patches:
        if keep:
            for other in pairs:
                if other!=plane:
                    assert any(not (set(box[h]) & set(range(r+2))) for h in other)
    lost = sum(size for _,_,keep,size in patches if not keep)
    total = sum(size for _,_,_,size in patches)
    assert lost < total
    print("six-sheet rectangular cutoff",n,"r,b",r,b,"lost/total targets",lost,total)


if __name__ == "__main__":
    filling(2,3)
    filling(4,6)
    cuts((17,13),2,3)
    cuts((29,35),4,6)
    discard((37,31,35,29),2,3)
