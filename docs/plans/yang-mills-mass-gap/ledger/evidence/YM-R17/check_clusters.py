"""All translation classes of spectator-link-connected Taylor terms to fourth order."""
from collections import Counter
from functools import lru_cache
from itertools import combinations

ACTIVE=(0,1)
ZERO=(0,0,0,0)
PLANES=tuple(p for p in combinations(range(4),2) if p!=ACTIVE)


def shift(x,i,step=1):
    return tuple(v+(step if j==i else 0) for j,v in enumerate(x))


@lru_cache(None)
def links(face):
    x,i,j=face
    return ((x,i),(x,j),(shift(x,i),j),(shift(x,j),i))


def neighbors(face):
    for x,d in links(face):
        if d in ACTIVE:
            continue
        for other in range(4):
            if other!=d:
                i,j=sorted((other,d))
                yield (x,i,j)
                yield (shift(x,other,-1),i,j)


def normalize(faces):
    # Put the lexicographically first base point at zero: no rotations or reflections.
    base=min(x for x,i,j in faces)
    return tuple(sorted((tuple(v-w for v,w in zip(x,base)),i,j) for x,i,j in faces))


def has_active_cycle(faces):
    parent={}
    def root(x):
        while parent.get(x,x)!=x:
            x=parent[x]
        return x
    active_edges={(x,d) for face in faces for x,d in links(face) if d in ACTIVE}
    for x,d in active_edges:
        a,b=root(x),root(shift(x,d))
        if a==b:
            return True
        parent[a]=b
    return False


def tube(spectator):
    # A cylinder based at x=0 over the 0–1 square.
    faces=[(ZERO,0,spectator),(shift(ZERO,1),0,spectator),
           (ZERO,1,spectator),(shift(ZERO,0),1,spectator)]
    return normalize(faces)


if __name__=='__main__':
    current={((ZERO,i,j),) for i,j in PLANES}
    print('degree\tconnected translation classes\tactive cycle\tcycle with no single spectator\texpected tubes')
    for degree in range(1,5):
        cycles={c for c in current if has_active_cycle(c)}
        survivors=set()
        for c in cycles:
            counts=Counter(link for f in c for link in links(f) if link[1] not in ACTIVE)
            if all(n>1 for n in counts.values()):
                survivors.add(c)
        expected={tube(2),tube(3)} if degree==4 else set()
        assert cycles==survivors==expected
        print(degree,len(current),len(cycles),len(survivors),len(expected),sep='\t')
        if degree<4:
            current={normalize((*c,f)) for c in current for f in {g for a in c for g in neighbors(a)}}
