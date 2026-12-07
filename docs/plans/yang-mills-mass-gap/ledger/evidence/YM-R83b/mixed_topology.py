"""Independent mixed-boundary cubical topology and color-Laplacian checks."""
from fractions import Fraction
from itertools import combinations, product
from math import prod


def rank_mod_two(rows):
    pivots = {}
    for bits in rows:
        while bits:
            idx=bits.bit_length()-1
            if idx not in pivots:
                pivots[idx]=bits
                break
            bits ^= pivots[idx]
    return len(pivots)


def topology(lengths, closed):
    nodes=list(product(*(range(lengths[i] + (i not in closed)) for i in range(4))))
    def next_node(node,i):
        x=list(node)
        if x[i]+1 < lengths[i]+(i not in closed):
            x[i]+=1
        elif i in closed:
            x[i]=0
        else:
            return None
        return tuple(x)
    edges=[(v,i) for v in nodes for i in range(4) if next_node(v,i) is not None]
    back={e:i for i,e in enumerate(edges)}
    faces=[]
    for v in nodes:
        for a,b in combinations(range(4),2):
            x,y=next_node(v,a),next_node(v,b)
            if x is None or y is None: continue
            bits=0
            for e in [(v,a),(x,b),(y,a),(v,b)]: bits ^= 1<<back[e]
            faces.append(bits)
    chords=len(edges)-len(nodes)+1
    ranks=rank_mod_two(faces)
    assert chords-ranks==len(closed)
    spatial_vertices=len(nodes)//lengths[3]
    es=(len(edges)-len(nodes))//lengths[3]
    assert chords==lengths[3]*es+1
    return chords,ranks


def determinant(mat):
    if not mat: return 1
    return sum((-1)**j * x * determinant([row[:j]+row[j+1:] for row in mat[1:]]) for j,x in enumerate(mat[0]))


for k in range(4):
    closed=set(range(k))|{3}
    print('spatial closures',k,'(chords, face rank)',topology((2,3,4,2),closed),'and',topology((3,2,2,3),closed))
for d in (2,3,4):
    for weights in [list(range(1,d+1)),[2**i+3 for i in range(d)]]:
        lap=[[sum(weights[i]*weights[k] for k in range(d) if k!=i) if i==j else -weights[i]*weights[j] for j in range(1,d)] for i in range(1,d)]
        assert determinant(lap)==sum(weights)**(d-2)*prod(weights)
    print('reduced angular determinant passed d=',d)
