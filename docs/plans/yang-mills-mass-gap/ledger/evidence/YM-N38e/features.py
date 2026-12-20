"""Exact tetrahedral spinor contractions with homogeneous quaternion polynomials."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import gcd, prod
import csv

EDGES = ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
INC = [[e for e,pair in enumerate(EDGES) if v in pair] for v in range(4)]
BITS = [1 << (4*(11-i)) for i in range(12)]

def assignments():
    for s in product(range(3), repeat=6):
        if all(sum(s[i] for i in row)%2==0 and
               2*max(s[i] for i in row)<=sum(s[i] for i in row) for row in INC):
            yield s

def turn_pairs(s,v):
    # Pair the slots of distinct incident paths in fixed increasing path order.
    row = INC[v]
    cursor = dict.fromkeys(row,0)
    pairs = []
    for a,b in combinations(row,2):
        c = next(i for i in row if i not in (a,b))
        for _ in range((s[a]+s[b]-s[c])//2):
            pairs.append(((v,a,cursor[a]),(v,b,cursor[b])))
            cursor[a] += 1
            cursor[b] += 1
    assert all(cursor[e]==s[e] for e in row)
    return pairs

def vertex_norm(s,v,pairs):
    # <unprojected tensor, local symmetric projection of same tensor>.
    row = INC[v]
    slots = [(v,e,i) for e in row for i in range(s[e])]
    twos = [e for e in row if s[e]==2]
    total = 0
    for bits in product((0,1), repeat=len(slots)):
        value = dict(zip(slots,bits))
        def amplitude(index):
            return prod(index[y]-index[x] for x,y in pairs)
        raw = amplitude(value)
        if raw:
            for p in product((0,1),repeat=len(twos)):
                flip = dict(zip(twos,p))
                moved = {(w,e,i):value[w,e,i^flip.get(e,0)] for w,e,i in slots}
                total += raw*amplitude(moved)
    return F(total,2**len(twos))

def hamilton(i,j):
    if i==0 or j==0:
        return i+j,1
    if i==j:
        return 0,-1
    return 6-i-j, 1 if (i,j) in ((1,2),(2,3),(3,1)) else -1

@cache
def character(word):
    if not word:
        return {0:2}
    state = {(0,0):1}
    for chord,direction in word:
        updated = defaultdict(int)
        for (expo,i),coefficient in state.items():
            for j in range(4):
                k,sign = hamilton(i,j)
                updated[expo+BITS[4*chord+j],k] += coefficient*sign*(direction if j else 1)
        state = updated
    return {expo:2*c for (expo,i),c in state.items() if i==0 and c}

def routing(s,turns,twos,perm):
    flip = dict(zip(twos,perm))
    visited = set()
    loops = []
    sign = 1
    for first in turns:
        if first in visited:
            continue
        word = []
        a = first
        while a not in visited:
            v,e,i = a
            forward = v==EDGES[e][0]
            u = EDGES[e][int(forward)]
            b = (u,e,i^flip.get(e,0))
            assert b not in visited
            visited.update((a,b))
            a,turn_sign = turns[b]
            sign *= (-1 if forward else 1)*turn_sign
            if e>=3:
                word.append((e-3,-1 if forward else 1))
        assert a==first
        loops.append(character(tuple(word)))
    p = {0:sign}
    for loop in loops:
        updated = defaultdict(int)
        for u,c in p.items():
            for v,d in loop.items():
                updated[u+v] += c*d
        p = updated
    return p

def feature(s):
    turns = {}
    norm = F(1,prod(n+1 for n in s))
    for v in range(4):
        pairs = turn_pairs(s,v)
        norm *= vertex_norm(s,v,pairs)
        for x,y in pairs:
            turns[x] = (y,1)
            turns[y] = (x,-1)
    twos = [i for i,n in enumerate(s) if n==2]
    poly = defaultdict(int)
    for perm in product((0,1),repeat=len(twos)):
        for expo,c in routing(s,turns,twos,perm).items():
            poly[expo] += c
    poly = {e:c for e,c in poly.items() if c}
    div = gcd(*poly.values())
    if poly[min(poly)]<0:
        div = -div
    norm *= F(2**len(twos),div)**2
    assert norm>0
    return {e:c//div for e,c in sorted(poly.items())}, norm

def main():
    with open('features.csv','w',newline='') as fp,open('states.csv','w',newline='') as sp:
        fw,sw = [csv.writer(f,lineterminator='\n') for f in (fp,sp)]
        fw.writerow(('state','exponent','coef_real','coef_imag'))
        sw.writerow(('state','labels','norm2'))
        for i,s in enumerate(assignments()):
            p,norm = feature(s)
            sw.writerow((i,''.join(map(str,s)),norm))
            for e,c in p.items():
                exponent = f'{e:012x}'
                assert all(sum(map(int,exponent[4*j:4*j+4]))==s[3+j] for j in range(3))
                fw.writerow((i,exponent,c,0))
        assert i==46
if __name__=='__main__':
    main()
