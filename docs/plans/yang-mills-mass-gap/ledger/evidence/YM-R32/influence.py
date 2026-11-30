"""Exact sufficient widths and dependency geometry for the registered influence test."""
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from itertools import combinations, product


def crossing(beta):
    alpha=18*beta
    value=36*3*8**3*beta**2/(1-alpha)  # b=2, transverse side 4b
    prev=None
    for b in range(2,20001):
        if value<=Q(1,46):
            assert prev is None or prev>Q(1,46)
            return b,prev,value
        prev=value
        value*=alpha*Q(b+1,b)**3
    return None,None,None


def geometry(b,L=4):
    sites=list(product(range(L),repeat=3))
    def shift(x,d):
        if d==3:
            return x[0]+1,x[1]
        return x[0],tuple((y+(i==d))%L for i,y in enumerate(x[1]))
    def active(edge):
        (time,_),d=edge
        return d==3 or 0<time<b
    counts=Counter()
    neighbors=defaultdict(set)
    left,right=Counter(),Counter()
    for t in range(b+1):
        for s in sites:
            x=(t,s)
            for a,d in combinations(range(4),2):
                if t==b and d==3:
                    continue
                edges=[(x,a),(shift(x,a),d),(shift(x,d),a),(x,d)]
                live=[e for e in edges if active(e)]
                if not live:
                    continue
                assert len(set(live))==len(live)
                for e in live:
                    counts[e]+=len(live)-1
                    neighbors[e].update(f for f in live if f!=e)
                if d==3 and t==0:
                    left.update(live)
                if d==3 and t==b-1:
                    right.update(live)
    levels=dict.fromkeys(left,0)
    queue=deque(levels)
    while queue:
        e=queue.popleft()
        for f in neighbors[e]:
            if f not in levels:
                levels[f]=levels[e]+1
                queue.append(f)
    distance=min(levels[e] for e in right)
    assert distance==b-2
    E=3*L**3
    assert sum(left.values())==3*E and sum(right.values())==3*E
    assert max(right.values())==6 and max(counts.values())<=18
    return len(counts),max(counts.values()),sum(left.values()),max(right.values()),distance


def main():
    print("b  active-links  max-influence-multiplicity  left-incidences  max-right  distance")
    for b in (2,3,4):
        print(b,*geometry(b))
    print("beta  first-width  previous-upper  first-upper")
    for beta in (Q(1,100),Q(1,40),Q(1,25),Q(1,20),Q(11,200)):
        b,prev,val=crossing(beta)
        if b is None:
            print(beta,"above scan")
        else:
            print(beta,b,format(float(prev),".10g"),format(float(val),".10g"))


if __name__=="__main__":
    main()
