"""Exact finite quaternion control of the 17-plaquette Wilson bridge readout."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


elements = (1,-1,2,-2,3,-3,4,-4)
positive = ((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))


def mul(x,y):
    return (1 if x*y>0 else -1)*positive[abs(x)-1][abs(y)-1]


def inverse(x):
    return x if abs(x)==1 else -x


def trace(x):
    return x if abs(x)==1 else 0


def shift(x,d):
    return tuple((v+int(i==d))%4 for i,v in enumerate(x))


def face(x,a,b):
    return ((x,a,1),(shift(x,a),b,1),(shift(x,b),a,-1),(x,b,-1))


def active_edges(time):
    return tuple((x,d) for x,d,_ in face((time,0,0,0),1,2))


def loop(read, plaquette):
    hol=1
    for x,d,sign in plaquette:
        val=read((x,d))
        hol=mul(hol,val if sign>0 else inverse(val))
    return trace(hol)


def tables(seam_sign, exterior):
    target = face((1,0,0,0),1,2)
    active = active_edges(1)
    seam = active_edges(0)
    def fixed(edge):
        if edge in seam:
            return seam_sign if edge==seam[0] else 1
        x,d=edge
        index=exterior*(2*d+1)+sum((j+1)*(v+1) for j,v in enumerate(x))
        return elements[index%8]

    incident={"magnetic":[], "outgoing":[], "incoming":[]}
    for tx in (0,1):
        for s in product(range(4),repeat=3):
            x=(tx,*s)
            for a,b in combinations(range(4),2):
                f=face(x,a,b)
                if not any((y,d) in active for y,d,_ in f):
                    continue
                label="magnetic" if a else ("outgoing" if tx else "incoming")
                incident[label].append(f)
    assert tuple(map(len,incident.values()))==(13,4,4)
    def one_edge_cost(plaquettes):
        costs=[Counter() for _ in active]
        for f in plaquettes:
            if f==target:
                continue
            used=[i for i,e in enumerate(active) if any((y,d)==e for y,d,_ in f)]
            assert len(used)==1
            i=used[0]
            for q in elements:
                costs[i][q]+=1-loop(lambda e:q if e==active[i] else fixed(e),f)
        return costs

    local=one_edge_cost(incident["magnetic"]+incident["outgoing"])
    past=one_edge_cost(incident["incoming"])
    dist=Counter()
    for state in product(elements,repeat=4):
        val=trace(mul(mul(state[0],state[1]),mul(inverse(state[2]),inverse(state[3]))))
        local_energy=1-val+sum(c[q] for c,q in zip(local,state))
        incoming=sum(c[q] for c,q in zip(past,state))
        dist[val,local_energy]+=2**(42-local_energy-incoming)
    return dist


def check():
    rho=Fraction(3,17)
    for exterior in (1,3):
        laws=[]
        for seam_sign in (1,-1):
            dist=tables(seam_sign,exterior)
            den=sum(2**h*a for (v,h),a in dist.items())
            num=sum(2**h*a*v for (v,h),a in dist.items())
            assert Fraction(num,den)==seam_sign*rho**4
            tot=sum(dist.values())
            unmarked=Fraction(sum(a*v for (v,h),a in dist.items()),tot)
            assert unmarked!=seam_sign*rho**4
            laws.append({key:Fraction(a,tot) for key,a in dist.items()})
        left,right=laws
        delta=sum(abs(left.get(k,0)-right.get(k,0)) for k in left.keys()|right.keys())/2
        assert delta>=rho**4/2**34
        print('fixed exterior',exterior,'measured local TV',float(delta),
              'reweighted contrast',2*rho**4)
    print('PASS')


if __name__=='__main__':
    check()
