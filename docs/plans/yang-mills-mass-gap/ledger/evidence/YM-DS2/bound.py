"""Exact rational hereditary plaquette upper bounds, no sampling."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from math import isqrt, lcm

def sqrt_bounds(q):
    unit = 10**6
    lo = isqrt(q.numerator * unit**2 // q.denominator)
    return F(lo,unit), F(lo+1,unit)

def parameters(beta):
    r = 6*beta
    assert 0 < r <= F(2088,1000)
    u = 1+sqrt_bounds(9+r*r)[1]
    lam = (8-u)/u**2
    A = 5*beta/(1+sqrt_bounds(9+(5*beta)**2)[0])
    vl,vu = (F(3,2)+x for x in sqrt_bounds(r*r+F(25,4)))
    M = max(r/24, r*(5*vu+8)/((vl+1)*vl**3))
    tau = F(1,4)
    osc = beta**2*(tau-lam)/2
    assert 0 <= osc <= 1
    exp = 1+osc+osc**2
    s = F(1,4)+(exp-1)*exp*F(289,1000)
    C = beta*s*A + F(5,3)*beta**3*M*exp
    assert 2*C < 1
    return lam,A,M,osc,s,C

def universal():
    beta=F(6,25)
    lam,A,M,_,_,_=parameters(beta)
    assert lam >= F(19,100) and M <= F(1,10) and A <= F(57,200)
    w = beta**2*(F(1,4)-F(19,100))/2
    e=1+w+w*w
    s = F(1,4)+(e-1)*e*F(289,1000)
    C=beta*s*F(57,200)+F(5,3)*beta**3*F(1,10)*e
    assert s < F(25051,100000) and C < F(1945,100000)
    K=s*(1+beta/4)/(1-2*C)
    alpha=15*beta*K
    assert alpha<1
    print("universal beta",float(beta),"lambda >=",float(lam),"A <=",float(A),"M <=",float(M),
          "s <=",float(s),"C <=",float(C),"alpha",float(alpha),"strict", alpha<1,flush=True)

D=4
sites=list(product(range(4), repeat=D))
classes=list(product(range(2), repeat=D))
zero=(0,)*D

def shift(x,a):
    return tuple((u+(i==a))%4 for i,u in enumerate(x))

def residue(e):
    x,a=e
    return tuple(u%2 for u in x),a

def text(e):
    x,a=e
    return "".join(str(u) for u in x)+":"+str(a)

links=[(x,a) for x in sites for a in range(D)]
class_links=[(x,a) for x in classes for a in range(D)]
plaq=[]
incident=defaultdict(list)
for x in sites:
    for a,b in combinations(range(D),2):
        block=((x,a),(shift(x,a),b),(shift(x,b),a),(x,b))
        k=len(plaq)
        plaq.append(block)
        for e in block:
            incident[e].append(k)
assert all(len(incident[e])==6 for e in links)
partner={e:{f for p in incident[e] for f in plaq[p] if f!=e} for e in links}
assert all(len(partner[e])==18 for e in links)

def gauge_geometry(name,fixed):
    ids=[e for e in class_links if e not in fixed]
    idx={e:i for i,e in enumerate(ids)}
    adj=[[0 for _ in ids] for _ in ids]
    rows=[]
    for i,k in enumerate(ids):  # representative of the period-two class
        free_partners={e for e in partner[k] if residue(e) not in fixed}
        for e in free_partners:
            adj[i][idx[residue(e)]]+=1
        blocks={p for e in free_partners for p in incident[e] if k not in plaq[p]}
        pattern=Counter()
        for p in blocks:
            pairs=tuple(sorted((idx[residue(e)],int(e in free_partners))
                    for e in plaq[p] if residue(e) not in fixed))
            assert any(a for _,a in pairs)
            pattern[pairs]+=1
        rows.append(pattern)
    assert all(adj[i][j]==adj[j][i] for i in range(len(ids)) for j in range(len(ids)))
    hist=Counter(map(sum,adj))
    count=sum(sum(row.values()) for row in rows)
    if name=="W4F":
        assert sorted(hist.items())==[(10,1),(11,6),(12,5),(13,13),(14,11),(15,13)]
        assert count==2604
    weights=[1.0 for _ in ids]
    for _ in range(50):
        new=[sum(a*b for a,b in zip(row, weights)) for row in adj]
        M=max(new)
        weights=[w/M for w in new]
    integer_weights=[round(10000*x) for x in weights]
    assert min(integer_weights)>0
    print("geometry",name,"free",len(ids),"hist",sorted(hist.items()),"incidences",count,
          "weights",",".join(text(k)+"="+str(w) for k,w in zip(ids,integer_weights)),flush=True)
    return ids,rows,integer_weights

def calc(beta,rows,weights):
    _,_,_,_,s,C=parameters(beta)
    coeff={}
    for m in range(2,5):
        d=C/(1-(m-2)*C)
        t=beta/4
        p=beta*s/(1+C)
        a,b,c=p,p*d,p*(t+d*((m-1)*t-1))
        den=lcm(a.denominator,b.denominator,c.denominator)
        coeff[m]=(int(a*den), int(b*den), int(c*den),den)
    scale=10**12
    def block(pattern):
        top_num,top_den=0,1
        v=[(weights[i],a) for i,a in pattern]
        for m in range(1,len(v)+1):
            for subset in combinations(v,m):
                if m==1:
                    w,a=subset[0]
                    num,den=(beta*w*a/4).as_integer_ratio()
                else:
                    ai,bi,ci,den=coeff[m]
                    W=sum(w for w,_ in subset)
                    num=0
                    for i,(w,a) in enumerate(subset):
                        if not a:
                            continue
                        candidates=[ci*v[0] for j,v in enumerate(subset) if j!=i]
                        num+=ai*w+bi*W+min(candidates)
                if num*top_den>top_num*den:
                    top_num,top_den=num,den
        # Independent per-block upward rounding; total divided by 6 w_k.
        return (top_num*scale+top_den-1)//top_den
    value={pat:block(pat) for row in rows for pat in row}
    numerators=[sum(value[pat]*n for pat,n in row.items()) for row in rows]
    alpha=[F(num,6*w*scale) for num,w in zip(numerators,weights)]
    i=max(range(len(rows)),key=lambda i:alpha[i])
    return alpha[i],i,[float(a) for a in alpha]

def main():
    universal()
    w4_codes="0000:0 0000:1 0000:2 0000:3 1100:0 1100:2 1010:2 1010:3 0110:1 1001:3 0101:1 0011:1 1011:1 0111:0 1111:2".split()
    w4={(tuple(map(int,p[:4])),int(p[-1])) for p in w4_codes}
    configs=[("G116",{(zero,a) for a in range(D)},[".24",".25"]),
             ("W4F",w4,[".30",".31",".315",".3162",".32"])]
    for name,fixed,betas in configs:
        ids, rows,perron=gauge_geometry(name,fixed)
        for beta in map(F,betas):
            lam,A,M,osc,s,C=parameters(beta)
            for method,weights in [("unit",[1]*len(ids)),("perron",perron)]:
                alpha,worst,_=calc(beta,rows,weights)
                print(name,float(beta),method,"C",float(C),
                      "alpha",float(alpha),"upper_fraction",alpha,
                      "worst",text(ids[worst]),"passes",alpha<1,flush=True)

if __name__=="__main__":
    main()
