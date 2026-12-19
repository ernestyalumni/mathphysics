"""Generate candidate weights, then apply the frozen exact hereditary checker."""
from fractions import Fraction as F
from itertools import combinations
from bound import gauge_geometry, parameters, text, calc

def generation(beta,rows,initial):
    _,_,_,_,sf,Cf=parameters(beta)
    beta_f,s,C=float(beta),float(sf),float(Cf)
    t=beta_f/4
    fac=beta_f*s/(1+C)
    coeff={}
    for m in range(2,5):
        d=C/(1-(m-2)*C)
        coeff[m]=d,t+d*((m-1)*t-1)
    patterns=set().union(*(row.keys() for row in rows))
    table={}
    for p in patterns:
        subsets=[]
        for m in range(1,len(p)+1):
            for Q in combinations(p,m):
                aa=tuple(i for i,(_,a) in enumerate(Q) if a)
                if aa:
                    subsets.append((tuple(i for i,a in Q),aa))
        table[p]=subsets
    def update(w):
        value={}
        for pattern,subsets in table.items():
            best=0.
            for Q,aa in subsets:
                v=[w[i] for i in Q]
                m=len(v)
                if m==1:
                    response=beta_f*v[0]/4
                else:
                    d,q=coeff[m]
                    # Exact test below uses all eliminations; this generation
                    # code uses the appropriate extremal weight for the sign.
                    ext=min if q>=0 else max
                    ss=ext(range(m),key=lambda i:v[i])
                    vv=ext(v[j] for j in range(m) if j!=ss)
                    other=len(aa)*v[ss]+(vv-v[ss] if ss in aa else 0.)
                    response=fac*(sum(v[i] for i in aa)+d*sum(v)*len(aa)+q*other)
                best=max(best,response)
            value[pattern]=best
        return [sum(value[p]*n for p,n in row.items())/6 for row in rows]
    w=[x/max(initial) for x in initial]
    for it in range(60):
        Fw=update(w)
        max_F=max(Fw)
        v=[.5*x+.5*f/max_F for x,f in zip(w,Fw)]
        s0=max(v)
        w=[x/s0 for x in v]
    Fw=update(w)
    print("approx proposal", float(beta), "min ratio",min(f/x for f,x in zip(Fw,w)),
          "max ratio",max(f/x for f,x in zip(Fw,w)), flush=True)
    return [max(1,round(100000*x)) for x in w]

def main():
    w4_codes="0000:0 0000:1 0000:2 0000:3 1100:0 1100:2 1010:2 1010:3 0110:1 1001:3 0101:1 0011:1 1011:1 0111:0 1111:2".split()
    w4={(tuple(map(int,p[:4])),int(p[-1])) for p in w4_codes}
    ids,rows,initial=gauge_geometry("W4F",w4)
    for beta in map(F,(".3162",".318",".32",".325")):
        weights=generation(beta,rows,initial)
        print("candidate weights",float(beta),",".join(text(k)+"="+str(w) for k,w in zip(ids,weights)),flush=True)
        alpha,i,_=calc(beta,rows,weights)
        print("W4F",float(beta),"exact_upper",alpha,"alpha",float(alpha),
              "worst",text(ids[i]),"passes",alpha<1,flush=True)

if __name__=="__main__":
    main()
