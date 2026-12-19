"""Rate proposal by local GLPK LP, verified by exact rational row sums."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run, TimeoutExpired
import bound
import weights

base_parameters=bound.parameters
scale=10**12

def parameters(beta):
    lam,A,M,osc,s,C=base_parameters(beta)
    Lt=F(11,96)*beta+(F(25,768)+F(5,576)+F(1,1536))*beta**3
    Ct=beta*s*A+F(5,3)*beta**3*Lt*(1+osc+osc**2)
    assert 2*Ct<1
    return lam,A,Lt,osc,s,Ct

bound.parameters=parameters
weights.parameters=parameters

def geometry():
    codes="0000:0 0000:1 0000:2 0000:3 1100:0 1100:2 1010:2 1010:3 0110:1 1001:3 0101:1 0011:1 1011:1 0111:0 1111:2".split()
    fixed={(tuple(map(int,p[:4])),int(p[-1])) for p in codes}
    ids,ordinary,initial=bound.gauge_geometry("W4F",fixed)
    idx={e:i for i,e in enumerate(ids)}
    axes=list(combinations(range(4),2))
    base_idx={x:i for i,x in enumerate(bound.classes)}
    def pclass(p):
        x=bound.sites[p//6]
        return 6*base_idx[tuple(u%2 for u in x)]+p%6
    rows=[]
    membership=[]
    for i,k in enumerate(ids):
        ps={e for e in bound.partner[k] if bound.residue(e) not in fixed}
        bs={p for e in ps for p in bound.incident[e] if k not in bound.plaq[p]}
        r=Counter()
        for p in bs:
            pattern=tuple(sorted((idx[bound.residue(e)],int(e in ps))
                                 for e in bound.plaq[p] if bound.residue(e) not in fixed))
            r[pclass(p),pattern]+=1
        collapsed=Counter()
        for (_,pat),n in r.items():
            collapsed[pat]+=n
        assert collapsed==ordinary[i]
        rows.append(r)
        B=Counter(pclass(p) for p in bound.incident[k])
        assert sum(B.values())==6
        membership.append(B)
    return ids,ordinary,initial,rows,membership

def scores(beta,rows,w):
    _,_,_,_,s,C=parameters(beta)
    coeff={}
    for m in range(2,5):
        d=C/(1-(m-2)*C); t=beta/4; p=beta*s/(1+C)
        a,b,c=p,p*d,p*(t+d*((m-1)*t-1))
        den=lcm(a.denominator,b.denominator,c.denominator)
        coeff[m]=(int(a*den),int(b*den),int(c*den),den)
    value={}
    for p in set(p for row in rows for _,p in row):
        top,den0=0,1
        v=[(w[i],a) for i,a in p]
        for m in range(1,len(v)+1):
            for Q in combinations(v,m):
                if m==1:
                    num,den=(beta*Q[0][0]*Q[0][1]/4).as_integer_ratio()
                else:
                    a,b,c,den=coeff[m]
                    W=sum(t for t,_ in Q)
                    num=sum(a*t+b*W+min(c*z[0] for h,z in enumerate(Q) if h!=i)
                            for i,(t,d) in enumerate(Q) if d)
                if num*den0>top*den:
                    top,den0=num,den
        value[p]=(top*scale+den0-1)//den0
    mat=[[0]*96 for _ in rows]
    for i,row in enumerate(rows):
        for (p,pat),n in row.items():
            mat[i][p]+=n*value[pat]
    return mat

def check(mat,B,w,r):
    denom=[sum(k*r[p] for p,k in x.items()) for x in B]
    assert min(denom)>0 and min(w)>0 and min(r)>0
    ratios=[F(sum(a*b for a,b in zip(row,r)),scale*w[i]*denom[i])
            for i,row in enumerate(mat)]
    i=max(range(len(ratios)),key=lambda i:ratios[i])
    return ratios[i],i,min(denom),max(denom)

def lp(mat,B,w,alpha):
    """Float feasibility candidate only; GLPK column order checked by first appearance."""
    with TemporaryDirectory(prefix="ds3-rates-") as folder:
        folder=Path(folder); model=folder/"proposal.lp"; out=folder/"proposal.sol"
        lines=["Maximize"," obj: "+" + ".join("p"+str(i) for i in range(96)),"Subject To"]
        for i,row in enumerate(mat):
            vals=[F(x,scale*w[i])-alpha*B[i].get(p,0) for p,x in enumerate(row)]
            terms=" ".join(("+" if x>0 else "-")+" "+format(abs(float(x)), ".15g")+" p"+str(p)
                           for p,x in enumerate(vals) if x)
            lines.append(" row"+str(i)+": "+(terms or "0 p0")+" <= 0")
        lines.append("Bounds")
        lines.extend("0.001 <= p"+str(i)+" <= 1" for i in range(96))
        lines.append("End")
        model.write_text("\n".join(lines)+"\n")
        try:
            result=run(["glpsol","--lp",str(model),"--write",str(out),"--tmlim","4"],
                       capture_output=True,text=True,timeout=6)
        except TimeoutExpired:
            return None
        if result.returncode or not out.exists():
            return None
        txt=out.read_text()
        if "OPTIMAL" not in txt and "FEASIBLE" not in txt:
            return None
        if "INFEASIBLE" in txt or "UNDEFINED" in txt:
            return None
        rates={}
        for line in txt.splitlines():
            z=line.split()
            if len(z)>=5 and z[0]=="j":
                rates[int(z[1])-1]=float(z[3])
        if set(rates)!=set(range(96)):
            return None
        # Numerical LP serves only to propose integer positive rates.
        return [max(1,round(100000*rates[i])) for i in range(96)]

def propose(mat,B,w):
    r=lp(mat,B,w,F(999,1000))
    if r is not None:
        return r,F(999,1000)
    lo,hi=F(4,5),F(7,5)
    best=lp(mat,B,w,hi)
    if best is None:
        return None,hi
    for _ in range(6):
        mid=(lo+hi)/2
        r=lp(mat,B,w,mid)
        if r is None:
            lo=mid
        else:
            hi,best=mid,r
    return best,hi

def regenerate(beta,rows,B,r,w):
    _,_,_,_,s,C=parameters(beta)
    beta_f,s,C=float(beta),float(s),float(C)
    t=beta_f/4; fac=beta_f*s/(1+C)
    coeff={}
    for m in range(2,5):
        d=C/(1-(m-2)*C); coeff[m]=d,t+d*((m-1)*t-1)
    subs={}
    for pat in set(p for row in rows for _,p in row):
        subs[pat]=[(tuple(i for i,a in Q),tuple(i for i,(_,a) in enumerate(Q) if a))
                    for m in range(1,len(pat)+1) for Q in combinations(pat,m) if any(a for _,a in Q)]
    den=[sum(r[p]*n for p,n in row.items()) for row in B]
    def update(x):
        val={}
        for pat,qs in subs.items():
            best=0.
            for Q,aa in qs:
                v=[x[i] for i in Q]; m=len(v)
                if m==1: v0=beta_f*v[0]/4
                else:
                    d,q=coeff[m]
                    ext=min if q>=0 else max
                    ss=ext(range(m),key=lambda j:v[j])
                    vv=ext(v[j] for j in range(m) if j!=ss)
                    other=len(aa)*v[ss]+(vv-v[ss] if ss in aa else 0.)
                    v0=fac*(sum(v[i] for i in aa)+d*sum(v)*len(aa)+q*other)
                best=max(best,v0)
            val[pat]=best
        return [sum(r[p]*n*val[pat] for (p,pat),n in row.items())/den[i]
                for i,row in enumerate(rows)]
    x=[z/max(w) for z in w]
    for _ in range(40):
        y=update(x); ym=max(y)
        x=[.5*a+.5*b/ym for a,b in zip(x,y)]; xm=max(x); x=[z/xm for z in x]
    return [max(1,round(100000*z)) for z in x]

def main():
    ids,ordinary,initial,rows,B=geometry()
    for beta in map(F,(".32",".33",".34",".345")):
        w=weights.generation(beta,ordinary,initial)
        mat=scores(beta,rows,w)
        basic,i,*_=check(mat,B,w,[1]*96)
        control,_,_=bound.calc(beta,ordinary,w)
        assert basic==control
        print("beta",float(beta),"unit control",float(basic),flush=True)
        best=None
        for attempt in range(2):
            cand,target=propose(mat,B,w)
            if cand is None:
                print("no feasible proposal",attempt,float(target),flush=True)
                break
            value,i,rmin,rmax=check(mat,B,w,cand)
            print("candidate",float(beta),attempt,"LP target",float(target),
                  "exact_upper",value,"alpha",float(value),"passes",value<1,flush=True)
            if best is None or value<best[0]:best=(value,i,w[:],cand[:],rmin,rmax)
            if value<1:break
            w=regenerate(beta,rows,B,cand,w)
            mat=scores(beta,rows,w)
        if best is not None:
            value,i,w,r,rmin,rmax=best
            print("best",float(beta),value,"alpha",float(value),"worst",bound.text(ids[i]),
                  "Rmin",rmin,"Rmax",rmax,"passes",value<1,flush=True)
            print("weights",",".join(bound.text(k)+"="+str(x) for k,x in zip(ids,w)),flush=True)
            print("rates",",".join(str(x) for x in r),flush=True)

if __name__=="__main__":
    main()
