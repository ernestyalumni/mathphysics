"""Evaluate the previously fixed learning split and signed holdout contrasts."""
from collections import defaultdict
from math import sqrt
from pathlib import Path
import sys
import numpy as np

def matrices(values):
    n=len(values)
    upper=np.triu_indices(4)
    out=np.empty((n,9,4,4))
    out[:,:,upper[0],upper[1]]=values.transpose(0,2,1)
    out[:,:,upper[1],upper[0]]=values.transpose(0,2,1)
    return out

def load_bins(path):
    rows=defaultdict(list)
    for line in Path(path).read_text().splitlines():
        beta,seed,block,count,*fields=line.split("\t")
        key=(beta,int(seed))
        assert len(rows[key])==int(block) and len(fields)==90 and int(count)==100
        rows[key].append(np.array(fields,dtype=float).reshape(10,9)/int(count))
    result={}
    for key,records in rows.items():
        corr=matrices(np.array(records))
        ds=corr[:,:-2]-2*corr[:,1:-1]+corr[:,2:]
        shifted=corr+1.25
        assert np.max(abs(ds-(shifted[:,:-2]-2*shifted[:,1:-1]+shifted[:,2:])))<2e-15
        result[key]=ds
    return result

def training(chains):
    d=np.mean([v.mean(axis=0) for v in chains],axis=0)
    diag=np.diag(d[1])
    if np.any(diag<=0):
        return None
    scale=np.sqrt(diag)
    a=d[1]/np.outer(scale,scale)
    eig,basis=np.linalg.eigh(a)
    keep=eig>0.001*max(eig)
    if not np.any(keep):
        return None
    transform=(basis[:,keep]/np.sqrt(eig[keep]))/scale[:,None]
    values,axes=np.linalg.eigh(transform.T@d[2]@transform)
    vec=transform@axes[:,-1]; vec/=np.linalg.norm(vec)
    if vec[np.argmax(abs(vec))]<0:vec=-vec
    return vec,max(values),eig

def student_quantile(p):
    y=2*p-1
    return y*sqrt(2/(1-y*y))

def evaluate(held,v,*,s,q,half=False):
    stats=[]
    for seed,data in held:
        d=data.mean(axis=0)
        den,num=v@d[s]@v,v@d[s+1]@v
        value=q*den-num
        stats.append([den,num,value])
        ratio="NA" if den<=0 else "%.9f"%(num/den)
        print("seed",seed,"D %.12g next %.12g contrast %.12g ratio %s"%(den,num,value,ratio))
        if half:
            split=len(data)//2
            halves=[x.mean(axis=0) for x in (data[:split],data[split:])]
            print("  half contrasts "+" ".join("%.12g"%(v@(q*x[s]-x[s+1])@v) for x in halves))
    means=np.mean(stats,axis=0)
    se=np.std(np.array(stats)[:,2],ddof=1)/sqrt(len(stats))
    print("mean D %.12g next %.12g contrast %.12g SE %.12g"%(means[0],means[1],means[2],se))
    for p in ((.975,.9875) if half else (.975,)):
        rad=student_quantile(p)*se
        print("  t2 %.4f bounds %.12g %.12g"%(p,means[2]-rad,means[2]+rad))
    return means

def main():
    chains=load_bins(sys.argv[1])
    assert len(chains)==12
    for beta in ("2.47","2.52"):
        train=[x for (b,i),x in sorted(chains.items()) if b==beta and i%2==1]
        held=[(i,x) for (b,i),x in sorted(chains.items()) if b==beta and i%2==0]
        assert len(train)==len(held)==3
        print("beta",beta,"complete bins",[(k,len(v)) for (b,k),v in sorted(chains.items()) if b==beta])
        fit=training(train)
        if fit is not None:
            v,theta,eig=fit
            print("training D1 scaled eigenvalues",*eig)
            print("frozen normalized direction",*v,"training ratio",theta)
            for q in (.5,.75):
                print("optimized s=1 q=",q)
                evaluate(held,v,s=1,q=q,half=q==.5)
        else:
            print("optimized test unavailable")
        fixed=np.array([0.,0.,0.,1.])
        for s,q in [(1,.5),(1,.75),(2,.5),(2,.75)]:
            print("fixed APE16 s=",s,"q=",q)
            evaluate(held,fixed,s=s,q=q)
if __name__=="__main__":
    main()
