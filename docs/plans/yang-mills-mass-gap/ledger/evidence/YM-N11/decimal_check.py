"""Independent decimal parsing of the original archives and serialization error controls."""
from decimal import Decimal as D
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
from holdout import load_bins,training

def original(path):
    digest=sha256(); rows=[]; radii=[]; pending=None; done=-1
    with path.open("rb") as src:
        for line in src:
            digest.update(line)
            if not line.endswith(b"\n"): continue
            if line.startswith(b"G\t"):
                fields=line.split(b"\t",4)
                if fields[2]!=b"0": continue
                i,n=map(int,(fields[1],fields[3]))
                assert i==done+1 and pending is None
                values=[D(x.decode()) for x in fields[4].split()]
                assert n==100 and len(values)==90
                pending=i,n,values
            elif line.startswith(b"GB\t"):
                i,n,values=pending
                assert int(line.split(b"\t",2)[1])==i
                exact=np.empty((7,4,4))
                rad=np.empty((9,4,4))
                for k,(a,b) in enumerate(zip(*np.triu_indices(4))):
                    times=values[k*9:(k+1)*9]
                    for t in range(7):
                        val=(times[t]-2*times[t+1]+times[t+2])/n
                        exact[t,a,b]=exact[t,b,a]=float(val)
                    for t,v in enumerate(times):
                        # Half one unit in the last printed decimal place.
                        unit=D(1).scaleb(v.as_tuple().exponent)/2/n
                        rad[t,a,b]=rad[t,b,a]=float(unit)
                rows.append(exact);radii.append(rad);done=i;pending=None
    assert rows
    return np.array(rows),np.array(radii),digest.hexdigest()

def main():
    parsed=load_bins(sys.argv[1]); independent={}; errors={}
    for arg in sorted(sys.argv[2:]):
        p=Path(arg); _,_,beta,seed,_=p.name.split("-")
        key=(beta,int(seed)); exact,err,digest=original(p)
        observed=parsed[key]
        assert len(exact)==len(observed)
        discrepancy=np.max(np.abs(observed-exact))
        assert discrepancy<1e-15
        print(seed,digest,len(exact),"max float/decimal deviation",format(discrepancy,".3g"))
        independent[key]=exact;errors[key]=err
    assert independent.keys()==parsed.keys()
    for beta in ("2.47","2.52"):
        train=[x for (b,i),x in sorted(parsed.items()) if beta==b and i%2]
        trial=training(train)
        for name,v,s,q in ([("optimized",trial[0],1,q) for q in (.5,.75)] if trial else [])+[("fixed",np.eye(4)[3],s,q) for s in (1,2) for q in (.5,.75)]:
            weights=np.abs(np.outer(v,v))
            radii=[]; estimates=[]
            for key,a in sorted(independent.items()):
                if key[0]!=beta or key[1]%2:continue
                r=errors[key]
                four=q*r[:,s]+(2*q+1)*r[:,s+1]+(q+2)*r[:,s+2]+r[:,s+3]
                radius=(four*weights).sum(axis=(1,2)).mean()
                value=v@(q*a[:,s].mean(axis=0)-a[:,s+1].mean(axis=0))@v
                radii.append(radius);estimates.append(value)
            mean=np.mean(estimates);radius=np.mean(radii)
            # A conservative extra 1e-15 covers floating contraction of the decimal control.
            radius+=1e-15
            print(beta,name,"s",s,"q",q,"mean %.12g serialization radius %.12g mean interval %.12g %.12g"%(
                        mean,radius,mean-radius,mean+radius))
if __name__=="__main__":main()
