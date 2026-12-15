"""Independent of the Legendre control, reduce the registered HOTRG diagnostics."""
import csv, itertools, math, sys
betas=(.1,.6,1.2,1.4,1.6,2.)
keys=set(itertools.product(betas,[2,3],[9,16],[2,4,8,16,32,64]))
a={}
direct={(float(b),int(l),int(n)):float(z) for b,l,n,x,z,t in csv.reader(open(sys.argv[2]))}
for r in csv.DictReader(open(sys.argv[1])):
    b,ell,D,L,e,o,o2,o3,asym,leak,m,h,v,loss=map(float,r.values())
    assert all(math.isfinite(float(x)) for x in r.values())
    k=(b,ell,D,L)
    keys.remove(k)
    assert e>0 and 0<=loss<=1 and (L==2 or max(h,v)<=D)
    reasons=[]
    if not 1e-10<o/e<1: reasons.append("ratio")
    if max(asym,leak)>1e-8: reasons.append("symmetry")
    if m< -1e-8: reasons.append("negative")
    if max(abs(o-o2),abs(o-o3))>o*1e-5: reasons.append("multiplet")
    a[k]=None if reasons else math.log(e/o)*2/L
    print(*map(str,k),a[k],",".join(reasons) or "ok")
assert not keys
def change(x,y):
    return abs(x/y-1) if x and y else math.inf
print("resolved",sum(x is not None for x in a.values()))
for b in betas:
    for ell in [2,3]:
        assert abs(a[b,ell,9,2]-a[b,ell,16,2])<1e-10
    m=change(a[b,3,16,4],direct[b,4,4])
    d=[change(a[b,j,9,L],a[b,j,16,L]) for L in [32,64] for j in [2,3]]
    ell=[change(a[b,2,16,L],a[b,3,16,L]) for L in [32,64]]
    width=change(a[b,3,16,32],a[b,3,16,64])
    print("screen",b,m,d,ell,width,max([m,width]+d+ell)<=.02)
print("H1",change(a[.1,3,16,4],direct[.1,4,4])<.01)
print("H2",change(a[2.,3,9,4],direct[2.,4,4])>.01)
print("H3",change(a[1.4,3,9,32],a[1.4,3,16,32])>.02)

