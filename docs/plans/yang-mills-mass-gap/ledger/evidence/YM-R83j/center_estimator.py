"""Compare raw Wilson words with exact adjoint/active conditional means."""
from fractions import Fraction as F
from math import prod
from active_fibers import make

def span_contains(rows,value):
    basis={}
    for row in rows:
        while row and row.bit_length() in basis:row^=basis[row.bit_length()]
        if row:basis[row.bit_length()]=row
    while value and value.bit_length() in basis:value^=basis[value.bit_length()]
    return value==0

def run():
    q=F(3,2)
    # Uniform prior on four selected projected link fields, and independent
    # Haar-center bits on each edge, followed by physical Wilson reweighting.
    raw=[[F(0)]*4 for _ in range(3)]
    total=F(0)
    for seed in (17,35,77,106):
        rows,E=make(seed)
        words=((0,),(0,6),(0,7))
        C=[0]*3
        for j,word in enumerate(words):
            for i in word:C[j]^=rows[i][0]
        synd={sum((((z&row[0]).bit_count()%2)<<i) for i,row in enumerate(rows)) for z in range(1<<E)}
        # Direct raw quadrature over all link-center assignments as a baseline.
        direct=[[F(0),F(0)] for _ in words];norm=F(0)
        for z in range(1<<E):
            signs=[h*(-1)**((z&row).bit_count()%2) for row,h,*_ in rows]
            w=q**sum(signs)/2**E;norm+=w
            for j,word in enumerate(words):
                v=prod(F(signs[i],2) for i in word)
                direct[j][0]+=w*v;direct[j][1]+=w*v*v
        total+=norm
        stats=[[F(0)]*4 for _ in words]; byP={}
        for c in synd:
            signed=[h*(-1)**((c>>i)&1) for i,(_,h,*_) in enumerate(rows)]
            w=q**sum(signed)/len(synd)
            dist={0:F(1)}
            for i,h in enumerate(signed):
                if h<=0:continue
                off=q**(-2*h)
                dist={**{P:v*off for P,v in dist.items()},**{P|(1<<i):v*(1-off) for P,v in dist.items()}}
            values=[prod(F(signed[i],2) for i in word) for word in words]
            for P,t in dist.items():
                if P not in byP:
                    basis=[row[0] for i,row in enumerate(rows) if (P>>i)&1]
                    byP[P]=[span_contains(basis,v) for v in C]
                    for word,fixed in zip(words,byP[P]):
                        assert fixed==all(not (sum((d>>i)&1 for i in word)%2) for d in synd if not d&P)
                for j,(v,fixed) in enumerate(zip(values,byP[P])):
                    y=v if fixed else F(0)
                    stats[j][0]+=w*t*y;stats[j][1]+=w*t*y*y
                    stats[j][2]+=w*t*(0 if fixed else v*v);stats[j][3]+=w*t*int(fixed)
        for j,(mean,sq) in enumerate(direct):
            assert stats[j][0]==mean and stats[j][1]+stats[j][2]==sq
            raw[j]=[x+y for x,y in zip(raw[j],(mean,sq,stats[j][1],stats[j][3]))]
    for idx,(s,sq,cq,pf) in enumerate(raw):
        var=sq/total-(s/total)**2;cv=cq/total-(s/total)**2
        assert var>0 and 0<=cv<=var
        assert (cv==var)==(idx==1)
        print('word',idx,'raw mean = conditional mean',s/total,'raw variance',var,'conditional variance',cv,'fraction retained',cv/var,'fixed probability',pf/total)

if __name__=='__main__':run()
