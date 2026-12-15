"""L5g. Compare the exact thermal tail to one rounded singlet spectrum."""
from collections import Counter
import math
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'quantile'))
from reduce import a, G, Q, TARGETS, all_color, ceiling, exp_neg, load_fock, need, read_arrays

H=256
RADIUS=64
ORDERS=(32,64,96,128,160,192,224,256)
a.ORDER=512
I=a.Interval
ONE=a.ONE
ZERO=a.ZERO


def spatial_tail():
    # For maximum component j >= 65, every mixed radius is at least
    # (15/16)j, in both directions for both c and every registered order.
    x=(ZERO-a.PI.times(15).over(64)).transcend('exp')
    j=RADIUS+1
    inv=ONE/(ONE-x)
    terms=(inv.times((j+1)**2)+(x*inv.square()).times(2*(j+1))
           +x*(ONE+x)*inv.power(3))
    return x.power(j)*terms.times(18)/(ONE-x.power(j))


def shells():
    m=Counter()
    for i in range(RADIUS+1):
        for j in range(RADIUS+1):
            for k in range(RADIUS+1):
                n=(i>0)+(j>0)+(k>0)-1
                if n>0:
                    m[i*i+j*j+k*k]+=n
    assert sum(m.values())==2*RADIUS**3+3*RADIUS**2
    return [(I.rational(r).sqrt(),math.isqrt(r*H*H),mul)
            for r,mul in sorted(m.items())]


def logz(spec,num,t):
    # t=0 is P, t=1 is Q, t=s gives Q^s P^(1-s).
    assert num in (4096,4097) and -255<=t<=256
    factors=[]
    for y,j,m in spec:
        delta=I.rational(j*num,H*4096)-y
        price=y+delta.times(t) if t>=0 else y-delta.times(-t)
        assert price.lo>0
        w=(ZERO-(a.PI*price).over(4)).transcend('exp')
        assert 2*w.hi<G
        factors.append((w,m))
    out,count=a.projected(factors,1,spatial_tail())
    assert count==2*RADIUS**3+3*RADIUS**2
    assert out.hi-out.lo < G//10**8
    return out


def grid(num,upper,n):
    r=exp_neg((a.PI.hi if not upper else a.PI.lo)*num,G*4*H*4096)[int(upper)]
    assert 0<r<Q
    v=[Q]
    for _ in range(n-1):
        x=v[-1]*r
        v.append(ceiling(x,Q) if upper else x//Q)
    assert v[-1]>0
    return v


def rates(logt,s,forward,reverse):
    necessary=(logt.times(s-1)+reverse).over(s).transcend('exp')
    sufficient=(logt.times(s)-forward).over(s-1).transcend('exp')
    return necessary.hi, sufficient.lo


def moment(mixed,x,y,s):
    d=mixed+y.times(s-1)-x.times(s)
    assert d.hi>=0
    return d


def bounds(spec,num,zp,hist,U):
    zq=logz(spec,num,1)
    z=zq.transcend('exp')
    print('reference',num,*zq.output(),flush=True)
    moments=[]
    for s in ORDERS:
        forward=moment(logz(spec,num,1-s),zp,zq,s)
        reverse=moment(logz(spec,num,s),zq,zp,s)
        print('s',s,'forward_upper',forward.output()[1],
              'reverse_upper',reverse.output()[1],flush=True)
        moments.append((s,forward,reverse))
    low,high=(grid(num,d,len(hist)) for d in (False,True))
    assert all(x<=y for x,y in zip(low,high))
    total_lo=sum(m*w for m,w in zip(hist,low))
    total_hi=sum(m*w for m,w in zip(hist,high))
    assert total_lo*G<=z.hi*Q and total_hi*G+U*Q>=z.lo*Q
    results={}
    for f in TARGETS:
        t=I.rational(1000-f,1000)
        lt=t.transcend('ln')
        options=[]
        previous_n,previous_b=G,0
        for s,forward,reverse in moments:
            n,b=rates(lt,s,ZERO,ZERO)
            assert previous_b<b<t.lo<=t.hi<n<previous_n and t.lo==t.hi
            assert (n-1000)**s<=G*t.lo**(s-1)<=n**s
            assert G*b**(s-1)<=t.lo**s<=G*(b+1000)**(s-1)
            previous_n,previous_b=n,b
            n,b=rates(lt,s,forward,reverse)
            assert 0<b<=t.lo<=t.hi<=n<G
            options.append((n,b,s))
        n,s1=min((n,s) for n,b,s in options)
        b,s2=max((b,s) for n,b,s in options)
        allow_n=n*z.hi*Q//(G*G)
        allow_b=(b*z.lo-U*G)*Q//(G*G)
        assert allow_n>allow_b>0
        lower=need(hist,low,allow_n)[0]
        upper=need(hist,high,allow_b)[0]
        assert 0<lower<=upper
        print('cnum',num,'f',f,'orders',s1,s2,'rank',lower,upper,
              'factor',f'{upper/lower:.9g}',flush=True)
        results[f]=lower,upper
    return results


def main():
    previous={}
    for line in (here.parent/'quantile'/'ranks.txt').read_text().split('u=1/4')[1].splitlines():
        f=line.split()
        if f[0]=='fraction':
            previous[int(f[1])]=tuple(map(int,f[3:5]))
    assert sorted(previous)==list(TARGETS)
    assert Path('angular').is_dir() and Path('newton').is_dir()
    hist=read_arrays(4,False)
    U=all_color(4)[1]
    z,_=load_fock(4)
    spec=shells()
    check=logz(spec,4096,0)
    zp=z.transcend('ln')
    assert zp.lo<=check.hi and check.lo<=zp.hi
    print('P check',*check.output(),flush=True)
    exact=bounds(spec,4096,zp,hist,U)
    slope=bounds(spec,4097,zp,hist,U)
    wins=0
    last=(0,0)
    for f in TARGETS:
        x,y=exact[f]
        v,w=slope[f]
        wins+=w*x<y*v
        lower=max(x,v,previous[f][0])
        upper=min(y,w,previous[f][1])
        assert lower<=upper and last[0]<lower and last[1]<upper
        last=lower,upper
        print('fraction',f,'rank',lower,upper,'factor',f'{upper/lower:.8g}',
              'accuracy',upper<2*lower)
    print('scaled_narrower',wins,'prediction',wins>=3)


if __name__=='__main__':
    main()
