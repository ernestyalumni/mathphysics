"""Independent review's long-period challenge, using outward singlet enclosures."""
from gaussian_gluing import Interval,ONE,ZERO,PI,MODE_CUTOFF,mode_weights,projected,spatial_tail
from summarize import endpoints


def traces(shape,h):
    modes=mode_weights(tuple(map(int,shape)),0,MODE_CUTOFF)
    log,unused=projected(modes,h,spatial_tail(MODE_CUTOFF,h))
    free=ZERO
    for q,deg in modes:
        free=free-(ONE-q.power(h)).transcend('ln').times(3*deg)
    return log,Interval(free.lo,free.hi+spatial_tail(MODE_CUTOFF,h).hi)


def H(shape):
    a=traces(shape,10);b=traces(shape,20)
    return [x.times(2)-y for x,y in zip(a,b)]


if __name__=='__main__':
    prev=H('221'); joined=H('222'); face=H('22')
    for label,i in [('singlet',0),('unprojected',1)]:
        c=(joined[i]-prev[i].times(2))/prev[i].times(2)
        print('h=10 stage 3',label,endpoints(c,8))
    qsq=(ZERO-(PI*Interval.rational(2).sqrt()).times(10)).transcend('exp')
    delta=joined[0]-prev[0].times(2)+face[0]
    print('h=10 D/(2 q_min^2)',endpoints(delta/qsq.times(2),8))
