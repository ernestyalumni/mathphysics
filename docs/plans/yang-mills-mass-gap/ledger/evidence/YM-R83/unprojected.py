"""Comparator with all three color components free, evaluated in the ordered limit."""
from gaussian_gluing import ONE, ZERO, Interval, MODE_CUTOFF, mode_weights, spatial_tail
from summarize import endpoints


def all_colors(shape):
    weights=mode_weights(tuple(map(int,shape)),0,MODE_CUTOFF)
    logs={}
    for h in (1,2,4):
        val=ZERO
        for q,k in weights:
            val=val-(ONE-q.power(h)).transcend('ln').times(3*k)
        logs[h]=Interval(val.lo,val.hi+spatial_tail(MODE_CUTOFF,h).hi)
    return {h:(logs[h].times(2)-logs[2*h]) for h in (1,2)}


if __name__=='__main__':
    shapes=('111','211','221','222')
    traces={shape:all_colors(shape) for shape in shapes}
    for h in (1,2):
        for a,b in zip(shapes,shapes[1:]):
            half,joined=traces[a][h],traces[b][h]
            ratio=(joined-half.times(2))/half.times(2)
            print(f'limit h={h} {a} -> {b} H {endpoints(joined)} c {endpoints(ratio)}')
