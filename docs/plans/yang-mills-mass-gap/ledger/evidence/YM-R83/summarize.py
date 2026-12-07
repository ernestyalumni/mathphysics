import json
import sys
from pathlib import Path
from gaussian_gluing import Interval, SCALE, DIGITS
from fractions import Fraction


def load_cost(path,h):
    data=json.loads(path.read_text())['H'][str(h)]
    exact=[Fraction(s)*SCALE for s in data]
    assert all(i.denominator==1 for i in exact)
    return Interval(*(i.numerator for i in exact))


def endpoints(iv,places=10):
    step=10**(DIGITS-places)
    lo=iv.lo//step
    hi=-((-iv.hi)//step)
    def emit(i):
        a,b=divmod(abs(i),10**places)
        return ('-' if i<0 else '')+f'{a}.{b:0{places}d}'
    return '['+emit(lo)+', '+emit(hi)+']'


if __name__=='__main__':
    base=Path(sys.argv[1])
    for length in (2,4,8,16,0):
        for h in (1,2):
            def cost(shape):
                return load_cost(base/f'L{length}-{shape}.json',h)
            for a,b,face in [('111','211','11'),('211','221','21'),('221','222','22')]:
                first,second,interface=cost(a),cost(b),cost(face)
                raw=second-first.times(2)
                print(length,h,a,b,'H',endpoints(second),'D',endpoints(raw+interface),'c',endpoints(raw/first.times(2)),flush=True)
