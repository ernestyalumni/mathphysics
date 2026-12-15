"""L6h comparison. Run once, with direct/ and shifted/ in the working directory."""
import os
import sys
from pathlib import Path
from decimal import Decimal, localcontext
base = Path(__file__).resolve().parents[1]/'budget'
sys.path.insert(0, str(base))
import check


def verify_run(method):
    print('method',method)
    cwd = Path.cwd()
    os.chdir(method)
    shifts = Path('shifts.txt').read_text().splitlines()
    assert sorted(shifts) == sorted(Path('other-shifts.txt').read_text().splitlines())
    by_group = {}
    for s in shifts:
        q,b,m,k,c,j = check.parse(s)
        assert 0 <= j <= 4*k and (method == 'shifted' or j == 0)
        by_group[q,b,m,k] = (c,j)
    assert len(by_group) == len(shifts)
    print('thresholds',len(shifts),'nonzero shifts',sum(j>0 for c,j in by_group.values()))
    entries = check.reconcile()
    check.report(entries)
    os.chdir(cwd)
    return {e[:5]:e for e in entries},by_group


def best(rows):
    out = {}
    for key, e in rows.items():
        out[key[:2]] = check.best(out.get(key[:2]),e)
    return out


def previous():
    result = {}
    for line in (base/'optima.txt').read_text().splitlines()[1:]:
        e = check.parse(line)
        result[e[:2]] = e
    return result


def rate(e):
    with localcontext() as ctx:
        ctx.prec = 32
        return Decimal(sum(e[-2:]))**(Decimal(1)/e[2])


def better(e, old):
    return sum(e[-2:])**old[2] < sum(old[-2:])**e[2]


def main():
    direct, a = verify_run('direct')
    shifted, b = verify_run('shifted')
    assert a.keys() == b.keys() and direct.keys() == shifted.keys()
    assert all(a[k][0]>=b[k][0] for k in a)
    for key, x in direct.items():
        y = shifted[key]
        assert y[5]<=x[5] and y[6]<=x[6] and y[9]<=x[9]
        assert all(i>=j for i,j in zip(y[10:-2],x[10:-2]))
        assert y[-2]<=x[-2] and y[-1]<=x[-1]
    print('nested masks',len(direct))
    T, A, B = previous(), best(direct), best(shifted)
    assert T.keys()==A.keys()==B.keys()
    print('q beta T direct shifted m D k j gain-vs-T gain-vs-direct below96')
    for key in T:
        t,y,x = T[key],A[key],B[key]
        q,beta,m,d,k = x[:5]
        j = b[q,beta,m,k][1]
        print(q,beta,f'{rate(t):.8f}',f'{rate(y):.8f}',f'{rate(x):.8f}',
              m,d,k,j,better(x,t),better(x,y),sum(x[-2:])<96**m)
    for key in [(6,'2.3898'),(16,'16')]:
        x = best({k:v for k,v in shifted.items() if k[3] == 96})[key]
        print('D96',*key,'below 96',sum(x[-2:])<96**x[2],
              'above 96',sum(x[-2:])>96**x[2])


if __name__ == '__main__':
    main()
