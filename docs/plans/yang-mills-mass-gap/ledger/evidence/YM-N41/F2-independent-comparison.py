#!/usr/bin/env python3
"""Independent exact comparison of open-ancestor Fourier coefficients."""

import argparse
import csv
import hashlib
import json
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path

MOMENTS = ("M","Z","U","V","U0","V0")
FOURIER = ("j1","j2","j3","R1","R2","R3")
MONOMIAL = ("a1","a2","a3","p","q","r","omega")
COMPLEX = ("re_num","re_den","im_num","im_den")
LOCKS = {
    "conversion": "ab5ad7999a0a92f4a09b68df0574aeb396f31d5684b85229bc46be86596dd270",
    "chart": "22fb865898ed7ff048330f9d6e633f2164d839ace9f491a9885dc09f9ebeaa53",
    "raw": "4fb87f758c7643d817e7524409d33a5882e9d3e1913bed38870df4e6270dddc7",
    "grid": "004bf076ca7a9ee851ae30eae41a0337df189a04eaf5626270df25c9e987220a",
}
ZERO = (F(0),F(0))


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rows(path, fields):
    with Path(path).open(newline="") as handle:
        reader=csv.DictReader(handle)
        assert tuple(reader.fieldnames)==fields,(path,reader.fieldnames)
        return list(reader)


def rat(row,prefix):
    n,d=int(row[prefix+"_num"]),int(row[prefix+"_den"])
    q=F(n,d)
    assert q.numerator==n and q.denominator==d
    return q


def value(row):
    return rat(row,"re"),rat(row,"im")


def cmul(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def cadd(a,b):
    return a[0]+b[0],a[1]+b[1]


def key(row,fields):
    return tuple(int(row[field]) for field in fields)


def allowable_monomial(q):
    a,b,c,p,r,s,o=q
    return max(a+p+r+o,b+p+s+o,c+r+s+o)


def tables(args):
    for name in LOCKS:
        assert digest(getattr(args,name))==LOCKS[name],name
    fourier=tuple((*j,*colors)
        for j in product(range(3),repeat=3)
        for colors in product(*(range(n+1) for n in j))
        if max(colors)<=sum(colors)-max(colors))
    monomials=tuple(q for q in product(range(3),repeat=6)
                     for q in ((*q,0),(*q,1)) if allowable_monomial(q)<=2)
    assert len(fourier)==len(monomials)==99
    coefficients={}
    expected=[(f,m) for f in fourier for m in MOMENTS]
    table=rows(args.fourier,FOURIER+("moment",)+COMPLEX)
    assert [(key(row,FOURIER),row["moment"]) for row in table]==expected
    for row in table:
        coefficients[key(row,FOURIER),row["moment"]]=value(row)
    assert all(coefficients[f,"M"]==ZERO for f in fourier if max(f[:3])>1)
    conversion={}
    for row in rows(args.conversion,FOURIER+MONOMIAL+COMPLEX):
        f,q=key(row,FOURIER),key(row,MONOMIAL)
        assert f in fourier and q in monomials and (f,q) not in conversion
        conversion[f,q]=value(row)
        assert conversion[f,q]!=ZERO
    assert len(conversion)==237
    oracle={}
    table=rows(args.chart,("column",)+MONOMIAL+("moment","numerator","denominator"))
    assert [(int(row["column"]),key(row,MONOMIAL),row["moment"]) for row in table] == [
        (i,q,m) for i,q in enumerate(monomials) for m in MOMENTS]
    for row in table:
        n,d=int(row["numerator"]),int(row["denominator"])
        real=F(n,d)
        assert (n,d)==(real.numerator,real.denominator)
        oracle[key(row,MONOMIAL),row["moment"]]=(real,F(0))
    return fourier,monomials,coefficients,conversion,oracle


def convert(monomials,coefficients,conversion,drop_highest=False):
    chart={(q,m):ZERO for q in monomials for m in MOMENTS}
    for (f,q),transform in conversion.items():
        if drop_highest and max(f[:3])==2:
            continue
        for m in MOMENTS:
            chart[q,m]=cadd(chart[q,m],cmul(coefficients[f,m],transform))
    return chart


def invariants(xs):
    a,b,c=xs
    va,vb,vc=a[1:],b[1:],c[1:]
    def dot(x,y):
        return sum(p*q for p,q in zip(x,y))
    cross=(vb[1]*vc[2]-vb[2]*vc[1],
           vb[2]*vc[0]-vb[0]*vc[2],
           vb[0]*vc[1]-vb[1]*vc[0])
    assert all(dot(x,x)==1 for x in xs)
    return (a[0],b[0],c[0],dot(va,vb),dot(va,vc),dot(vb,vc),dot(va,cross))


def evaluate(chart,x,which,drop_odd=False):
    v=invariants(x)
    result=F(0)
    for (q,m),z in chart.items():
        if m==which and not(drop_odd and q[-1]):
            assert z[1]==0
            result+=z[0]*prod(y**e for y,e in zip(v,q))
    return result


def fixtures():
    O,I,J,K=(tuple(F(int(i==j)) for i in range(4)) for j in range(4))
    Q=tuple(F(a,5) for a in (1,2,2,4))
    P=tuple(F(a,5) for a in (2,1,-4,2))
    C=tuple(F(a,5) for a in (2,-4,2,1))
    conjugate=lambda x:(x[0],x[1],-x[2],-x[3])
    inverse=lambda x:(x[0],-x[1],-x[2],-x[3])
    return {
        "flat": (O,O,O),
        "center-flip": (tuple(-x for x in O),O,O),
        "collinear":(I,I,O),
        "orthogonal":(I,J,K),
        "rational":(Q,P,C),
        "rational-conj":tuple(map(conjugate,(Q,P,C))),
        "rational-swap":(P,Q,inverse(C)),
    }


def main(args):
    fourier,monomials,coefficients,conversion,oracle=tables(args)
    chart=convert(monomials,coefficients,conversion)
    assert chart==oracle and all(z[1]==0 for z in chart.values())
    forbidden=[q for q in monomials if allowable_monomial(q)>1]
    assert len(forbidden)==84 and all(chart[q,"M"]==ZERO for q in forbidden)
    mutated=convert(monomials,coefficients,conversion,True)
    high=sum(mutated[q,m]!=chart[q,m] for q in monomials for m in MOMENTS[1:])
    assert high>0
    tests=fixtures()
    checked=set()
    for row in rows(args.raw,("K","regime","subset","fixture","moment","numerator","denominator")):
        if row["subset"]!="12-13-23":
            continue
        f,m=row["fixture"],row["moment"]
        expected=F(int(row["numerator"]),int(row["denominator"]))
        assert evaluate(chart,tests[f],m)==expected,(f,m)
        assert (f,m) not in checked
        checked.add((f,m))
    assert checked==set(product(tests,MOMENTS))
    grid=rows(args.grid,("n","lower_num","lower_den","upper_num","upper_den","rounded_num","rounded_den"))
    assert [int(row["n"]) for row in grid]==list(range(9))
    values=[rat(row,"rounded") for row in grid]
    stat=json.loads(Path(args.stats).read_text())
    grid_actual=stat["grid20"]
    assert len(grid_actual)==9
    # The primary declares each coefficient as a canonical exact fraction.
    # Accept its recorded string or [numerator,denominator] representation.
    parse=lambda x:F(x) if isinstance(x,str) else F(int(x[0]),int(x[1]))
    assert [parse(x) for x in grid_actual]==values
    a,b=values[1:3]
    eta=(1-b)/4
    expected=2*(4*a**2)**3*a**3*eta**2*(1+2*b)
    x=tests["orthogonal"]; y=(*x[:2],tuple(-z for z in x[2]))
    contrast=evaluate(chart,x,"M")-evaluate(chart,y,"M")
    assert contrast==expected>0
    assert evaluate(chart,x,"M",True)-evaluate(chart,y,"M",True)==0
    receipt={"fourier_sha256":digest(args.fourier),"stats_sha256":digest(args.stats),
             "coefficients":594,"imaginary_zeros":594,"forbidden_mean_zeros":84,
             "heldout_exact":len(checked),"grid_exact":9,"highest_mutation_changes":high,
             "orientation_contrast":str(contrast),"status":"PASS"}
    Path(args.output).open("x").write(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print("PASS 594 exact Fourier-converted coefficients, 42 fixture values, 9 grid rows and both mutation controls")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("fourier","stats","conversion","chart","raw","grid","output"):
        parser.add_argument(arg)
    main(parser.parse_args())

