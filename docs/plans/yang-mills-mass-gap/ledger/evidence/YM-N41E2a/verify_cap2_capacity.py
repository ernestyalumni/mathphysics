"""Streaming structural capacity audit. This does not certify full H generation."""
import csv
import hashlib
import heapq
import itertools
import json
import sys
from fractions import Fraction as F
from pathlib import Path

FIELD_TENSOR=["flat","re_num","re_den","im_num","im_den"]
FIELD_MAP=["row","col","re_num","re_den","im_num","im_den"]
Y=14
G=285
P=99


def digest(path):
    obj=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1048576),b""):
            obj.update(chunk)
    return obj.hexdigest()


def forward(top):
    return [(n,i,j) for n in range(top+1) for i in range(n+1) for j in range(n+1)]


def projected():
    labels=[]
    for ns in itertools.product(range(3),repeat=3):
        for rs in itertools.product(*(range(0,2*n+1,2) for n in ns)):
            if abs(rs[0]-rs[1])<=rs[2]<=rs[0]+rs[1]:
                labels.append((*ns,*rs))
    return sorted(labels)


def values(row):
    raw=tuple(int(row[key]) for key in FIELD_TENSOR[1:])
    a,b,c,d=raw
    assert b>0 and d>0 and (a or c)
    assert F(a,b).denominator==b and F(c,d).denominator==d
    return raw


def unravel(index,shape):
    coords=[]
    for dim in reversed(shape):
        index,j=divmod(index,dim)
        coords.append(j)
    assert not index
    return tuple(reversed(coords))


def tensor(path,name,shape,labels,y_labels,g_labels,stats=None,spin=None):
    count=0
    previous=-1
    with path.open() as f:
        reader=csv.DictReader(f)
        assert reader.fieldnames==FIELD_TENSOR
        for row in reader:
            i=int(row["flat"])
            assert i>previous
            previous=i
            index=unravel(i,shape)
            gspin=g_labels[index[-1]][0]
            if name=="H":
                spins=tuple(y_labels[j][0] for j in index[:3])
            else:
                spins=labels[index[0]][:3]
            assert gspin<=spins[0]+spins[1]+2*spins[2]
            if spin is not None:
                assert spins==spin
            yield (i,*values(row))
            count+=1
    if stats is not None:
        assert count==stats


def read_matrix(path,shape):
    data={}
    previous=(-1,-1)
    with path.open() as f:
        reader=csv.DictReader(f)
        assert reader.fieldnames==FIELD_MAP
        for row in reader:
            key=int(row["row"]),int(row["col"])
            assert key>previous and all(0<=v<d for v,d in zip(key,shape))
            previous=key
            a,b,c,d=values(row)
            assert c==0
            data[key]=F(a,b)
    return data


def main(bundle,coefficient_table):
    manifest=json.loads((bundle/"manifest.json").read_text())
    expected={"basis":"N41-E0-averaged-sym-forward","pairing":"bilinear",
              "cap":2,"shared_cap":8,"y":Y,"g":G,"projected":P,"fixture":"rational",
              "subset":"12-13-23","regime":"physical-grid20"}
    assert all(manifest[k]==v for k,v in expected.items())
    assert [[F(v) for v in q] for q in manifest["input_key"]]==[[F(v,5) for v in q]
                  for q in ((1,2,2,4),(2,1,-4,2),(2,-4,2,1))]
    labels=projected()
    assert len(labels)==P and [list(l) for l in labels]==manifest["projected_labels"]
    yl,gl=forward(2),forward(8)
    assert len(yl)==Y and len(gl)==G
    with coefficient_table.open() as f:
        grid={int(row["n"]):F(row["rounded"]) for row in csv.DictReader(f)
              if row["digits"]=="20" and int(row["n"])<=16}
    assert sorted(grid)==list(range(17))
    assert [F(x) for x in manifest["coefficients"]]==[grid[n] for n in range(17)]
    names=("H","PH","Wy","G","W0","my","mg")
    assert set(manifest["sha256"])=={name+".csv" for name in names}
    assert set(manifest["sha256"])==set(manifest["nonzero_rows"])=={name+".csv" for name in names}
    for name in names:
        filename=name+".csv"
        assert digest(bundle/filename)==manifest["sha256"][filename]
    block={}
    with (bundle/"block-stats.csv").open() as f:
        r=csv.DictReader(f)
        assert r.fieldnames==["a","b","c","partial_nonzeros","H_nonzeros","PH_nonzeros"]
        rows=list(r)
        assert len(rows)==27
        for row,abc in zip(rows,itertools.product(range(3),range(3),range(3))):
            a,c,b=abc
            assert (int(row["a"]),int(row["b"]),int(row["c"]))==(a,b,c)
            assert all(int(row[k])>=0 for k in ("partial_nonzeros","H_nonzeros","PH_nonzeros"))
            block[(a,b,c)]=(int(row["H_nonzeros"]),int(row["PH_nonzeros"]))
    assert len(block)==27
    chunks=bundle/"chunks"
    expect={f"{name}-{a}{b}{c}.csv" for name in ("H","PH") for a,b,c in block}
    assert {p.name for p in chunks.glob("*.csv")}==expect
    counts={}
    for q,(name,shape) in enumerate((("H",(Y,Y,Y,G)),("PH",(P,G)))):
        streams=[tensor(chunks/f"{name}-{a}{b}{c}.csv",name,shape,labels,yl,gl,
                        stats[q],(a,b,c)) for (a,b,c),stats in block.items()]
        merged=heapq.merge(*streams)
        final=tensor(bundle/f"{name}.csv",name,shape,labels,yl,gl)
        count=0
        previous=-1
        for left,right in itertools.zip_longest(merged,final):
            assert left==right and left is not None and left[0]>previous
            previous=left[0]
            count+=1
        assert count==manifest["nonzero_rows"][name+".csv"]
        counts[name]=count
    matrices={name:read_matrix(bundle/f"{name}.csv",shape) for name,shape in
              {"Wy":(Y,Y),"G":(G,G),"W0":(P,P),"my":(Y,1),"mg":(G,1)}.items()}
    for name,data in matrices.items():
        assert len(data)==manifest["nonzero_rows"][name+".csv"]
        counts[name]=len(data)
    for name,lab,means in (("Wy",yl,"my"),("G",gl,"mg")):
        A=matrices[name]
        mean=matrices[means]
        assert mean=={(k,0):grid[n] for k,(n,i,j) in enumerate(lab) if i==j and grid[n]}
        for (p,q),v in A.items():
            assert A.get((q,p))==v
            n,i,j=lab[p]
            m,k,l=lab[q]
            assert i+k==j+l
        assert all(A.get((0,j),F(0))==mean.get((j,0),F(0)) for j in range(len(lab)))
    for (p,q),v in matrices["W0"].items():
        assert matrices["W0"].get((q,p))==v
        assert labels[p][3:]==labels[q][3:]
    print(json.dumps({"manifest_sha256":digest(bundle/"manifest.json"),"counts":counts,
                      "complete_chunks":len(expect),"scope":"structural capacity only"},indent=2,sort_keys=True))


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
