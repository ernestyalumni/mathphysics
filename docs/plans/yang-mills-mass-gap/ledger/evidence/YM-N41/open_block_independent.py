"""Independent selected cap-two open-block exact re-evaluation and probes.

The complete-block linear comparison and selected Cartesian matrix-unit
oracle are separate controls. No primary open-generator functions imported.
"""
import csv
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import comb, gcd, prod
from pathlib import Path
import sys

from invariant_direct_check import ZERO, ONE, plus, times, scale, column, forward_spin


ZERO_KEY = (0,)*8
YBASIS = tuple((n,i,j) for n in range(3) for i,j in product(range(n+1),repeat=2))
YINDEX = {label:i for i,label in enumerate(YBASIS)}
GBASIS = tuple((n,i,j) for n in range(9) for i,j in product(range(n+1),repeat=2))
PBASIS = tuple(ns+rs for ns in product(range(3),repeat=3)
               for rs in product(*(range(0,2*n+1,2) for n in ns))
               if abs(rs[0]-rs[1])<=rs[2]<=rs[0]+rs[1])
PINDEX = {label:i for i,label in enumerate(PBASIS)}
SELECTED = {
    "000":(((0,0),(0,0),(0,0)),),
    "111":(((0,0),(0,1),(1,0)),),
    "212":(((0,2),(1,0),(2,1)),),
    "222":(((0,0),(1,2),(2,0)),((2,1),(0,2),(1,1))),
}
GRID_HASH = "e6945ff9884915f324c0b9ad0ad3be97510bf51c1d02398c28462f9a74672897"
FIXED_MANIFEST = "eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4"
CHUNK_SEALS = {
    "000":("c81fd8ed257100189a8c3b68435e8e9b475ca7ea61385195d81ab0a15381a911",
           "c81fd8ed257100189a8c3b68435e8e9b475ca7ea61385195d81ab0a15381a911"),
    "111":("a95ec8dc53d8a0a5bc01e082c870666eca14919c623e60b016adce92bb689bce",
           "3e38ebfce8cebb067f765f69b0d8d45fc16c4edaedf4bbf4420505d292760cef"),
    "212":("9bee2b05552407e2a3997571edc3748681463b028d08b803edbd65a6c1fdbdd7",
           "55d389b23c7636ee9fb6151a4cd029fbb4a74738bd2b82b71c7bc42bc2091961"),
    "222":("6491e7dc5969cb8ebad1b3cd9b53d0e19791bf2cec21b17b64a6da70fbb06a15",
           "393b29503665c356b73f4ec8ca6f2eed53b7419038be328548cee4e6baa174eb"),
}
PARTS=("re_num","re_den","im_num","im_den")
OPEN_HEADER=("ancestor_flat","flat",*PARTS)
STATS_HEADER=("a_p","a_q","c_p","c_q","b_p","b_q","ancestor_flat",
              "partial_nonzeros","H_nonzeros","PH_nonzeros")


def quaternion(*q):
    return tuple(F(x,5) for x in q)


def qinverse(q):
    return q[0], *(-x for x in q[1:])


Q=quaternion(1,2,2,4)
P=quaternion(2,1,-4,2)
R=quaternion(2,-4,2,1)
I=(F(1),F(0),F(0),F(0))
FIXED_X=(Q,P,R)
PROBES=(
    ("flat",(I,I,I),I),
    ("rational",(P,R,Q),Q),
    ("reversed",(qinverse(Q),P,qinverse(R)),qinverse(R)),
)


def digest(path):
    h=sha256()
    with path.open("rb") as fp:
        while block:=fp.read(65536):
            h.update(block)
    return h.hexdigest()


def integer(s):
    x=int(s)
    if str(x)!=s:
        raise ValueError("noncanonical integer")
    return x


def component(n,d):
    n,d=integer(n),integer(d)
    if d<=0 or gcd(n,d)!=1:
        raise ValueError("noncanonical fraction")
    return F(n,d)


def exact_complex(parts):
    return component(*parts[:2]),component(*parts[2:])


def fraction_text(s):
    x=F(s)
    if str(x)!=s:
        raise ValueError("noncanonical grid fraction")
    return x


def read_grid(path):
    if digest(path)!=GRID_HASH:
        raise ValueError("unregistered coefficient grid")
    values={}
    factor=10**20
    with path.open(newline="") as fp:
        reader=csv.DictReader(fp)
        if reader.fieldnames!=["n","digits","direct_lo","direct_hi","factored_lo",
                               "factored_hi","rounded"]:
            raise ValueError("grid schema")
        for row in reader:
            n,d=integer(row["n"]),integer(row["digits"])
            if d!=20 or n>16:
                continue
            a,b,c,e,r=tuple(fraction_text(row[k]) for k in reader.fieldnames[2:])
            if n in values or not (0<=r<=min(a,c)<=max(a,c)<=min(b,e)<=max(b,e)
                                    <=r+F(2,factor)):
                raise ValueError("grid interval")
            if b-a>=F(1,factor) or e-c>=F(1,factor) or factor%r.denominator:
                raise ValueError("grid width")
            if any(F((x*factor)//1,factor)!=r for x in (a,c)):
                raise ValueError("grid floor")
            values[n]=r
    if set(values)!=set(range(17)) or values[0]!=1:
        raise ValueError("grid count")
    return tuple(values[n] for n in range(17))


def add_entry(table,key,val):
    new=plus(table.get(key,ZERO),val)
    if new==ZERO:
        table.pop(key,None)
    else:
        table[key]=new


def row_id(labels,pairs):
    a,b,c=(YINDEX[(n,*entry)] for n,entry in zip(labels,pairs))
    return (14*a+b)*14+c


def row_order(labels):
    a,b,c=labels
    for ea in product(range(a+1),repeat=2):
        for ec in product(range(c+1),repeat=2):
            for eb in product(range(b+1),repeat=2):
                yield (ea,eb,ec)


def decode_h(flat):
    g=flat%285
    q=flat//285
    i,j,k=q//196,(q//14)%14,q%14
    return tuple(YBASIS[n] for n in (i,j,k)),GBASIS[g],g


def seal_manifest(path,block,labels,coefs):
    manifest=json.loads((path/"manifest.json").read_text())
    expected={"basis":"N41-E0-averaged-sym-forward","pairing":"bilinear",
              "cap":2,"shared_cap":8,"y":14,"g":285,"projected":99,
              "projected_labels":[list(p) for p in PBASIS],
              "rim_labels":list(labels),"ancestor_shape":[14]*3,
              "ancestor_order":"a-entry,c-entry,b-entry,flat",
              "regime":"physical-grid20","coefficients":[str(c) for c in coefs]}
    if any(manifest.get(k)!=v for k,v in expected.items()):
        raise ValueError(f"block {block} manifest geometry/grid")
    names={"H-open.csv","PH-open.csv","row-stats.csv"}
    if set(manifest["sha256"])!=names or set(manifest["rows"])!=names:
        raise ValueError("block hash/count inventory")
    for name in names:
        if digest(path/name)!=manifest["sha256"][name]:
            raise ValueError("block file digest")
    return manifest


def stats_table(path,labels,manifest):
    stats={}
    positions={}
    order=list(row_order(labels))
    with (path/"row-stats.csv").open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=STATS_HEADER:
            raise ValueError("row stats schema")
        for index,row in enumerate(reader):
            nums=tuple(map(integer,row))
            if len(nums)!=10 or min(nums)<0 or index>=len(order):
                raise ValueError("row stats extent")
            ea,eb,ec=order[index]
            idx=row_id(labels,(ea,eb,ec))
            if nums[:7]!=(*ea,*ec,*eb,idx):
                raise ValueError("ancestor selector orientation/order")
            positions[idx]=index
            stats[idx]=nums[7:]
    if len(stats)!=len(order) or len(stats)!=manifest["rows"]["row-stats.csv"]:
        raise ValueError("incomplete row stats")
    for i,kind in ((1,"H"),(2,"PH")):
        if (sum(v[i] for v in stats.values())!=manifest["rows"][kind+"-open.csv"]
            or max(v[i] for v in stats.values())!=manifest[f"max_{kind}_nonzeros_per_ancestor"]):
            raise ValueError("statistics mismatch with manifest")
    weights={row_id(labels,pairs):multiply_gaussian(
             forward_spin(q,n)[entry] for q,n,entry in zip(FIXED_X,labels,pairs))
             for pairs in order}
    return stats,positions,weights


def multiply_gaussian(vals):
    result=ONE
    for value in vals:
        result=times(result,value)
    return result


def read_open(path,kind,labels,stats,positions,weights,selected):
    data={idx:{} for idx in selected}
    merged={}
    counts=dict.fromkeys(stats,0)
    previous=(-1,-1)
    with (path/(kind+"-open.csv")).open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=OPEN_HEADER:
            raise ValueError("open table schema")
        for row in reader:
            if len(row)!=6:
                raise ValueError("open table fields")
            idx,flat=map(integer,row[:2])
            if idx not in positions or min(flat,idx)<0:
                raise ValueError("open table key")
            order=(positions[idx],flat)
            if order<=previous:
                raise ValueError("nonmonotonic selector/flat")
            previous=order
            value=exact_complex(row[2:])
            if value==ZERO or value[1]:
                raise ValueError("complex or zero open coefficient")
            if kind=="H":
                if flat>=14**3*285:
                    raise ValueError("H dimension")
                ys,g,_=decode_h(flat)
                if tuple(n for n,_,_ in ys)!=labels or g[0]>sum(labels)+labels[2]:
                    raise ValueError("H output degree")
            else:
                if flat>=99*285:
                    raise ValueError("PH dimension")
                p,g=divmod(flat,285)
                if PBASIS[p][:3]!=labels or GBASIS[g][0]>sum(labels)+labels[2]:
                    raise ValueError("PH output degree")
            counts[idx]+=1
            weight=weights[idx]
            if weight!=ZERO:
                add_entry(merged,flat,scale(weight,value[0]))
            if idx in data:
                data[idx][flat]=value
    stat_column=1 if kind=="H" else 2
    if any(counts[idx]!=stats[idx][stat_column] for idx in counts):
        raise ValueError("open table support per row")
    return data,merged,sum(counts.values())


def fixed_chunk(bundle,block,kind):
    path=bundle/"chunks"/f"{kind}-{block}.csv"
    if digest(path)!=CHUNK_SEALS[block][kind=="PH"]:
        raise ValueError("wrong fixed-x chunk seal")
    result={}
    last=-1
    with path.open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=("flat",*PARTS):
            raise ValueError("fixed-x chunk schema")
        for row in reader:
            flat=integer(row[0])
            if flat<=last:
                raise ValueError("fixed-x chunk order")
            value=exact_complex(row[1:])
            if value==ZERO:
                raise ValueError("fixed-x explicit zero")
            result[flat]=value
            last=flat
    return result


@cache
def color_map(label):
    n,i,j=label
    out=[]
    for R in range(0,2*n+1,2):
        A=i-j+R//2
        if 0<=A<=R:
            c=column(n,n,R,A).get((i,n-j),F(0))
            if c:
                out.append(((R,A),c/F((-1)**j*comb(n,j))))
    return tuple(out)


@cache
def singlet(R,S,T):
    if not abs(R-S)<=T<=R+S or (R+S-T)%2:
        return {}
    return {(i,j,T-p):c*(-1)**p*comb(T,p)
            for p in range(T+1) for (i,j),c in column(R,S,T,p).items()}


def independent_projection(h,labels):
    result={}
    for flat,value in h.items():
        ys,_,g_index=decode_h(flat)
        for terms in product(*(color_map(y) for y in ys)):
            rs=tuple(term[0][0] for term in terms)
            weights=tuple(term[0][1] for term in terms)
            c=singlet(*rs).get(weights,F(0))
            if c:
                coeff=c*prod(term[1] for term in terms)
                add_entry(result,285*PINDEX[labels+rs]+g_index,scale(value,coeff))
    return result


# Independent direct Cartesian polynomial in eight nonshared quaternion scalars.
def constant(re,im=0):
    value=(F(re),F(im))
    return {ZERO_KEY:value} if value!=ZERO else {}


def scalar_variable(i):
    return {tuple(int(j==i) for j in range(8)):ONE}


def poly_add(*terms):
    result={}
    for p in terms:
        for key,value in p.items():
            add_entry(result,key,value)
    return result


def poly_scale(p,c):
    return {key:val for key,value in p.items()
            if (val:=times(value,c))!=ZERO}


def poly_mul(p,q):
    out={}
    for k,a in p.items():
        for l,b in q.items():
            add_entry(out,tuple(i+j for i,j in zip(k,l)),times(a,b))
    return out


def poly_power(p,n):
    result=constant(1)
    for _ in range(n):
        result=poly_mul(result,p)
    return result


def fundamental(q):
    a,b,c,d=q
    ib,id=poly_scale(b,(F(0),F(1))),poly_scale(d,(F(0),F(1)))
    return ((poly_add(a,ib),poly_add(c,id)),
            (poly_add(poly_scale(c,(F(-1),F(0))),id),
             poly_add(a,poly_scale(ib,(F(-1),F(0))))))


def matrix(q):
    return fundamental(tuple(constant(x) for x in q))


def inverse(M):
    return ((M[1][1],poly_scale(M[0][1],(F(-1),F(0)))),
            (poly_scale(M[1][0],(F(-1),F(0))),M[0][0]))


def matmul(A,B):
    return tuple(tuple(poly_add(*(poly_mul(A[i][k],B[k][j]) for k in range(2)))
                       for j in range(2)) for i in range(2))


def word(*matrices):
    result=matrices[0]
    for M in matrices[1:]:
        result=matmul(result,M)
    return result


def selector(M,n,p,q):
    """The coefficient of ancestor entry (p,q) in Tr(D(X) D(W)) is D(W)_(q,p)."""
    i,j=q,p
    a,b=M[0]
    c,d=M[1]
    result={}
    for k in range(n-j+1):
        l=i-k
        if not 0<=l<=j:
            continue
        term=constant(comb(n-j,k)*comb(j,l))
        for base,power in ((a,n-j-k),(c,k),(b,j-l),(d,l)):
            term=poly_mul(term,poly_power(base,power))
        result=poly_add(result,term)
    return result


@cache
def scalar_moment(coefs,n):
    def choose(a,b):
        return comb(a,b) if 0<=b<=a else 0
    return sum((choose(n,(n-r)//2)-choose(n,(n-r)//2-1))*(r+1)*coefs[r]
               for r in range(n%2,n+1,2))/2**n


@cache
def central_moment(coefs,powers):
    scalar,*v=powers
    if any(x%2 for x in v):
        return F(0)
    h=sum(v)//2
    angular=F(prod(prod(range(1,x,2)) for x in v),prod(range(3,2*h+2,2)))
    radial=sum((-1)**j*comb(h,j)*scalar_moment(coefs,scalar+2*j)
               for j in range(h+1))
    return angular*radial


def direct_h(labels,pairs,ys,g,coefs):
    n2=fundamental(tuple(scalar_variable(i) for i in range(4)))
    n3=fundamental(tuple(scalar_variable(i) for i in range(4,8)))
    G=matrix(g)
    A,B,C=tuple(matrix(q) for q in ys)
    # Actual three oriented paths after the ancestor factor.
    words=(word(inverse(A),inverse(G),inverse(n2)),
           word(inverse(B),inverse(G),inverse(n3)),
           word(n2,G,inverse(C),inverse(G),inverse(n3)))
    poly=constant(1)
    for n,(p,q),W in zip(labels,pairs,words):
        rim=poly_scale(selector(W,n,p,q),((n+1)*coefs[n]**2,F(0)))
        poly=poly_mul(poly,rim)
    val=ZERO
    for key,c in poly.items():
        moment=central_moment(coefs,key[:4])*central_moment(coefs,key[4:])
        val=plus(val,scale(c,moment))
    return val


def h_value(h,ys,g):
    value=ZERO
    for flat,c in h.items():
        labels,glabel,_=decode_h(flat)
        factors=[forward_spin(q,n)[i,j] for q,(n,i,j) in zip((*ys,g),(*labels,glabel))]
        value=plus(value,times(c,multiply_gaussian(factors)))
    return value


def parts(z):
    return tuple(k for x in z for k in (x.numerator,x.denominator))


def run(block,path,bundle,grid,output):
    if block not in SELECTED:
        raise ValueError("unregistered spin block")
    if digest(bundle/"manifest.json")!=FIXED_MANIFEST:
        raise ValueError("wrong fixed-x capacity bundle")
    coefs=read_grid(grid)
    labels=tuple(map(int,block))
    manifest=seal_manifest(path,block,labels,coefs)
    stats,positions,weights=stats_table(path,labels,manifest)
    pairs=SELECTED[block]
    ids=tuple(row_id(labels,p) for p in pairs)
    h,merged_h,hcount=read_open(path,"H",labels,stats,positions,weights,ids)
    ph,merged_ph,phcount=read_open(path,"PH",labels,stats,positions,weights,ids)
    if merged_h!=fixed_chunk(bundle,block,"H") or merged_ph!=fixed_chunk(bundle,block,"PH"):
        raise ValueError("complete block fixed-x re-evaluation differs")
    records=[]
    mutation=False
    for idx,entry in zip(ids,pairs):
        if independent_projection(h[idx],labels)!=ph[idx]:
            raise ValueError("selected physical common projection differs")
        for name,ys,g in PROBES:
            direct=direct_h(labels,entry,ys,g,coefs)
            reconstructed=h_value(h[idx],ys,g)
            if direct!=reconstructed:
                raise ValueError(f"matrix-unit probe differs: {block} {idx} {name}")
            records.append((idx,name,*parts(direct)))
            swapped=tuple((q,p) for p,q in entry)
            if swapped!=entry and direct_h(labels,swapped,ys,g,coefs)!=direct:
                mutation=True
    if block!="000" and not mutation:
        raise ValueError("ancestor transpose mutation invisible")
    with output.open("x",newline="") as fp:
        writer=csv.writer(fp,lineterminator="\n")
        writer.writerow(("ancestor_flat","probe",*PARTS))
        writer.writerows(records)
    print(json.dumps({"block":block,"ancestor_rows":len(stats),"H_nonzeros":hcount,
                      "PH_nonzeros":phcount,"fixed_x_H":len(merged_h),"fixed_x_PH":len(merged_ph),
                      "selected_rows":len(ids),"selected_PH":sum(len(row) for row in ph.values()),
                      "direct_probes":len(records),"transpose_detected":mutation,
                      "manifest_sha256":digest(path/"manifest.json")},sort_keys=True))


if __name__=="__main__":
    if len(sys.argv)!=6:
        sys.exit("usage: open_block_independent.py BLOCK BLOCK_DIR FIXED_BUNDLE HIGHER_GRID NEW_CSV")
    run(sys.argv[1],*map(Path,sys.argv[2:]))
