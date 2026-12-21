"""Independent cap-two center-pair exact samples and generic pair-only preflight."""
import csv
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, groupby
import json
from math import ceil, gcd, isqrt, lcm, prod
from pathlib import Path
import sys

from f6_independent import (
    BLOCKS, YBASIS, GBASIS, PBASIS, PARTS, digest, integer, real_component,
    raw_order, raw_flat, sparse_stream,
)
from f4_independent_total_color import TOTAL_HEADER, MEAN_HEADER, PAIR_HEADER, MOMENTS


F6_SEAL="c4edd5f2268f5440b949300bf4e30dc10720c27903fc6770344327acec157e29"
E2C_SEAL="eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4"
MAP_SHAPES={"Wy":(14,14),"G":(285,285),"W0":(99,99),"my":(14,1),"mg":(285,1)}
ARRAYS=("H","PH",*MAP_SHAPES)


def read_maps(bundle):
    path=bundle/"manifest.json"
    if digest(path)!=E2C_SEAL:
        raise ValueError("unregistered E2c reference")
    mf=json.loads(path.read_text())
    tables={}
    for name,(height,width) in MAP_SHAPES.items():
        filename=name+".csv"
        file=bundle/filename
        if digest(file)!=mf["sha256"][filename]:
            raise ValueError("local Gram/mean seal")
        values={}
        last=(-1,-1)
        with file.open(newline="") as fp:
            reader=csv.reader(fp)
            if tuple(next(reader))!=("row","col",*PARTS):
                raise ValueError("local map schema")
            for row in reader:
                if len(row)!=6:
                    raise ValueError("map entry width")
                i,j=map(integer,row[:2])
                if not (0<=i<height and 0<=j<width) or (i,j)<=last:
                    raise ValueError("map sparse index")
                a,b=real_component(*row[2:4]),real_component(*row[4:])
                if not a or b:
                    raise ValueError("zero or nonreal map")
                if name in ("Wy","G"):
                    basis=YBASIS if name=="Wy" else GBASIS
                    n,p,q=basis[i]
                    m,r,s=basis[j]
                    if p-q+r-s:
                        raise ValueError("central Gram violates opposite charge")
                elif name in ("my","mg"):
                    basis=YBASIS if name=="my" else GBASIS
                    if basis[i][1]!=basis[i][2]:
                        raise ValueError("central mean carries charge")
                values[i,j]=a
                last=i,j
        if len(values)!=mf["nonzero_rows"][filename]:
            raise ValueError("map support count")
        if name in ("Wy","G","W0") and any(values.get((j,i))!=x
                                            for (i,j),x in values.items()):
            raise ValueError("map symmetry")
        tables[name]=values
    return tables


def center_layout(root):
    path=root/"manifest.json"
    if digest(path)!=F6_SEAL:
        raise ValueError("unregistered F6 center bundle")
    mf=json.loads(path.read_text())
    labels=tuple(map(tuple,mf["center_labels"]))
    if len(labels)!=630 or tuple(sorted(set(labels)))!=labels:
        raise ValueError("center label count/order")
    groups=tuple(tuple(k for k in labels if k[-2]==R) for R in range(0,13,2))
    if (tuple(map(len,groups))!=(99,204,183,99,36,8,1)
        or any(k[-1]!=k[-2]//2 for k in labels)):
        raise ValueError("center group dimensions")
    if tuple(mf["block_order"])!=BLOCKS:
        raise ValueError("block order")
    return mf,labels,groups


def sample_keys(groups):
    result=[]
    for group in groups:
        pairs={(group[0],group[0]),(group[-1],group[-1])}
        if len(group)>1:
            pairs.add((group[0],group[-1]))
            mixed=next(((l,r) for l,r in combinations(group,2) if l[:3]!=r[:3]),None)
            alternate=next(((l,r) for l,r in combinations(group,2) if l[:3]==r[:3]),None)
            if mixed is not None:
                pairs.add(mixed)
            if alternate is not None:
                pairs.add(alternate)
        result.extend(sorted(pairs))
    return tuple(result)


def decode_flat(flat,kind):
    if kind=="H":
        q,g=divmod(flat,285)
        return q//196,(q//14)%14,q%14,g
    return divmod(flat,285)


def zero_charge(coords,kind):
    if kind=="PH":
        return GBASIS[coords[1]][1]==GBASIS[coords[1]][2]
    labels=[YBASIS[i] for i in coords[:3]]+[GBASIS[coords[3]]]
    return sum(p-q for _,p,q in labels)==0


def charge_stream(file,index_name,indices,ns,kind):
    for idx,flat,val in sparse_stream(file,index_name,indices,ns,kind):
        coords=decode_flat(flat,kind)
        if not zero_charge(coords,kind):
            raise ValueError(f"nonzero charge: {file.name} {idx} {flat}")
        yield idx,coords,val


def add_entry(table,key,value):
    val=table.get(key,0)+value
    if val:
        table[key]=val
    else:
        table.pop(key,None)


def scan_arrays(root,mf,labels,pairs,tables,compute_means=True):
    selected={k for pair in pairs for k in pair}
    mean_values={key:F(0) for key in labels} if compute_means else {}
    data={kind:{key:{} for key in selected} for kind in ("H","PH")}
    den={kind:1 for kind in data}
    max_norm={kind:F(0) for kind in data}
    counts={}
    my={i:val for (i,_),val in tables["my"].items()}
    mg={i:val for (i,_),val in tables["mg"].items()}
    for block in BLOCKS:
        ns=tuple(map(int,block))
        directory=root/block
        path=directory/"manifest.json"
        if digest(path)!=mf["block_manifests"][block]:
            raise ValueError("F6 block manifest seal")
        local=json.loads(path.read_text())
        if local["rim_labels"]!=list(ns):
            raise ValueError("F6 block labels")
        for name,expected in local["sha256"].items():
            if digest(directory/name)!=expected:
                raise ValueError("F6 block array/stats seal")
        raw_indices=tuple(raw_flat(raw) for raw in raw_order(ns,True))
        center_indices=tuple(i for i,key in enumerate(labels) if key[:3]==ns)
        for kind in ("H","PH"):
            name="raw-"+kind+".csv"
            n=sum(1 for _ in charge_stream(directory/name,"ancestor_flat",raw_indices,ns,kind))
            if n!=local["rows"][name]:
                raise ValueError("raw charge scan count")
            counts[name]=counts.get(name,0)+n
            name="center-"+kind+".csv"
            n=0
            for idx,stream in groupby(charge_stream(directory/name,"center_flat",
                                                   center_indices,ns,kind),lambda row:row[0]):
                key=labels[idx]
                norm=F(0)
                for _,coords,value in stream:
                    n+=1
                    den[kind]=lcm(den[kind],value.denominator)
                    norm+=abs(value)
                    if kind=="H" and compute_means:
                        factor=prod(my.get(i,F(0)) for i in coords[:3])*mg.get(coords[3],F(0))
                        if factor:
                            mean_values[key]+=value*factor
                    if key in selected:
                        data[kind][key][coords]=value
                max_norm[kind]=max(max_norm[kind],norm)
            if n!=local["rows"][name]:
                raise ValueError("center charge scan count")
            counts[name]=counts.get(name,0)+n
    if any(counts[k]!=mf["rows"][k] for k in counts):
        raise ValueError("aggregate support")
    if any(val for key,val in mean_values.items() if key[-2]!=0):
        raise ValueError("nontrivial total-color mean")
    return data,mean_values,den,max_norm,counts


def map_norms(tables):
    den={}
    norms={}
    for name,table in tables.items():
        den[name]=lcm(*(x.denominator for x in table.values()))
        if name in ("my","mg"):
            norms[name]=max(map(abs,table.values()),default=F(0))
        else:
            cols={}
            for (i,j),v in table.items():
                cols[j]=cols.get(j,F(0))+abs(v)
            norms[name]=max(cols.values(),default=F(0))
    return den,norms


def scalar_products(d):
    h,ph,wy,g,w0,my,mg=(d[name] for name in ARRAYS)
    return dict(zip(MOMENTS,(h*my**3*mg,h*h*my**6*g,
                            h*h*mg**2*wy**3,h*h*wy**3*g,
                            ph*ph*mg**2*w0,ph*ph*w0*g)))


def primes_for(L,D,B):
    limit=isqrt(2**31-1)
    flags=bytearray(b"\x01")*(limit+1)
    flags[:2]=b"\x00\x00"
    for n in range(2,isqrt(limit)+1):
        if flags[n]:
            flags[n*n:limit+1:n]=b"\x00"*((limit-n*n)//n+1)
    divisors=tuple(i for i,f in enumerate(flags) if f)
    primes=[]
    modulus=1
    for n in range(2**31-1,2**30,-2):
        if gcd(n,L)!=1 or gcd(n,D)!=1:
            continue
        if any(n%p==0 for p in divisors if p*p<=n):
            continue
        primes.append(n)
        modulus*=n
        if modulus>2*B:
            return primes,modulus
    raise ValueError("prime inventory exhausted")


def preflight(den,norm):
    L=lcm(*den.values())
    clears=scalar_products(den)
    D=lcm(*clears.values())
    component=scalar_products(norm)
    B=ceil(D*max(component.values()))
    primes,modulus=primes_for(L,D,B)
    if not modulus>2*B or prod(primes)!=modulus:
        raise ValueError("insufficient CRT")
    encode=lambda d:{k:str(x) for k,x in d.items()}
    return {"input_denominators":encode(den),"input_denominator_lcm":str(L),
            "scalar_clearings":encode(clears),"scalar_lcm_clearing":str(D),
            "raw_component_bounds":encode(component),"row_component_norms":encode(norm),
            "scaled_component_bound":str(B),"primes":primes,"prime_product":str(modulus),
            "strict_crt_margin":str(modulus-2*B)}


def integer_scaled(table,den):
    return {k:v.numerator*(den//v.denominator) for k,v in table.items()}


def columns(table):
    result={}
    for (i,j),v in table.items():
        result.setdefault(j,[]).append((i,v))
    return result


def average(tensor,mean_by_axis):
    result={}
    for key,value in tensor.items():
        coeff=prod(mean.get(key[axis],0) for axis,mean in mean_by_axis.items())
        if coeff:
            kept=tuple(x for axis,x in enumerate(key) if axis not in mean_by_axis)
            add_entry(result,kept,value*coeff)
    return result


def sparse_bilinear(left,right,axis_maps):
    """Integer sparse right transform, pruning finalized prefixes to left support."""
    if not left or not right:
        return 0
    transformed=right
    for axis,column_map in enumerate(axis_maps):
        allowed={key[:axis+1] for key in left}
        updated={}
        for key,value in transformed.items():
            for target,c in column_map.get(key[axis],()):
                new_key=(*key[:axis],target,*key[axis+1:])
                if new_key[:axis+1] in allowed:
                    add_entry(updated,new_key,value*c)
        transformed=updated
        if not transformed:
            return 0
    return sum(v*transformed.get(k,0) for k,v in left.items())


def compute_pairs(pairs,data,tables,den):
    h={key:integer_scaled(row,den["H"]) for key,row in data["H"].items()}
    ph={key:integer_scaled(row,den["PH"]) for key,row in data["PH"].items()}
    maps={name:integer_scaled(table,den[name]) for name,table in tables.items()}
    my={i:v for (i,_),v in maps["my"].items()}
    mg={i:v for (i,_),v in maps["mg"].items()}
    wy,g,w0=(columns(maps[name]) for name in ("Wy","G","W0"))
    z={key:average(row,{0:my,1:my,2:my}) for key,row in h.items()}
    u={key:average(row,{3:mg}) for key,row in h.items()}
    u0={key:average(row,{1:mg}) for key,row in ph.items()}
    clears=scalar_products(den)
    forms={"Z":(z,(g,)),"U":(u,(wy,wy,wy)),"V":(h,(wy,wy,wy,g)),
           "U0":(u0,(w0,)),"V0":(ph,(w0,g))}
    result={}
    for moment,(vectors,axis_maps) in forms.items():
        for left,right in pairs:
            numerator=sparse_bilinear(vectors[left],vectors[right],axis_maps)
            result[moment,left,right]=F(numerator,clears[moment])
            # On the first predeclared off-diagonal per R, the reverse
            # computation independently checks bilinear symmetry.
            if left!=right:
                reverse=sparse_bilinear(vectors[right],vectors[left],axis_maps)
                if reverse!=numerator:
                    raise ValueError("sample reversal differs")
    return result


def fraction_parts(x):
    return x.numerator,x.denominator,0,1


def host_preflight(root,bundle,output):
    """Pair-only exact arithmetic, deliberately no mean or pair evaluation."""
    mf,labels,groups=center_layout(root)
    tables=read_maps(bundle)
    pairs=sample_keys(groups)
    _,_,den,norm,counts=scan_arrays(root,mf,labels,(),tables,compute_means=False)
    map_den,map_norm=map_norms(tables)
    den.update(map_den)
    norm.update(map_norm)
    pre=preflight(den,norm)
    pre.update({"F6_manifest_sha256":F6_SEAL,"E2c_manifest_sha256":E2C_SEAL,
                "charge_support_counts":counts,
                "sample_pairs_per_R":{str(R):sum(l[-2]==R for l,_ in pairs)
                                      for R in range(0,13,2)},
                "mean_rows":99,"sample_pair_rows":5*len(pairs)})
    output.mkdir(exist_ok=False)
    with (output/"preflight.json").open("x") as fp:
        json.dump(pre,fp,indent=2,sort_keys=True)
        fp.write("\n")
    print(f"all raw/center charge checks, exact denominator and norm bounds; "
          f"{len(pre['primes'])} pair-only primes; no mean/pair evaluations")


def main(root,bundle,output):
    mf,labels,groups=center_layout(root)
    tables=read_maps(bundle)
    pairs=sample_keys(groups)
    data,means,den,norm,counts=scan_arrays(root,mf,labels,pairs,tables)
    map_den,map_norm=map_norms(tables)
    den.update(map_den)
    norm.update(map_norm)
    pre=preflight(den,norm)
    clears=scalar_products(den)
    if any(clears["M"]%x.denominator for x in means.values()):
        raise ValueError("mean clearing")
    result=compute_pairs(pairs,data,tables,den)
    if any(clears[m]%x.denominator for (m,_,_),x in result.items()):
        raise ValueError("pair clearing")
    output.mkdir(exist_ok=False)
    with (output/"reduced-mean.csv").open("x",newline="") as fp:
        writer=csv.writer(fp,lineterminator="\n")
        writer.writerow(MEAN_HEADER)
        for key in groups[0]:
            writer.writerow((*key,*fraction_parts(means[key])))
    with (output/"sample-pairs.csv").open("x",newline="") as fp:
        writer=csv.writer(fp,lineterminator="\n")
        writer.writerow(PAIR_HEADER)
        for moment in MOMENTS[1:]:
            for left,right in pairs:
                writer.writerow((moment,*left,*right,*fraction_parts(result[moment,left,right])))
    pre.update({"F6_manifest_sha256":F6_SEAL,"E2c_manifest_sha256":E2C_SEAL,
                "charge_support_counts":counts,
                "sample_pairs_per_R":{str(R):sum(l[-2]==R for l,_ in pairs)
                                      for R in range(0,13,2)},
                "mean_rows":99,"sample_pair_rows":len(result)})
    with (output/"preflight.json").open("x") as fp:
        json.dump(pre,fp,indent=2,sort_keys=True)
        fp.write("\n")
    print(f"all630 mean values and raw/center charge checks; 99 mean outputs, "
          f"{len(pairs)} pairs x5 exact moments; {len(pre['primes'])} pair-only primes")


if __name__=="__main__":
    if len(sys.argv)==5 and sys.argv[1]=="preflight":
        host_preflight(*map(Path,sys.argv[2:]))
    elif len(sys.argv)==4:
        main(*map(Path,sys.argv[1:]))
    else:
        sys.exit("usage: cap2_center_pair_independent.py [preflight] F6_BUNDLE E2C_BUNDLE NEW_DIR")
