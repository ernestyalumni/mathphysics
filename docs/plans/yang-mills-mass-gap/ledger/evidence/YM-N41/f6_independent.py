"""Independent cap-two central-weight map and equality controls on sealed F6 blocks."""
import csv
from fractions import Fraction as F
from hashlib import sha256
from itertools import groupby, product
import json
from math import comb, prod
from pathlib import Path
import sys

from f4_independent_total_color import (
    MAP_HEADER, ZERO, ONE, plus, times, scale, add_entry, transforms, split_raw,
    eval_raw, conjugated, Q, P, V,
)


YBASIS=tuple((n,i,j) for n in range(3) for i,j in product(range(n+1),repeat=2))
YINDEX={k:i for i,k in enumerate(YBASIS)}
GBASIS=tuple((n,i,j) for n in range(9) for i,j in product(range(n+1),repeat=2))
PBASIS=tuple(ns+rs for ns in product(range(3),repeat=3)
             for rs in product(*(range(0,2*n+1,2) for n in ns))
             if abs(rs[0]-rs[1])<=rs[2]<=rs[0]+rs[1])
RAWS=tuple(tuple(x for local in triple for x in local)
           for triple in product(YBASIS,repeat=3)
           if sum(p-q for _,p,q in triple)==0)
BLOCKS=tuple(f"{a}{b}{c}" for a,c,b in product(range(3),repeat=3))
OLD_SEALS={
    "000":"51bcd3c120afc0f952d32a353fdccc35ac1b21cd5d9b0d6d558fd9bbf7077b23",
    "111":"d84da8fa70d5f2509aa801fc67415e84d3c05c616f3aea0380d57c846d125a5d",
    "212":"54d6c9ad21d82da93abbd00dba7467f273df70681883cdb98797488690b1bd19",
    "222":"69291dc97ab18bd36c4836e1e452233c8218cd5ad5e00a44a4c216f7ba258603",
}
GRID_HASH="e6945ff9884915f324c0b9ad0ad3be97510bf51c1d02398c28462f9a74672897"
PARTS=("re_num","re_den","im_num","im_den")
STATS_HEADER=("a_p","a_q","c_p","c_q","b_p","b_q","ancestor_flat",
              "partial_nonzeros","H_nonzeros","PH_nonzeros")
CENTER_STATS=("center_flat","H_nonzeros","PH_nonzeros")


def digest(path):
    h=sha256()
    with path.open("rb") as fp:
        while piece:=fp.read(65536):
            h.update(piece)
    return h.hexdigest()


def integer(s):
    n=int(s)
    if str(n)!=s:
        raise ValueError("noncanonical integer")
    return n


def real_component(n,d):
    n,d=integer(n),integer(d)
    x=F(n,d)
    if x.numerator!=n or x.denominator!=d:
        raise ValueError("noncanonical component")
    return x


def read_grid(path):
    if digest(path)!=GRID_HASH:
        raise ValueError("wrong frozen grid")
    coefs={}
    with path.open(newline="") as fp:
        reader=csv.DictReader(fp)
        if reader.fieldnames!=["n","digits","direct_lo","direct_hi","factored_lo",
                               "factored_hi","rounded"]:
            raise ValueError("grid schema")
        for row in reader:
            n,d=integer(row["n"]),integer(row["digits"])
            if d!=20 or n>16:
                continue
            a,b,c,e,r=tuple(F(row[k]) for k in reader.fieldnames[2:])
            if n in coefs or not 0<=r<=min(a,c)<=max(a,c)<=min(b,e)<=max(b,e)<=r+F(2,10**20):
                raise ValueError("grid interval")
            if b-a>=F(1,10**20) or e-c>=F(1,10**20) or 10**20%r.denominator:
                raise ValueError("grid width")
            if any(F((x*10**20)//1,10**20)!=r for x in (a,c)):
                raise ValueError("grid floor")
            coefs[n]=r
    if set(coefs)!=set(range(17)) or coefs[0]!=1:
        raise ValueError("grid extent")
    return tuple(str(coefs[n]) for n in range(17))


def add_real(table,key,val):
    result=table.get(key,F(0))+val
    if result:
        table[key]=result
    else:
        table.pop(key,None)


def map_tables():
    fwd={}
    inv={}
    for raw in RAWS:
        row={}
        for total,c,b in transforms(raw):
            if total[-1]!=total[-2]//2 or total in row:
                raise ValueError("invalid zero-weight channel")
            row[total]=c
            inv.setdefault(total,{})[raw]=b
        fwd[raw]=row
    labels=tuple(sorted(inv))
    if len(fwd)!=630 or len(inv)!=630:
        raise ValueError("630 central dimension")
    for raw,targets in fwd.items():
        values={}
        for total,c in targets.items():
            for image,d in inv[total].items():
                add_real(values,image,c*d)
        if values!={raw:F(1)}:
            raise ValueError("center basis raw identity")
    for total,targets in inv.items():
        values={}
        for raw,c in targets.items():
            for image,d in fwd[raw].items():
                add_real(values,image,c*d)
        if values!={total:F(1)}:
            raise ValueError("center basis inverse identity")
    counts=tuple(sum(t[-2]==R for t in labels) for R in range(0,13,2))
    if counts!=(99,204,183,99,36,8,1):
        raise ValueError("cap-two color multiplicities")
    return fwd,inv,labels


def emit_maps(output,maps):
    forward,inverse,_=maps
    output.mkdir(exist_ok=False)
    for name in ("center-forward","center-inverse"):
        with (output/(name+".csv")).open("x",newline="") as fp:
            writer=csv.writer(fp,lineterminator="\n")
            writer.writerow(MAP_HEADER)
            for raw,row in forward.items():
                for total,c in sorted(row.items()):
                    val=c if name=="center-forward" else inverse[total][raw]
                    writer.writerow((*raw,*total,val.numerator,val.denominator))
    print(f"630 central rows and both identities; {sum(map(len,forward.values()))} map nonzeros")


def raw_flat(raw):
    i,j,k=(YINDEX[x] for x in split_raw(raw))
    return (14*i+j)*14+k


def raw_order(ns,zero_only):
    a,b,c=ns
    for ap,aq in product(range(a+1),repeat=2):
        for cp,cq in product(range(c+1),repeat=2):
            for bp,bq in product(range(b+1),repeat=2):
                if not zero_only or ap-aq+bp-bq+cp-cq==0:
                    yield (a,ap,aq,b,bp,bq,c,cp,cq)


def validate_flat(flat,ns,kind):
    if kind=="H":
        if not 0<=flat<14**3*285:
            raise ValueError("H range")
        q,g=divmod(flat,285)
        ys=(YBASIS[q//196],YBASIS[(q//14)%14],YBASIS[q%14])
        if tuple(k[0] for k in ys)!=ns:
            raise ValueError("H wrong fixed output labels")
    else:
        if not 0<=flat<99*285:
            raise ValueError("PH range")
        p,g=divmod(flat,285)
        if PBASIS[p][:3]!=ns:
            raise ValueError("PH wrong fixed output labels")
    if GBASIS[g][0]>sum(ns)+ns[2]:
        raise ValueError("output shared degree")


def read_raw_stats(path,ns):
    order=list(raw_order(ns,True))
    stats={}
    with path.open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=STATS_HEADER:
            raise ValueError("raw stats header")
        for i,row in enumerate(reader):
            vals=tuple(map(integer,row))
            if i>=len(order) or len(vals)!=10 or min(vals)<0:
                raise ValueError("raw stats row/count")
            a,ap,aq,b,bp,bq,c,cp,cq=order[i]
            idx=raw_flat(order[i])
            if vals[:7]!=(ap,aq,cp,cq,bp,bq,idx):
                raise ValueError("raw selector order")
            stats[idx]=vals[7:]
    if len(stats)!=len(order):
        raise ValueError("raw stats coverage")
    return stats


def read_center_stats(path,centers):
    stats={}
    with path.open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=CENTER_STATS:
            raise ValueError("center stats header")
        for i,row in enumerate(reader):
            vals=tuple(map(integer,row))
            if i>=len(centers) or len(vals)!=3 or vals[0]!=centers[i] or min(vals)<0:
                raise ValueError("center stats selector order")
            stats[vals[0]]=vals[1:]
    if len(stats)!=len(centers):
        raise ValueError("center stats completeness")
    return stats


def sparse_stream(path,index_name,order,ns,kind):
    positions={idx:i for i,idx in enumerate(order)}
    last=(-1,-1)
    with path.open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=(index_name,"flat",*PARTS):
            raise ValueError("sparse header")
        for row in reader:
            if len(row)!=6:
                raise ValueError("sparse row width")
            idx,flat=map(integer,row[:2])
            if idx not in positions:
                raise ValueError("unexpected selector")
            key=(positions[idx],flat)
            if key<=last:
                raise ValueError("unordered sparse entries")
            last=key
            validate_flat(flat,ns,kind)
            val=real_component(*row[2:4])
            im=real_component(*row[4:6])
            if not val or im:
                raise ValueError("zero or nonreal stored coefficient")
            yield idx,flat,val


def read_raw(path,stats,ns,kind):
    out={idx:{} for idx in stats}
    for idx,flat,val in sparse_stream(path,"ancestor_flat",stats,ns,kind):
        out[idx][flat]=val
    col=1 if kind=="H" else 2
    if any(len(row)!=stats[idx][col] for idx,row in out.items()):
        raise ValueError("raw stats support mismatch")
    return out


def compare_center(path,stats,raw,weights,ns,kind):
    col=0 if kind=="H" else 1
    stream=groupby(sparse_stream(path,"center_flat",stats,ns,kind),lambda row:row[0])
    next_group=next(stream,None)
    total=0
    for idx,counts in stats.items():
        expected={}
        for raw_index,c in weights[idx]:
            for flat,val in raw[raw_index].items():
                add_real(expected,flat,c*val)
        observed={}
        if next_group is not None and next_group[0]==idx:
            observed={flat:val for _,flat,val in next_group[1]}
            next_group=next(stream,None)
        if len(observed)!=counts[col] or observed!=expected:
            raise ValueError(f"center accumulation differs: {ns} {kind} {idx}")
        total+=len(observed)
    if next_group is not None:
        raise ValueError("extra center selector")
    return total


def compare_full_subset(old_path,block,kind,raw,ns):
    manifest_path=old_path/"manifest.json"
    if digest(manifest_path)!=OLD_SEALS[block]:
        raise ValueError("wrong full open block seal")
    manifest=json.loads(manifest_path.read_text())
    file=old_path/(kind+"-open.csv")
    if digest(file)!=manifest["sha256"][file.name]:
        raise ValueError("old full open table digest")
    selected={idx:{} for idx in raw}
    original_order=[raw_flat(x) for x in raw_order(ns,False)]
    n=0
    for idx,flat,val in sparse_stream(file,"ancestor_flat",original_order,ns,kind):
        n+=1
        if idx in selected:
            selected[idx][flat]=val
    if n!=manifest["rows"][file.name] or selected!=raw:
        raise ValueError("raw zero selector subset differs from F3")
    return n


def torus_weights():
    # SU(2) phase s=(a,b,0,0) with rational tangent-half-angle parameter.
    rotations=[]
    cosines=[]
    for j in range(7):
        t=F(j,60)
        a,b=(1-t*t)/(1+t*t),2*t/(1+t*t)
        rotations.append((a,b,F(0),F(0)))
        cosines.append(a*a-b*b)
    weights=[]
    for j,c in enumerate(cosines):
        poly=[F(1)]
        for i,d in enumerate(cosines):
            if i==j:
                continue
            next_poly=[F(0)]*(len(poly)+1)
            for k,x in enumerate(poly):
                next_poly[k]-=d*x/(c-d)
                next_poly[k+1]+=x/(c-d)
            poly=next_poly
        weights.append(sum(poly[k]*F(comb(k,k//2),2**k)
                           for k in range(0,len(poly),2)))
    nodes=[]
    for j,(s,w) in enumerate(zip(rotations,weights)):
        if j==0:
            nodes.append((s,w))
        else:
            nodes.extend(((s,w/2),((s[0],-s[1],F(0),F(0)),w/2)))
    if len(nodes)!=13 or sum(w for _,w in nodes)!=1:
        raise ValueError("torus grid degree")
    for k in range(1,7):
        value=ZERO
        for s,w in nodes:
            z=times((s[0],s[1]),(s[0],s[1]))
            term=ONE
            for _ in range(k):
                term=times(term,z)
            value=plus(value,scale(term,w))
        if value!=ZERO:
            raise ValueError("torus nonzero mode")
    return nodes


def torus_222(old_path,rawdir):
    ns=(2,2,2)
    qs=(Q,P,V)
    rotated=[(tuple(conjugated(s,x) for x in qs),w) for s,w in torus_weights()]
    coeffs={}
    fixed={}
    for raw in raw_order(ns,False):
        idx=raw_flat(raw)
        value=ZERO
        for x,w in rotated:
            value=plus(value,scale(eval_raw(raw,x),w))
        exact=eval_raw(raw,qs) if sum(p-q for _,p,q in split_raw(raw))==0 else ZERO
        if value!=exact:
            raise ValueError("torus selector weight mismatch")
        coeffs[idx]=value
        if sum(p-q for _,p,q in split_raw(raw))==0:
            fixed[idx]=exact
    results={}
    for kind in ("H","PH"):
        full={}
        restricted={}
        for idx,flat,val in sparse_stream(old_path/(kind+"-open.csv"),"ancestor_flat",
                                          coeffs,ns,kind):
            if coeffs[idx]!=ZERO:
                add_entry(full,flat,scale(coeffs[idx],val))
        for idx,flat,val in sparse_stream(rawdir/("raw-"+kind+".csv"),"ancestor_flat",
                                          fixed,ns,kind):
            if fixed[idx]!=ZERO:
                add_entry(restricted,flat,scale(fixed[idx],val))
        if full!=restricted:
            raise ValueError("torus restricted coefficient array")
        results[kind]=len(full)
    return results


def check_map_files(root,manifest,forward,inverse):
    expected={"center-forward.csv","center-inverse.csv"}
    if set(manifest["map_rows"])!=expected or set(manifest["map_sha256"])!=expected:
        raise ValueError("map inventory")
    for name in sorted(expected):
        path=root/name
        if digest(path)!=manifest["map_sha256"][name]:
            raise ValueError("map digest")
        entries=((raw,total,c if name=="center-forward.csv" else inverse[total][raw])
                 for raw,targets in forward.items() for total,c in sorted(targets.items()))
        count=0
        with path.open(newline="") as fp:
            reader=csv.reader(fp)
            if tuple(next(reader))!=MAP_HEADER:
                raise ValueError("map header")
            for row in reader:
                expected_entry=next(entries,None)
                if expected_entry is None or len(row)!=len(MAP_HEADER):
                    raise ValueError("map length")
                raw,total,val=expected_entry
                if (tuple(map(integer,row[:-2]))!=raw+total or
                    real_component(*row[-2:])!=val):
                    raise ValueError("independent cap-two map mismatch")
                count+=1
        if next(entries,None) is not None or count!=manifest["map_rows"][name]:
            raise ValueError("map complete rows")


def verify(root,old,grid,output):
    forward,inverse,labels=map_tables()
    coefs=read_grid(grid)
    manifest=json.loads((root/"manifest.json").read_text())
    if (manifest.get("center_labels")!=[list(k) for k in labels]
        or manifest.get("coefficients")!=list(coefs)
        or any(manifest.get(k)!=v for k,v in
               (("cap",2),("shared_cap",8),("y",14),("g",285),("projected",99)))):
        raise ValueError("global center labels/geometry/grid")
    expected_global={"basis":"N41-E0-averaged-sym-forward","pairing":"bilinear",
                     "projected_labels":[list(k) for k in PBASIS],
                     "multiplicities":{str(R):n for R,n in zip(range(0,13,2),
                                              (99,204,183,99,36,8,1))},
                     "raw_ancestor_order":"a-entry,c-entry,b-entry,flat",
                     "center_order":"global lex center_flat,flat",
                     "block_order":list(BLOCKS),"regime":"physical-grid20"}
    if any(manifest.get(k)!=v for k,v in expected_global.items()) or (
            set(manifest["block_manifests"])!=set(BLOCKS)):
        raise ValueError("global manifest metadata")
    check_map_files(root,manifest,forward,inverse)
    center_index={key:i for i,key in enumerate(labels)}
    weights={}
    for raw,targets in forward.items():
        for total,c in targets.items():
            weights.setdefault(center_index[total],[]).append((raw_flat(raw),c))
    total_receipts={}
    all_raw=all_center=0
    aggregate={}
    for block in BLOCKS:
        ns=tuple(map(int,block))
        path=root/block
        manifest_path=path/"manifest.json"
        if digest(manifest_path)!=manifest["block_manifests"][block]:
            raise ValueError("block manifest digest")
        local=json.loads(manifest_path.read_text())
        if local["rim_labels"]!=list(ns):
            raise ValueError("wrong block labels")
        names={"raw-H.csv","raw-PH.csv","center-H.csv","center-PH.csv",
               "raw-row-stats.csv","center-row-stats.csv"}
        if set(local["sha256"])!=names or set(local["rows"])!=names:
            raise ValueError("block file hash/count inventory")
        for name in names:
            if digest(path/name)!=local["sha256"][name]:
                raise ValueError("block file digest")
        rawstats=read_raw_stats(path/"raw-row-stats.csv",ns)
        center_ids=[i for i,t in enumerate(labels) if t[:3]==ns]
        centerstats=read_center_stats(path/"center-row-stats.csv",center_ids)
        if (len(rawstats)!=len(centerstats) or
            len(rawstats)!=local["rows"]["raw-row-stats.csv"] or
            len(centerstats)!=local["rows"]["center-row-stats.csv"]):
            raise ValueError("block raw/center completeness")
        all_raw+=len(rawstats)
        all_center+=len(centerstats)
        receipt={"raw_rows":len(rawstats),"center_rows":len(centerstats)}
        for kind in ("H","PH"):
            raw=read_raw(path/("raw-"+kind+".csv"),rawstats,ns,kind)
            count=sum(map(len,raw.values()))
            if count!=local["rows"]["raw-"+kind+".csv"]:
                raise ValueError("raw support count")
            n=compare_center(path/("center-"+kind+".csv"),centerstats,raw,weights,ns,kind)
            if n!=local["rows"]["center-"+kind+".csv"]:
                raise ValueError("center support count")
            receipt["raw_"+kind]=count
            receipt["center_"+kind]=n
            if block in OLD_SEALS:
                receipt["old_full_"+kind]=compare_full_subset(old/block,block,kind,raw,ns)
        total_receipts[block]=receipt
        for name,count in local["rows"].items():
            aggregate[name]=aggregate.get(name,0)+count
    if all_raw!=630 or all_center!=630 or aggregate!=manifest["rows"]:
        raise ValueError("full zero weight coverage")
    torus=torus_222(old/"222",root/"222")
    result={"blocks":total_receipts,"raw_rows":all_raw,"center_rows":all_center,
            "torus_nodes":13,"torus_full_selectors":729,"torus_arrays":torus,
            "global_manifest_sha256":digest(root/"manifest.json")}
    with output.open("x") as fp:
        json.dump(result,fp,indent=2,sort_keys=True)
        fp.write("\n")
    print("all27 exact center accumulations, four full raw-zero subset matches, "
          "13-node torus control over all729 selected-block ancestors")


if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="maps":
        emit_maps(Path(sys.argv[2]),map_tables())
    elif len(sys.argv)==6 and sys.argv[1]=="verify":
        verify(*map(Path,sys.argv[2:]))
    else:
        sys.exit("usage: f6_independent.py maps NEW_DIR, or verify F6_DIR F3_DIR GRID NEW_JSON")
