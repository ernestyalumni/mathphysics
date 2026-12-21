"""Exact reduced-color product map for the total-center ancestor coefficients.

The map stage uses only E0/E1 representation arithmetic. The apply stage
can consume a separately sealed cap-one F4 reduced physical table, but
does not generate H or read the F2 oracle.
"""
import argparse
import csv
import json
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path

from common_frame_cap1 import Q0, Q1
from common_frame_recoupled import color_inverse, color_forward, multiply_labels, singlet_vector, insert, scale
from su2_rational_recoupling import channels, embedding, dual_entry
from invariant_fourier_conversion import keys
from total_color_cap1_regression import TOTAL_NAMES, PAIR_HEADER, FOURIER_HEADER, component_fields, total_inverse
from open_ancestor_cap1 import linear_fourier


MOMENTS = ("M","Z","U","V","U0","V0")
LOCAL_HEADER = ("n","r","m","s","j","c","num","den")
TARGET_NAMES = ("j1","j2","j3","R1","R2","R3")
MAP_HEADER = (tuple("l_"+name for name in TOTAL_NAMES)
              + tuple("r_"+name for name in TOTAL_NAMES)
              + TARGET_NAMES + ("num","den"))
REDUCED_MEAN_SHA = "c059f6d96f1bde44aae8c0ed7c12dbf4edc946c3d62c2854833fa84568f50489"
REDUCED_PAIRS_SHA = "175e214999a1320422979601390ce1821beba0e8f03229b3f2afb6f40ba13fd8"


def digest(path):
    result = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1024*1024),b""):
            result.update(block)
    return result.hexdigest()


def add_fraction(table,key,value):
    value += table.get(key,F(0))
    if value:
        table[key]=value
    else:
        table.pop(key,None)


@cache
def direct_local(n,r,A,m,s,B):
    result = {}
    for a,u in color_inverse((n,r,A)):
        for b,v in color_inverse((m,s,B)):
            for fused,w in multiply_labels(a,b):
                for out,z in color_forward(fused):
                    add_fraction(result,out,u*v*w*z)
    return result


@cache
def reduced_options(n,r,m,s):
    """Extract Lambda from a nonzero highest embedding column, then check all weights."""
    options = []
    for j in channels(n,m):
        for c in channels(r,s):
            if c > 2*j:
                continue
            highest = embedding(r,s,c)[0]
            A,B=min(highest)
            value = direct_local(n,r,A,m,s,B).get((j,c,0),F(0))/highest[A,B]
            if value:
                options.append((j,c,value))
    comparisons=0
    for A,B in product(range(r+1),range(s+1)):
        reconstructed={}
        for j,c,value in options:
            C=A+B-(r+s-c)//2
            if 0 <= C <= c:
                add_fraction(reconstructed,(j,c,C),
                             value*embedding(r,s,c)[C].get((A,B),F(0)))
        if reconstructed != direct_local(n,r,A,m,s,B):
            raise ValueError("reduced local color product identity failed")
        comparisons += 1
    return tuple(options),comparisons


def local_table(cap):
    rows=[]
    controls=0
    for n in range(cap+1):
        for r in range(0,2*n+1,2):
            for m in range(cap+1):
                for s in range(0,2*m+1,2):
                    options,comparisons=reduced_options(n,r,m,s)
                    controls+=comparisons
                    for j,c,value in options:
                        rows.append((n,r,m,s,j,c,value.numerator,value.denominator))
    expected=sum((n+1)**2 for n in range(cap+1))**2
    if controls != expected:
        raise ValueError("incomplete direct local input-pair verification")
    return rows,controls


@cache
def center_weights(colors,ell,R,dual=True):
    r1,r2,r3=colors
    result={}
    for (P,A3),last_embedding in embedding(ell,r3,R)[R//2].items():
        last=(dual_entry(ell,r3,R,R//2,P,A3) if dual else last_embedding)
        for (A1,A2),first_embedding in embedding(r1,r2,ell)[P].items():
            first=(dual_entry(r1,r2,ell,P,A1,A2) if dual else first_embedding)
            add_fraction(result,(A1,A2,A3),first*last)
    return tuple(sorted(result.items()))


@cache
def color_network(r,ell,s,ell_prime,R,c,dual=True):
    singlet,_=singlet_vector(*c)
    if not singlet:
        return F(0)
    result=F(0)
    for A,wa in center_weights(r,ell,R,dual):
        for B,wb in center_weights(s,ell_prime,R,dual):
            C=tuple(a+b-(d+e-f)//2 for a,b,d,e,f in zip(A,B,r,s,c))
            if any(not 0 <= index <= color for index,color in zip(C,c)):
                continue
            target=singlet.get(C,F(0))
            if not target:
                continue
            value=wa*wb*target
            for i in range(3):
                value *= embedding(r[i],s[i],c[i])[C[i]].get((A[i],B[i]),F(0))
            result += value
    return result


def product_map(left,right):
    ns,r,ell,R,A=left[:3],left[3:6],left[6],left[7],left[8]
    ms,s,ell_prime,S,B=right[:3],right[3:6],right[6],right[7],right[8]
    if R != S or A != R//2 or B != S//2:
        raise ValueError("pair map requires matching total-color center labels")
    result={}
    options=[reduced_options(ns[i],r[i],ms[i],s[i])[0] for i in range(3)]
    for (j1,c1,z1),(j2,c2,z2),(j3,c3,z3) in product(*options):
        if not abs(c1-c2) <= c3 <= c1+c2:
            continue
        value=(R+1)*z1*z2*z3*color_network(r,ell,s,ell_prime,R,(c1,c2,c3))
        add_fraction(result,(j1,j2,j3,c1,c2,c3),value)
    return result


def center_keys(cap):
    result=[]
    for ns in product(range(cap+1),repeat=3):
        for colors in product(*(range(0,2*n+1,2) for n in ns)):
            r1,r2,r3=colors
            for ell in channels(r1,r2):
                for R in channels(ell,r3):
                    result.append(ns+colors+(ell,R,R//2))
    return tuple(sorted(result))


def pair_keys(centers,cap):
    for R in range(0,6*cap+1,2):
        sector=[key for key in centers if key[-2]==R]
        yield from product(sector,repeat=2)


def build_map(cap,output):
    output.mkdir(parents=False,exist_ok=False)
    local_rows,controls=local_table(cap)
    odd_left=(1,1,0,2,2,0,2,2,1)
    odd_right=(0,0,1,0,0,2,0,2,1)
    odd_target=(1,1,1,2,2,2)
    if not product_map(odd_left,odd_right).get(odd_target):
        raise ValueError("specified nontrivial orientation-odd target vanished")
    mutation_arguments=((2,2,0),0,(2,2,0),0,0,(0,0,0))
    if color_network(*mutation_arguments)==color_network(*mutation_arguments,dual=False):
        raise ValueError("embedding instead of center value dual was undetected")
    with (output/"local-reduced.csv").open("x",newline="") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow(LOCAL_HEADER)
        writer.writerows(sorted(local_rows))
    centers=center_keys(cap)
    expected={1:(45,731),2:(630,96068)}[cap]
    if len(centers)!=expected[0]:
        raise ValueError("incorrect center dimension")
    linear_controls=0
    for key in centers:
        if key[-2]==0:
            raw={label:scale(Q1,weight) for label,weight in total_inverse(key)}
            if linear_fourier(raw)!={key[:6]:Q1}:
                raise ValueError("invariant linear center-to-Fourier identity failed")
            linear_controls+=1
    pair_count=0
    map_nonzeros=0
    nonempty_pairs=0
    with (output/"pair-to-fourier.csv").open("x",newline="") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow(MAP_HEADER)
        for left,right in pair_keys(centers,cap):
            entries=product_map(left,right)
            for target,value in sorted(entries.items()):
                writer.writerow((*left,*right,*target,value.numerator,value.denominator))
            map_nonzeros+=len(entries)
            nonempty_pairs+=bool(entries)
            pair_count+=1
            stream.flush()
    if pair_count!=expected[1]:
        raise ValueError("incorrect count of logical reduced pair columns")
    manifest={"cap":cap,"center_count":len(centers),"pair_count":pair_count,
              "nonempty_pairs":nonempty_pairs,"map_nonzeros":map_nonzeros,
              "local_nonzeros":len(local_rows),"local_pair_controls":controls,
              "linear_controls":linear_controls,
              "orientation_odd_control":True,"center_value_dual_mutation_detected":True,
              "color_network_cache":color_network.cache_info()._asdict(),
              "sha256":{name:digest(output/name) for name in
                         ("local-reduced.csv","pair-to-fourier.csv")}}
    with (output/"manifest.json").open("x") as stream:
        json.dump(manifest,stream,indent=2,sort_keys=True)
        stream.write("\n")


def parsed_fraction(numerator,denominator):
    value=F(int(numerator),int(denominator))
    if str(value.numerator)!=numerator or str(value.denominator)!=denominator:
        raise ValueError("noncanonical rational source field")
    return value


def parsed_complex(row):
    return parsed_fraction(*row[:2]),parsed_fraction(*row[2:])


def load_map(directory):
    manifest=json.loads((directory/"manifest.json").read_text())
    if manifest["cap"]!=1 or manifest["center_count"]!=45 or manifest["pair_count"]!=731:
        raise ValueError("apply stage is restricted to sealed cap-one map")
    if set(manifest["sha256"])!={"local-reduced.csv","pair-to-fourier.csv"}:
        raise ValueError("unexpected map file inventory")
    for name,expected in manifest["sha256"].items():
        if digest(directory/name)!=expected:
            raise ValueError("factorized map seal mismatch")
    allowed_centers=center_keys(1)
    expected_pairs=list(pair_keys(allowed_centers,1))
    pair_order={pair:i for i,pair in enumerate(expected_pairs)}
    allowed_targets={degrees+colors for degrees,colors in keys(2)}
    result={}
    previous=None
    count=0
    with (directory/"pair-to-fourier.csv").open(newline="") as stream:
        reader=csv.reader(stream)
        if tuple(next(reader))!=MAP_HEADER:
            raise ValueError("factorized map header mismatch")
        for row in reader:
            left,right,target=(tuple(map(int,row[:9])),tuple(map(int,row[9:18])),
                               tuple(map(int,row[18:24])))
            rank=pair_order[(left,right)]
            order=(rank,target)
            if (previous is not None and order<=previous) or target not in allowed_targets:
                raise ValueError("invalid map key or order")
            previous=order
            value=parsed_fraction(*row[24:])
            if not value:
                raise ValueError("stored zero map entry")
            result.setdefault((left,right),{})[target]=value
            count+=1
    if count!=manifest["map_nonzeros"]:
        raise ValueError("factorized map support not sealed")
    return result,expected_pairs


def apply_cap1(map_directory,reduced_directory,output):
    mean_path=reduced_directory/"reduced-mean.csv"
    pair_path=reduced_directory/"reduced-pairs.csv"
    if digest(mean_path)!=REDUCED_MEAN_SHA or digest(pair_path)!=REDUCED_PAIRS_SHA:
        raise ValueError("the sealed cap-one F4 reduced source changed")
    mapping,expected_pairs=load_map(map_directory)
    results={name:{} for name in MOMENTS}
    mean_keys=[key for key in center_keys(1) if key[-2]==0]
    with mean_path.open(newline="") as stream:
        reader=csv.reader(stream)
        if tuple(next(reader))!=TOTAL_NAMES+("re_num","re_den","im_num","im_den"):
            raise ValueError("reduced mean header mismatch")
        for key,row in zip(mean_keys,reader,strict=True):
            if tuple(map(int,row[:9]))!=key:
                raise ValueError("reduced mean key order mismatch")
            insert(results["M"],key[:6],parsed_complex(row[9:]))
    with pair_path.open(newline="") as stream:
        reader=csv.reader(stream)
        if tuple(next(reader))!=PAIR_HEADER:
            raise ValueError("reduced pair header mismatch")
        expected=((moment,left,right) for moment in MOMENTS[1:] for left,right in expected_pairs)
        for (moment,left,right),row in zip(expected,reader,strict=True):
            if row[0]!=moment or tuple(map(int,row[1:10]))!=left or tuple(map(int,row[10:19]))!=right:
                raise ValueError("reduced pair key order mismatch")
            value=parsed_complex(row[19:])
            for target,weight in mapping.get((left,right),{}).items():
                insert(results[moment],target,scale(value,weight))
    output=Path(output)
    with output.open("x",newline="") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow(FOURIER_HEADER)
        for degrees,colors in keys(2):
            key=degrees+colors
            for moment in MOMENTS:
                writer.writerow((*key,moment,*component_fields(results[moment].get(key,Q0))))


def main():
    parser=argparse.ArgumentParser(__doc__)
    sub=parser.add_subparsers(dest="stage",required=True)
    build=sub.add_parser("map")
    build.add_argument("cap",type=int,choices=(1,2))
    build.add_argument("output",type=Path)
    apply=sub.add_parser("apply")
    apply.add_argument("map_directory",type=Path)
    apply.add_argument("reduced_directory",type=Path)
    apply.add_argument("output",type=Path)
    args=parser.parse_args()
    if args.stage=="map":
        build_map(args.cap,args.output)
    else:
        apply_cap1(args.map_directory,args.reduced_directory,args.output)


if __name__=="__main__":
    main()
