"""Exact host CRT budget for cap-two center-pair and invariant Fourier outputs.

Reads sealed coefficient arrays and pure algebra map only, never any
computed physical pair moments or Fourier coefficient values.
"""
import argparse
import csv
import json
import math
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from pathlib import Path

from common_frame_recoupled import color_inverse, singlet_vector
from su2_rational_recoupling import basis_norm
from invariant_fourier_conversion import keys
from reduced_product_map import center_keys, MAP_HEADER


CENTER_MANIFEST = "c4edd5f2268f5440b949300bf4e30dc10720c27903fc6770344327acec157e29"
GRAM_MANIFEST = "eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4"
MOMENTS = ("M","Z","U","V","U0","V0")
TENSOR_HEADER = ("center_flat","flat","re_num","re_den","im_num","im_den")
MAP_VALUE_HEADER = ("row","col","re_num","re_den","im_num","im_den")
ROW_STATS = ("center_flat","H_nonzeros","PH_nonzeros")
Y,G,P = 14,285,99
SUPREMUM = 245  # Reviewed physical grid20 raw polynomial bound through cap five.


def digest(path):
    out=sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1024*1024),b""):
            out.update(block)
    return out.hexdigest()


def unique_object(pairs):
    result={}
    for key,value in pairs:
        if key in result:
            raise ValueError("duplicate key in manifest")
        result[key]=value
    return result


def verified_manifest(directory,expected):
    path=directory/"manifest.json"
    if digest(path)!=expected:
        raise ValueError("manifest seal mismatch")
    return json.loads(path.read_text(),object_pairs_hook=unique_object)


def csv_rows(path,header):
    with path.open(newline="") as stream:
        reader=csv.reader(stream)
        if tuple(next(reader))!=header:
            raise ValueError(f"CSV header mismatch: {path.name}")
        for row in reader:
            if len(row)!=len(header):
                raise ValueError(f"CSV entry size mismatch: {path.name}")
            yield row


def int_field(value):
    n=int(value)
    if str(n)!=value:
        raise ValueError("noncanonical integer")
    return n


def fraction_fields(num,den):
    n,d=int_field(num),int_field(den)
    if d<=0 or math.gcd(n,d)!=1:
        raise ValueError("noncanonical rational")
    return F(n,d)


def complex_fields(row):
    return fraction_fields(*row[:2]),fraction_fields(*row[2:])


def norm_value(value):
    return abs(value[0])+abs(value[1])


def denom_value(value):
    return math.lcm(value[0].denominator,value[1].denominator)


def center_row_counts(directory,receipt,allowed_ids):
    result={}
    for row in csv_rows(directory/"center-row-stats.csv",ROW_STATS):
        index,h,ph=map(int_field,row)
        if index not in allowed_ids or index in result or min(h,ph)<0:
            raise ValueError("unexpected center stats row")
        result[index]=(h,ph)
    if list(result)!=sorted(allowed_ids) or len(result)!=receipt["rows"]["center-row-stats.csv"]:
        raise ValueError("incomplete ordered center stats")
    return result


def tensor_stats(path,tensor,expected_counts):
    denominator=1
    largest=F(0)
    row_index=None
    row_sum=F(0)
    counts=defaultdict(int)
    previous=None
    extent=Y**3*G if tensor==0 else P*G
    for row in csv_rows(path,TENSOR_HEADER):
        center,flat=map(int_field,row[:2])
        key=center,flat
        if center not in expected_counts or not 0<=flat<extent or (previous is not None and key<=previous):
            raise ValueError("out-of-range or noncanonical center tensor key")
        previous=key
        if center!=row_index:
            largest=max(largest,row_sum)
            row_index=center
            row_sum=F(0)
        value=complex_fields(row[2:])
        if value==(0,0):
            raise ValueError("stored exact zero center coefficient")
        denominator=math.lcm(denominator,denom_value(value))
        row_sum+=norm_value(value)
        counts[center]+=1
    largest=max(largest,row_sum)
    for index,expected in expected_counts.items():
        if counts[index]!=expected[tensor]:
            raise ValueError("center tensor support disagrees with row stats")
    return denominator,largest,sum(counts.values())


def center_inventory(directory,manifest):
    centers=list(center_keys(2))
    if manifest["center_labels"]!=list(map(list,centers)) or (
            manifest["cap"],manifest["shared_cap"],manifest["y"],
            manifest["g"],manifest["projected"])!=(2,8,Y,G,P):
        raise ValueError("unexpected F6 center basis")
    denominator=[1,1]
    largest=[F(0),F(0)]
    totals=[0,0]
    covered=set()
    order=["".join(map(str,(a,b,c))) for a in range(3)
           for c in range(3) for b in range(3)]
    if manifest["block_order"]!=order:
        raise ValueError("unexpected sealed block order")
    for block in order:
        path=directory/block
        receipt=verified_manifest(path,manifest["block_manifests"][block])
        labels=tuple(map(int,block))
        if receipt["rim_labels"]!=list(labels):
            raise ValueError("unexpected fixed center spin labels")
        files=("center-H.csv","center-PH.csv","center-row-stats.csv")
        for name in files:
            if digest(path/name)!=receipt["sha256"][name]:
                raise ValueError("center block file seal changed")
        allowed={i for i,key in enumerate(centers) if key[:3]==labels}
        if covered&allowed:
            raise ValueError("overlapping fixed center label blocks")
        covered|=allowed
        counts=center_row_counts(path,receipt,allowed)
        for i,name in enumerate(files[:2]):
            d,norm,c=tensor_stats(path/name,i,counts)
            denominator[i]=math.lcm(denominator[i],d)
            largest[i]=max(largest[i],norm)
            totals[i]+=c
            if c!=receipt["rows"][name]:
                raise ValueError("center block support count mismatch")
    if len(covered)!=630 or covered!=set(range(630)):
        raise ValueError("incomplete center block basis coverage")
    for i,name in enumerate(("center-H.csv","center-PH.csv")):
        if totals[i]!=manifest["rows"][name]:
            raise ValueError("global center coefficient support mismatch")
    return denominator,largest,totals


def gram_stats(path,shape,expected_count,mean):
    denominator=1
    column_norms=defaultdict(F)
    max_entry=F(0)
    previous=None
    count=0
    for row in csv_rows(path,MAP_VALUE_HEADER):
        i,j=map(int_field,row[:2])
        key=i,j
        if not (0<=i<shape[0] and 0<=j<shape[1]) or (previous is not None and key<=previous):
            raise ValueError("invalid global Gram or mean key")
        previous=key
        value=complex_fields(row[2:])
        if value==(0,0) or value[1]:
            raise ValueError("zero or nonreal Gram or mean coefficient")
        denominator=math.lcm(denominator,denom_value(value))
        norm=norm_value(value)
        column_norms[j]+=norm
        max_entry=max(max_entry,norm)
        count+=1
    if count!=expected_count:
        raise ValueError("global Gram/mean support mismatch")
    # Means are stored as columns and transposed to resident row maps.
    return denominator,max_entry if mean else max(column_norms.values(),default=F(0))


def gram_inventory(directory,manifest):
    names=("Wy","G","W0","my","mg")
    shapes=((Y,Y),(G,G),(P,P),(Y,1),(G,1))
    denominator,norm={},{}
    for name,shape in zip(names,shapes):
        path=directory/(name+".csv")
        if digest(path)!=manifest["sha256"][path.name]:
            raise ValueError("Gram or mean input seal changed")
        denominator[name],norm[name]=gram_stats(path,shape,
            manifest["nonzero_rows"][path.name],name in ("my","mg"))
    return denominator,norm


def sparse_map_inventory(directory,manifest):
    if (manifest["cap"],manifest["center_count"],manifest["pair_count"],
            manifest["local_pair_controls"],manifest["linear_controls"])!=(2,630,96068,196,99):
        raise ValueError("incorrect cap-two product map manifest")
    for name,expected in manifest["sha256"].items():
        if name not in ("local-reduced.csv","pair-to-fourier.csv") or digest(directory/name)!=expected:
            raise ValueError("pure sparse map file seal changed")
    if set(manifest["sha256"])!={"local-reduced.csv","pair-to-fourier.csv"}:
        raise ValueError("incomplete pure map seal inventory")
    centers=set(center_keys(2))
    targets={degrees+colors for degrees,colors in keys(4)}
    denominator=1
    previous=None
    count=0
    nonempty_pairs=0
    previous_pair=None
    for row in csv_rows(directory/"pair-to-fourier.csv",MAP_HEADER):
        left,right,target=(tuple(map(int_field,row[:9])),
                           tuple(map(int_field,row[9:18])),
                           tuple(map(int_field,row[18:24])))
        pair=(left[-2],left,right)
        order=pair+(target,)
        if (left not in centers or right not in centers or left[-2]!=right[-2] or
                target not in targets or (previous is not None and order<=previous)):
            raise ValueError("invalid or unordered sparse product map key")
        previous=order
        if pair!=previous_pair:
            nonempty_pairs+=1
            previous_pair=pair
        value=fraction_fields(*row[24:])
        if not value:
            raise ValueError("stored zero product map entry")
        denominator=math.lcm(denominator,value.denominator)
        count+=1
    if count!=manifest["map_nonzeros"] or nonempty_pairs!=manifest["nonempty_pairs"]:
        raise ValueError("sealed sparse map support count mismatch")
    return denominator,count


@cache
def local_haar_norm(j,R):
    norm=F(0)
    for (n,i,k),weight in color_inverse((j,R,0)):
        if n!=j:
            raise ValueError("unexpected spin in local color expansion")
        norm+=weight**2*basis_norm(j,k)/(basis_norm(j,i)*(j+1))
    if norm<=0:
        raise ValueError("nonpositive local Haar norm")
    return norm


def invariant_haar_norm(degrees,colors):
    I,_=singlet_vector(*colors)
    norm=F(0)
    for A,value in I.items():
        norm+=value**2*math.prod(basis_norm(R,a) for R,a in zip(colors,A))
    if norm<=0:
        raise ValueError("nonpositive invariant singlet norm")
    return math.prod(local_haar_norm(j,R) for j,R in zip(degrees,colors))/norm


def min_invariant_norm():
    best,best_key=None,None
    count=0
    for degrees,colors in keys(4):
        norm=invariant_haar_norm(degrees,colors)
        if best is None or norm<best:
            best,best_key=norm,degrees+colors
        count+=1
    if count!=1359:
        raise ValueError("unexpected target invariant dimension")
    return best,best_key,count


def ceil_sqrt_rational(x):
    if x<0:
        raise ValueError("negative squared bound")
    n,d=x.numerator,x.denominator
    k=math.isqrt(n//d)
    return k if k*k*d>=n else k+1


def prime(p):
    return p>=3 and p%2==1 and all(p%d for d in range(3,math.isqrt(p)+1,2))


def prime_inventory(exclude,bound):
    values=[]
    product=1
    p=2147483647
    while not values or product<=2*bound:
        if p<=2**30:
            raise ValueError("insufficient admissible primes")
        if math.gcd(exclude,p)==1 and prime(p):
            values.append(p)
            product*=p
        p-=2
    return {"primes":values,"prime_product":str(product),
            "strict_margin":str(product-2*bound)}


def main(center_directory,gram_directory,map_directory,map_sha,output):
    center=verified_manifest(center_directory,CENTER_MANIFEST)
    gram=verified_manifest(gram_directory,GRAM_MANIFEST)
    map_manifest=verified_manifest(map_directory,map_sha)
    if center["coefficients"]!=gram["coefficients"] or center["projected_labels"]!=gram["projected_labels"]:
        raise ValueError("center and physical Gram basis or coefficient grid changed")
    tensor_den,tensor_norm,tensor_totals=center_inventory(center_directory,center)
    gd,gn=gram_inventory(gram_directory,gram)
    ds,map_count=sparse_map_inventory(map_directory,map_manifest)
    dh,dph=tensor_den
    dw,dg,d0,dm,df=(gd[name] for name in ("Wy","G","W0","my","mg"))
    h,ph=tensor_norm
    w,g,w0,my,mg=(gn[name] for name in ("Wy","G","W0","my","mg"))
    scalar_clear=[dh*dm**3*df,(dh*dm**3)**2*dg,
                  (dh*df)**2*dw**3,dh**2*dw**3*dg,
                  (dph*df)**2*d0,dph**2*d0*dg]
    raw_bounds=[h*my**3*mg,(h*my**3)**2*g,
                (h*mg)**2*w**3,h**2*w**3*g,
                (ph*mg)**2*w0,ph**2*w0*g]
    pair_clearing=math.lcm(*scalar_clear[1:])
    reduced_clearing=math.lcm(*scalar_clear)
    fourier_clearing=math.lcm(scalar_clear[0],pair_clearing*ds)
    norm_min,norm_key,norm_count=min_invariant_norm()
    fourier_bound=ceil_sqrt_rational(F((fourier_clearing*SUPREMUM)**2)/norm_min)
    reduced_bound=math.ceil(reduced_clearing*max(raw_bounds))
    exclude=math.lcm(dh,dph,*gd.values(),ds,reduced_clearing,fourier_clearing)
    receipt={"version":"F7c-cap2-center-crt-budget",
             "center_manifest_sha256":CENTER_MANIFEST,
             "gram_manifest_sha256":GRAM_MANIFEST,
             "map_manifest_sha256":map_sha,
             "center_H_entries":tensor_totals[0],"center_PH_entries":tensor_totals[1],
             "sparse_map_entries":map_count,
             "center_denominators":{"H":str(dh),"PH":str(dph)},
             "gram_denominators":{name:str(v) for name,v in gd.items()},
             "map_denominator_lcm":str(ds),
             "center_max_row_norms":{"H":str(h),"PH":str(ph)},
             "gram_component_bounds":{name:str(v) for name,v in gn.items()},
             "reduced_scalar_clearings":{name:str(v) for name,v in zip(MOMENTS,scalar_clear)},
             "reduced_raw_component_bounds":{name:str(v) for name,v in zip(MOMENTS,raw_bounds)},
             "reduced_clearing":str(reduced_clearing),
             "quadratic_pair_clearing":str(pair_clearing),
             "fourier_clearing":str(fourier_clearing),
             "min_invariant_haar_norm_squared":str(norm_min),
             "min_invariant_key":list(norm_key),"norm_count":norm_count,
             "physical_raw_polynomial_supremum":SUPREMUM,
             "fourier_scaled_bound":str(fourier_bound),
             "reduced_scaled_bound":str(reduced_bound),
             "prime_exclusion_lcm":str(exclude),
             "fourier_inventory":prime_inventory(exclude,fourier_bound),
             "reduced_inventory":prime_inventory(exclude,reduced_bound),
             "combined_inventory":prime_inventory(exclude,max(fourier_bound,reduced_bound))}
    with Path(output).open("x") as stream:
        json.dump(receipt,stream,indent=2,sort_keys=True)
        stream.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("center_directory",type=Path)
    parser.add_argument("gram_directory",type=Path)
    parser.add_argument("map_directory",type=Path)
    parser.add_argument("map_manifest_sha256")
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    main(args.center_directory,args.gram_directory,args.map_directory,
         args.map_manifest_sha256,args.output)
