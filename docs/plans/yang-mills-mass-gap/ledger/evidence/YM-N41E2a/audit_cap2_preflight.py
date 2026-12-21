"""Independent cap-two array arithmetic preflight, no moment or GPU evaluation."""
import csv
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import ceil, gcd, isqrt, lcm, prod
from pathlib import Path
import sys


MANIFEST_HASH = "eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4"
GRID_HASH = "e6945ff9884915f324c0b9ad0ad3be97510bf51c1d02398c28462f9a74672897"
Y,G,P = 14,285,99
SHAPES = {"H":(Y**3*G,), "PH":(P*G,), "Wy":(Y,Y), "G":(G,G),
          "W0":(P,P), "my":(Y,1), "mg":(G,1)}
COUNTS = dict(zip(SHAPES,(43038,1905,56,7809,1313,6,45)))
MEANS = {"my","mg"}
GRAMS = {"Wy","G","W0"}
MOMENTS = ("M","Z","U","V","U0","V0")


def digest(file):
    result=sha256()
    with file.open("rb") as fp:
        while block:=fp.read(65536):
            result.update(block)
    return result.hexdigest()


def pairs_to_unique_dict(items):
    result={}
    for key,value in items:
        if key in result:
            raise ValueError("duplicate JSON key")
        result[key]=value
    return result


def canonical_fraction(text):
    val=F(text)
    if str(val)!=text:
        raise ValueError("noncanonical rational")
    return val


def integer(text):
    val=int(text)
    if str(val)!=text:
        raise ValueError("noncanonical integer")
    return val


def read_grid(path):
    if digest(path)!=GRID_HASH:
        raise ValueError("unexpected frozen higher-grid table")
    values={}
    scale=10**20
    with path.open(newline="") as fp:
        reader=csv.reader(fp)
        if next(reader)!=["n","digits","direct_lo","direct_hi",
                          "factored_lo","factored_hi","rounded"]:
            raise ValueError("unexpected higher-grid schema")
        for row in reader:
            n,digits=map(integer,row[:2])
            if digits!=20 or n>16:
                continue
            if n in values or n<0:
                raise ValueError("duplicate or invalid grid degree")
            a,b,c,d,e=map(canonical_fraction,row[2:])
            if not 0<=e<=min(a,c)<=max(a,c)<=min(b,d)<=max(b,d)<=e+F(2,scale):
                raise ValueError("directed intervals do not overlap in charge band")
            if b-a>=F(1,scale) or d-c>=F(1,scale) or scale%e.denominator:
                raise ValueError("grid width or denominator")
            if any(F((x*scale)//1,scale)!=e for x in (a,c)):
                raise ValueError("wrong lower-floor coefficient")
            values[n]=e
    if set(values)!=set(range(17)) or values[0]!=1:
        raise ValueError("incomplete coefficient grid")
    return [str(values[n]) for n in range(17)]


def load_manifest(bundle,grid):
    path=bundle/"manifest.json"
    if digest(path)!=MANIFEST_HASH:
        raise ValueError("wrong sealed cap-two manifest")
    manifest=json.loads(path.read_text(),object_pairs_hook=pairs_to_unique_dict)
    labels=[list(js+rs) for js in product(range(3),repeat=3)
            for rs in product(*(range(0,2*j+1,2) for j in js))
            if abs(rs[0]-rs[1])<=rs[2]<=rs[0]+rs[1]]
    coords=[[str(F(x,5)) for x in q]
            for q in ((1,2,2,4),(2,1,-4,2),(2,-4,2,1))]
    expected={"basis":"N41-E0-averaged-sym-forward","pairing":"bilinear",
              "cap":2,"shared_cap":8,"y":Y,"g":G,"projected":P,
              "projected_labels":labels,"fixture":"rational","subset":"12-13-23",
              "regime":"physical-grid20","input_key":coords,"coefficients":grid}
    if any(manifest[k]!=v for k,v in expected.items()) or len(labels)!=P:
        raise ValueError("wrong physical fixture metadata")
    filenames={name+".csv" for name in SHAPES}
    if set(manifest["sha256"])!=filenames or manifest["nonzero_rows"]!={
            name+".csv":count for name,count in COUNTS.items()}:
        raise ValueError("wrong array hash/count inventory")
    return manifest


def read_component(ntext,dtext):
    n,d=integer(ntext),integer(dtext)
    if d<=0 or gcd(n,d)!=1:
        raise ValueError("noncanonical component")
    return F(n,d)


def audit_array(bundle,name,manifest):
    path=bundle/(name+".csv")
    if digest(path)!=manifest["sha256"][path.name]:
        raise ValueError(f"file hash {name}")
    shape=SHAPES[name]
    index_fields=["flat"] if len(shape)==1 else ["row","col"]
    previous=None
    denoms=1
    count=0
    col_sums={}
    matrix={}
    size=F(0)
    with path.open(newline="") as fp:
        reader=csv.reader(fp)
        header=index_fields+["re_num","re_den","im_num","im_den"]
        if next(reader)!=header:
            raise ValueError("wrong array schema")
        for row in reader:
            if len(row)!=len(header):
                raise ValueError("invalid row width")
            key=tuple(map(integer,row[:-4]))
            if any(not 0<=i<limit for i,limit in zip(key,shape)) or (
                        previous is not None and key<=previous):
                raise ValueError("noncanonical array key")
            previous=key
            re,im=read_component(*row[-4:-2]),read_component(*row[-2:])
            norm=abs(re)+abs(im)
            if norm==0 or len(shape)==2 and im:
                raise ValueError("zero entry or nonreal map")
            denoms=lcm(denoms,re.denominator,im.denominator)
            count+=1
            if name in GRAMS:
                matrix[key]=re
                col=key[1]
                col_sums[col]=col_sums.get(col,F(0))+norm
            elif name in MEANS:
                # Original y-by-1 and g-by-1 mean vectors are transposed once.
                # The maximum component magnitude is the norm of the row map.
                size=max(size,norm)
            else:
                size+=norm
    if count!=COUNTS[name]:
        raise ValueError(f"wrong nonzero count: {name}")
    if name in GRAMS:
        if any(matrix.get((k[1],k[0]))!=r for k,r in matrix.items()):
            raise ValueError("Gram symmetry")
        size=max(col_sums.values(),default=F(0))
    return denoms,size


def scalar_products(values):
    h,ph,w,g,w0,my,mg=(values[name] for name in SHAPES)
    factors=(h*my**3*mg, h*h*my**6*g, h*h*mg*mg*w**3,
             h*h*w**3*g, ph*ph*mg*mg*w0, ph*ph*w0*g)
    return dict(zip(MOMENTS,factors))


def sieve(limit):
    # Small prime divisor inventory, independently generated.
    flags=bytearray(b"\x01")*(limit+1)
    flags[0:2]=b"\x00\x00"
    for d in range(2,isqrt(limit)+1):
        if flags[d]:
            flags[d*d:limit+1:d]=b"\x00"*((limit-d*d)//d+1)
    return tuple(i for i,f in enumerate(flags) if f)


def inventory(L,D,B):
    divisors=sieve(isqrt(2**31-1))
    primes=[]
    product_so_far=1
    for n in range(2**31-1,2**30,-2):
        if gcd(n,L)!=1 or gcd(n,D)!=1:
            continue
        if any(n%d==0 for d in divisors if d*d<=n):
            continue
        primes.append(n)
        product_so_far*=n
        if product_so_far>2*B:
            return primes,product_so_far
    raise ValueError("prime budget exhausted")


def main(bundle,grid,output):
    manifest=load_manifest(bundle,read_grid(grid))
    computed={name:audit_array(bundle,name,manifest) for name in SHAPES}
    ds={name:pair[0] for name,pair in computed.items()}
    norms={name:pair[1] for name,pair in computed.items()}
    L=lcm(*ds.values())
    scalar_ds=scalar_products(ds)
    D=lcm(*scalar_ds.values())
    component=scalar_products(norms)
    B=ceil(D*max(component.values()))
    primes,prime_product=inventory(L,D,B)
    if prod(primes)!=prime_product or not prime_product>2*B:
        raise ArithmeticError("CRT strict product")
    # The verified resident implementation stores complex u32 pairs (8 bytes)
    # in two input and two work buffers, saved means and one fixed-size partial.
    # Each CSR map uses int64 row offsets, int32 columns, and complex u32 pairs.
    h,ph=SHAPES["H"][0],SHAPES["PH"][0]
    scalar_slots=h+ph+2*max(h,ph)+max(Y**3,G,P)+(max(h,ph)+4095)//4096
    targets={"Wy":Y,"G":G,"W0":P,"my":1,"mg":1}
    bytes_total=8*scalar_slots+sum(8*(rows+1)+12*COUNTS[name]
                                  for name,rows in targets.items())
    if bytes_total>20_119_652 or bytes_total>512*2**20:
        raise ValueError("explicit device allocation exceeds bounds")
    as_strings=lambda obj:{name:str(val) for name,val in obj.items()}
    receipt={"version":"E2d-cap2-physical-grid20","manifest_sha256":MANIFEST_HASH,
             "coefficient_reference_sha256":GRID_HASH,
             "source_hashes":manifest["sha256"],"support_counts":manifest["nonzero_rows"],
             "input_denominators":as_strings(ds),"input_denominator_lcm":str(L),
             "scalar_clearings":as_strings(scalar_ds),"scalar_lcm_clearing":str(D),
             "raw_component_bounds":as_strings(component),"scaled_component_bound":str(B),
             "primes":primes,"prime_product":str(prime_product),
             "strict_crt_margin":str(prime_product-2*B),"explicit_device_bytes":bytes_total}
    with output.open("x") as fp:
        json.dump(receipt,fp,indent=2,sort_keys=True)
        fp.write("\n")
    print(f"{sum(COUNTS.values())} exact nonzero entries, {len(primes)} primes, "
          f"input {L.bit_length()} clearing {D.bit_length()} bound {B.bit_length()} bits, "
          f"{bytes_total} explicit device bytes")


if __name__=="__main__":
    if len(sys.argv)!=4:
        sys.exit("usage: audit_cap2_preflight.py BUNDLE HIGHER_GRID OUTPUT_JSON")
    main(*map(Path,sys.argv[1:]))

