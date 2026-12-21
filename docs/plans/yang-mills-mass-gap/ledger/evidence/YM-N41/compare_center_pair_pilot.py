"""Independent metadata adapter: sparse CPU CSV versus F8 raw little-endian pilot."""
import csv
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import struct
import sys

from f4_independent_total_color import MEAN_HEADER, PAIR_HEADER, MOMENTS


HEADER=("moment","R","left_center_flat","right_center_flat","re","im")


def digest(path):
    d=sha256()
    with path.open("rb") as fp:
        while block:=fp.read(65536):
            d.update(block)
    return d.hexdigest()


def label_groups():
    labels=tuple(sorted(ns+rs+(ell,R,R//2)
                 for ns in product(range(3),repeat=3)
                 for rs in product(*(range(0,2*n+1,2) for n in ns))
                 for ell in range(abs(rs[0]-rs[1]),rs[0]+rs[1]+1,2)
                 for R in range(abs(ell-rs[2]),ell+rs[2]+1,2)))
    if len(labels)!=630:
        raise ValueError("center representation extent")
    groups=tuple(tuple(i for i,key in enumerate(labels) if key[-2]==R)
                 for R in range(0,13,2))
    if tuple(map(len,groups))!=(99,204,183,99,36,8,1):
        raise ValueError("center multiplicity extent")
    return labels,groups


def keys(groups):
    for left in groups[0]:
        yield "M",0,left,-1
    for moment in MOMENTS[1:]:
        for r,group in enumerate(groups):
            for left in group:
                for right in group:
                    yield moment,2*r,left,right


def fraction(n,d):
    value=F(int(n),int(d))
    if n!=str(value.numerator) or d!=str(value.denominator):
        raise ValueError("noncanonical rational")
    return value


def reduced(z,p):
    return z.numerator*pow(z.denominator,-1,p)%p


def read_sample(directory,p,labels):
    index={key:i for i,key in enumerate(labels)}
    sample={}
    with (directory/"reduced-mean.csv").open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=MEAN_HEADER:
            raise ValueError("mean sample header")
        for row in reader:
            total=tuple(map(int,row[:-4]))
            key=("M",0,index[total],-1)
            if total[-2]!=0 or key in sample:
                raise ValueError("mean sample key")
            sample[key]=(reduced(fraction(*row[-4:-2]),p),reduced(fraction(*row[-2:]),p))
    if len(sample)!=99:
        raise ValueError("mean sample count")
    diagonal=offdiagonal=0
    with (directory/"sample-pairs.csv").open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=PAIR_HEADER:
            raise ValueError("pair sample header")
        for row in reader:
            moment=row[0]
            l,r=tuple(map(int,row[1:10])),tuple(map(int,row[10:19]))
            if moment not in MOMENTS[1:] or l[-2]!=r[-2] or index[l]>index[r]:
                raise ValueError("pair sample key")
            val=(reduced(fraction(*row[-4:-2]),p),reduced(fraction(*row[-2:]),p))
            key=(moment,l[-2],index[l],index[r])
            if key in sample:
                raise ValueError("duplicate pair sample")
            sample[key]=val
            if l==r:
                diagonal+=1
            else:
                offdiagonal+=1
                sample[moment,l[-2],index[r],index[l]]=val
    if diagonal!=65 or offdiagonal!=90 or len(sample)!=344:
        raise ValueError("logical sampled residue extent")
    return sample


def main(cpu,primary,expected_sha,p,sample_dir,output):
    if digest(primary)!=expected_sha or primary.stat().st_size!=480439*8:
        raise ValueError("primary binary seal or length")
    labels,groups=label_groups()
    sample=read_sample(sample_dir,p,labels)
    checked=0
    samples=0
    with cpu.open(newline="") as cf,primary.open("rb") as bf:
        reader=csv.reader(cf)
        if tuple(next(reader))!=HEADER:
            raise ValueError("independent CSV header")
        for key in keys(groups):
            row=next(reader,None)
            if row is None or len(row)!=6:
                raise ValueError("incomplete independent pilot coverage")
            actual_key=(row[0],*map(int,row[1:4]))
            crc=tuple(map(int,row[4:]))
            if key!=actual_key or tuple(map(str,(*actual_key[1:],*crc)))!=tuple(row[1:]):
                raise ValueError("canonical independent row key/residue")
            data=bf.read(8)
            if len(data)!=8:
                raise ValueError("short primary residue array")
            primary_value=struct.unpack("<II",data)
            if any(not 0<=v<p for v in (*crc,*primary_value)) or primary_value!=crc:
                raise ValueError(f"pilot mismatch at slot {checked}")
            if key in sample:
                if crc!=sample[key]:
                    raise ValueError("independent exact rational sample residue mismatch")
                samples+=1
            checked+=1
        if next(reader,None) is not None or bf.read(1):
            raise ValueError("extra residue slots")
    if checked!=480439 or samples!=344:
        raise ValueError("incomplete pilot/sample comparison")
    receipt={"prime":p,"logical_slots":checked,"exact_sample_slots":samples,
             "primary_bin_sha256":expected_sha,"independent_csv_sha256":digest(cpu),
             "exact_mean_sha256":digest(sample_dir/"reduced-mean.csv"),
             "exact_sample_pair_sha256":digest(sample_dir/"sample-pairs.csv")}
    with output.open("x") as fp:
        json.dump(receipt,fp,indent=2,sort_keys=True)
        fp.write("\n")
    print("all480439 ordered raw residue slots and 344 independently exact sample slots match")


if __name__=="__main__":
    if len(sys.argv)!=7:
        sys.exit("usage: compare_center_pair_pilot.py CPU_CSV PRIMARY_BIN PRIMARY_SHA PRIME SAMPLE_DIR NEW_JSON")
    main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],int(sys.argv[4]),
         Path(sys.argv[5]),Path(sys.argv[6]))
