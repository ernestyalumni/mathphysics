"""Canonicalize a complete independent CPU prime CSV and verify exact samples."""
import csv
import json
from pathlib import Path
import struct
import sys

from compare_center_pair_pilot import HEADER, digest, keys, label_groups, read_sample


def check_block(block,n):
    if len(block)!=n*n:
        raise ValueError("incomplete symmetry group")
    if any(block[i*n+j]!=block[j*n+i] for i in range(n) for j in range(i+1,n)):
        raise ValueError("pair symmetry mismatch")


def canonicalize(csv_path,prime,sample_dir,output):
    labels,groups=label_groups()
    sample=read_sample(sample_dir,prime,labels)
    output.mkdir(exist_ok=False)
    binary=output/"raw.bin"
    count=0
    matched=0
    symmetry=[]
    previous=None
    with csv_path.open(newline="") as cf,binary.open("xb") as bf:
        reader=csv.reader(cf)
        if tuple(next(reader))!=HEADER:
            raise ValueError("CPU residue header")
        for key in keys(groups):
            row=next(reader,None)
            if row is None or len(row)!=6:
                raise ValueError("CPU residue row missing")
            actual=(row[0],*map(int,row[1:4]))
            vals=tuple(map(int,row[4:]))
            if (actual!=key or tuple(map(str,(*actual[1:],*vals)))!=tuple(row[1:])
                    or any(not 0<=v<prime for v in vals) or vals[1]!=0):
                raise ValueError("noncanonical CPU key/residue")
            if key in sample:
                if sample[key]!=vals:
                    raise ValueError("exact independently sampled residue differs")
                matched+=1
            moment,R,left,right=key
            if moment!="M":
                group=(moment,R)
                if group!=previous:
                    if previous is not None:
                        check_block(symmetry,len(groups[previous[1]//2]))
                    symmetry=[]
                    previous=group
                symmetry.append(vals[0])
            bf.write(struct.pack("<II",*vals))
            count+=1
        if next(reader,None) is not None:
            raise ValueError("extra CPU residue entries")
        if previous is not None:
            check_block(symmetry,len(groups[previous[1]//2]))
    if count!=480439 or matched!=344 or binary.stat().st_size!=8*count:
        raise ValueError("CPU pilot sample or logical extent")
    receipt={"prime":prime,"logical_slots":count,"exact_sample_slots":matched,
             "symmetry_groups":35,"imaginary_zero":True,
             "cpu_csv_sha256":digest(csv_path),"raw_sha256":digest(binary),
             "mean_sample_sha256":digest(sample_dir/"reduced-mean.csv"),
             "pair_sample_sha256":digest(sample_dir/"sample-pairs.csv")}
    with (output/"receipt.json").open("x") as fp:
        json.dump(receipt,fp,indent=2,sort_keys=True)
        fp.write("\n")
    print("all480439 slots, symmetry/zero and 344 exact sample residues checked")


if __name__=="__main__":
    if len(sys.argv)!=5:
        sys.exit("usage: canonicalize_cpu_residues.py COMPLETE_CSV PRIME SAMPLE_DIR NEW_DIR")
    canonicalize(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]),Path(sys.argv[4]))
