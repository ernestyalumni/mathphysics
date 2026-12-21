"""Bounded independent reduced CRT and exact F7b map application for combined54 CPU replay."""
import csv
from fractions import Fraction as F
from math import ceil, gcd, prod
import json
import mmap
from pathlib import Path
import struct
import sys

from compare_center_pair_pilot import digest, label_groups, keys
from f4_independent_total_color import MEAN_HEADER, PAIR_HEADER, FOURIER_HEADER, MOMENTS
from f9_full_cpu_replay import (
    combined_inventory, verify_campaign, prime_directory, COMBINED_SHA, MAP_SHA,
    BIN_SHA, MEAN_SAMPLE_SHA, PAIR_SAMPLE_SHA, NUM_SLOTS, NBYTES,
)
from itertools import product


MAP_MANIFEST_SHA="0b275209cb82dc3c7a5e80b6a2ae6075072baf6871de6253db22ffbc74cb5429"
MAP_HEADER=("l_n1","l_n2","l_n3","l_r1","l_r2","l_r3","l_ell","l_R","l_A",
            "r_n1","r_n2","r_n3","r_r1","r_r2","r_r3","r_ell","r_R","r_A",
            "j1","j2","j3","R1","R2","R3","num","den")
NORM_HEADER=("j1","j2","j3","R1","R2","R3","num","den")


def write_json(path,data):
    with path.open("x") as fp:
        json.dump(data,fp,indent=2,sort_keys=True)
        fp.write("\n")


def integer(s):
    n=int(s)
    if str(n)!=s:
        raise ValueError("noncanonical integer")
    return n


def fraction(n,d):
    n,d=integer(n),integer(d)
    if d<=0 or gcd(n,d)!=1:
        raise ValueError("noncanonical fraction")
    return F(n,d)


def pair_slots(groups):
    slot={}
    offset=0
    for group in groups:
        for l,left in enumerate(group):
            for r,right in enumerate(group):
                slot[left,right]=offset+l*len(group)+r
        offset+=len(group)**2
    if offset!=96068:
        raise ValueError("pair slot extent")
    return slot


def verified_files(root,primes):
    verify_campaign(root,primes)
    for batch in range(6):
        path=root/f"batch-{batch:02d}.json"
        m=json.loads(path.read_text())
        expected=[i for i in range(9*batch,9*(batch+1)) if i>0]
        if (m["batch"]!=batch or m["indices"]!=expected
            or m["combined_preflight_sha256"]!=COMBINED_SHA
            or set(m["prime_manifests"])!={str(i) for i in expected}):
            raise ValueError("batch manifest extent")
        for i in expected:
            if digest(prime_directory(root,i,primes[i])/"manifest.json")!=m["prime_manifests"][str(i)]:
                raise ValueError("batch prime manifest seal")
    files=[]
    manifest_hashes=[]
    raw_hashes=[]
    for i,p in enumerate(primes):
        directory=prime_directory(root,i,p)
        manifest_path=directory/"manifest.json"
        mf=json.loads(manifest_path.read_text())
        if (mf["index"]!=i or mf["prime"]!=p or mf["combined_preflight_sha256"]!=COMBINED_SHA
            or mf["binary_sha256"]!=BIN_SHA or mf["status"]!=0 or mf["bytes"]!=NBYTES):
            raise ValueError("prime manifest metadata")
        receipt_path=directory/"canonical"/"receipt.json"
        if digest(receipt_path)!=mf["canonical_receipt_sha256"]:
            raise ValueError("canonical receipt seal")
        receipt=json.loads(receipt_path.read_text())
        if (receipt["prime"]!=p or receipt["logical_slots"]!=NUM_SLOTS
            or receipt["exact_sample_slots"]!=344 or not receipt["imaginary_zero"]
            or receipt["symmetry_groups"]!=35 or receipt["raw_sha256"]!=mf["raw_sha256"]
            or receipt["mean_sample_sha256"]!=MEAN_SAMPLE_SHA
            or receipt["pair_sample_sha256"]!=PAIR_SAMPLE_SHA):
            raise ValueError("canonical prime receipt fields")
        raw=directory/"canonical"/"raw.bin"
        if digest(raw)!=mf["raw_sha256"] or raw.stat().st_size!=NBYTES:
            raise ValueError("raw prime binary seal")
        files.append(raw)
        raw_hashes.append(mf["raw_sha256"])
        manifest_hashes.append(digest(manifest_path))
    return files,raw_hashes,manifest_hashes


def read_exact_samples(sample_dir,labels):
    mean_path=sample_dir/"reduced-mean.csv"
    pair_path=sample_dir/"sample-pairs.csv"
    if digest(mean_path)!=MEAN_SAMPLE_SHA or digest(pair_path)!=PAIR_SAMPLE_SHA:
        raise ValueError("sample seals")
    index={key:i for i,key in enumerate(labels)}
    values={}
    with mean_path.open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=MEAN_HEADER:
            raise ValueError("sample mean schema")
        for row in reader:
            label=tuple(map(integer,row[:-4]))
            x,im=fraction(*row[-4:-2]),fraction(*row[-2:])
            if im or label[-2]!=0:
                raise ValueError("sample mean reality")
            values["M",0,index[label],-1]=x
    with pair_path.open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=PAIR_HEADER:
            raise ValueError("sample pair schema")
        for row in reader:
            moment=row[0]
            l,r=tuple(map(integer,row[1:10])),tuple(map(integer,row[10:19]))
            x,im=fraction(*row[-4:-2]),fraction(*row[-2:])
            if im or l[-2]!=r[-2] or moment not in MOMENTS[1:]:
                raise ValueError("sample pair exact value")
            values[moment,l[-2],index[l],index[r]]=x
            values[moment,r[-2],index[r],index[l]]=x
    if len(values)!=344:
        raise ValueError("sample exact logical extent")
    return values


def stripe_chunks(files,primes,D,Q):
    prefix=1
    multipliers=[]
    for p in primes:
        multipliers.append((prefix,pow(prefix,-1,p),D%p))
        prefix*=p
    if prefix!=Q:
        raise ValueError("CRT product")
    streams=[f.open("rb") for f in files]
    try:
        for offset in range(0,NUM_SLOTS,4096):
            width=min(4096,NUM_SLOTS-offset)
            reconstructed=[0]*width
            for stream,p,(prefix,inv,d) in zip(streams,primes,multipliers):
                block=stream.read(width*8)
                if len(block)!=width*8:
                    raise ValueError("incomplete prime stripe")
                for i,(raw,im) in enumerate(struct.iter_unpack("<II",block)):
                    if raw>=p or im!=0:
                        raise ValueError("noncanonical or nonreal prime residue")
                    v=raw*d%p
                    c=(v-reconstructed[i]%p)*inv%p
                    reconstructed[i]+=prefix*c
            for x in reconstructed:
                yield x-Q if x>Q//2 else x
        if any(stream.read(1) for stream in streams):
            raise ValueError("extra prime bytes")
    finally:
        for stream in streams:
            stream.close()


def check_symmetry(values,n):
    if len(values)!=n*n or any(values[i*n+j]!=values[j*n+i]
                              for i in range(n) for j in range(i+1,n)):
        raise ValueError("exact CRT matrix symmetry")


def reduced_crt(files,primes,budget,labels,groups,sample,output):
    D,B=int(budget["D_red"]),int(budget["B_red"])
    Q=int(budget["inventories"]["combined"]["prime_product"])
    clear={k:int(v) for k,v in budget["scalar_clearings"].items()}
    bounds={k:ceil(D*F(v)) for k,v in budget["raw_component_bounds"].items()}
    numerators={m:[] for m in MOMENTS}
    sample_count=0
    previous_group=None
    current=[]
    row_count=0
    with (output/"reduced-mean.csv").open("x",newline="") as mf, (
          output/"reduced-pairs.csv").open("x",newline="") as pf:
        mw,pw=csv.writer(mf,lineterminator="\n"),csv.writer(pf,lineterminator="\n")
        mw.writerow(MEAN_HEADER);pw.writerow(PAIR_HEADER)
        for key,x in zip(keys(groups),stripe_chunks(files,primes,D,Q),strict=True):
            moment,R,left,right=key
            if abs(x)>min(B,bounds[moment]):
                raise ValueError(f"reduced CRT field range: {key}")
            value=F(x,D)
            if clear[moment]%value.denominator:
                raise ValueError("reduced field denominator")
            if key in sample:
                if value!=sample[key]:
                    raise ValueError("exact CRT disagrees with predeclared rational sample")
                sample_count+=1
            numerators[moment].append(x)
            parts=(value.numerator,value.denominator,0,1)
            if moment=="M":
                mw.writerow((*labels[left],*parts))
            else:
                group=(moment,R)
                if group!=previous_group:
                    if previous_group is not None:
                        check_symmetry(current,len(groups[previous_group[1]//2]))
                    current=[]
                    previous_group=group
                current.append(x)
                pw.writerow((moment,*labels[left],*labels[right],*parts))
            row_count+=1
    if previous_group is not None:
        check_symmetry(current,len(groups[previous_group[1]//2]))
    if row_count!=NUM_SLOTS or sample_count!=344 or len(numerators["M"])!=99 or any(
            len(numerators[m])!=96068 for m in MOMENTS[1:]):
        raise ValueError("CRT coverage")
    return numerators


def fourier_keys():
    return tuple(js+rs for js in product(range(5),repeat=3)
                 for rs in product(*(range(0,2*j+1,2) for j in js))
                 if abs(rs[0]-rs[1])<=rs[2]<=rs[0]+rs[1])


def read_norms(path,budget,fkeys):
    if digest(path)!=budget["haar_norms_sha256"]:
        raise ValueError("Haar norm table seal")
    values={}
    with path.open(newline="") as fp:
        reader=csv.reader(fp)
        if tuple(next(reader))!=NORM_HEADER:
            raise ValueError("norm schema")
        for row in reader:
            key=tuple(map(integer,row[:6]))
            value=fraction(*row[6:])
            if key in values or value<=0:
                raise ValueError("norm value/key")
            values[key]=value
    if set(values)!=set(fkeys) or min(values.values())!=F(budget["minimum_haar_norm_squared"]):
        raise ValueError("norm coverage/minimum")
    return values


def reconstruct_fourier(numerators,budget,labels,groups,files,primes,map_dir,norms,output):
    Dred,Dpair,Dmap,DF=map(int,(budget["D_red"],budget["D_pair"],
                              budget["D_map"],budget["D_F"]))
    if Dred!=Dpair or DF!=Dred*Dmap:
        raise ValueError("unexpected sealed common pair/map clearing relation")
    index={key:i for i,key in enumerate(labels)}
    slots=pair_slots(groups)
    fkeys=fourier_keys()
    inv_index={key:i for i,key in enumerate(fkeys)}
    if len(fkeys)!=1359:
        raise ValueError("invariant dimension")
    final={m:[0]*1359 for m in MOMENTS}
    roundtrip=[{m:[0]*1359 for m in MOMENTS} for _ in range(2)]
    map_manifest=map_dir/"manifest.json"
    path=map_dir/"pair-to-fourier.csv"
    if digest(map_manifest)!=MAP_MANIFEST_SHA or digest(path)!=MAP_SHA:
        raise ValueError("F7b independent pure map seals")
    p_first,p_last=primes[0],primes[-1]
    streams=[files[0].open("rb"),files[-1].open("rb")]
    mm=[mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) for f in streams]
    try:
        for i,left in enumerate(groups[0]):
            key=labels[left]
            if key[-3]!=key[5] or key[-2:]!=(0,0):
                raise ValueError("mean invariant total color identity")
            col=inv_index[key[:6]]
            final["M"][col]=numerators["M"][i]*(DF//Dred)
            for t,raw in enumerate(mm):
                value,im=struct.unpack_from("<II",raw,8*i)
                if im:
                    raise ValueError("nonreal prime mean")
                roundtrip[t]["M"][col]=value
        map_count=0
        column_count=0
        previous=None
        previous_col=None
        inverse_cache=[{},{}]
        with path.open(newline="") as fp:
            reader=csv.reader(fp)
            if tuple(next(reader))!=MAP_HEADER:
                raise ValueError("F7b map schema")
            for row in reader:
                left,right,target=tuple(map(integer,row[:9])),tuple(map(integer,row[9:18])),tuple(map(integer,row[18:24]))
                coeff=fraction(*row[24:])
                key=(left[-2],left,right,target)
                if not coeff or left[-2]!=right[-2] or (previous is not None and key<=previous):
                    raise ValueError("map key/zero/same-R")
                previous=key
                col=slots[index[left],index[right]]
                target_idx=inv_index[target]
                column_key=(left,right)
                if column_key!=previous_col:
                    column_count+=1
                    previous_col=column_key
                if Dmap%coeff.denominator:
                    raise ValueError("pure map denominator clearing")
                weight=coeff.numerator*(Dmap//coeff.denominator)
                modular=[]
                for t,p in enumerate((p_first,p_last)):
                    cached=inverse_cache[t]
                    if coeff.denominator not in cached:
                        cached[coeff.denominator]=pow(coeff.denominator,-1,p)
                    modular.append(coeff.numerator*cached[coeff.denominator]%p)
                for q,moment in enumerate(MOMENTS[1:]):
                    final[moment][target_idx]+=numerators[moment][col]*weight
                    slot=99+q*96068+col
                    for t,p in enumerate((p_first,p_last)):
                        raw,im=struct.unpack_from("<II",mm[t],8*slot)
                        if im:
                            raise ValueError("nonreal map input residue")
                        table=roundtrip[t][moment]
                        table[target_idx]=(table[target_idx]+raw*modular[t])%p
                map_count+=1
        if (map_count!=int(budget["map_nonzero_count"])
            or column_count!=int(budget["map_nonempty_columns"])):
            raise ValueError("pure sparse map coverage")
    finally:
        for m in mm:
            m.close()
        for stream in streams:
            stream.close()
    bound=int(budget["B_F"])
    haar=read_norms(norms,budget,fkeys)
    abs_bound=int(budget["absolute_moment_bound"])
    target_bound=(abs_bound*DF)**2
    with (output/"fourier.csv").open("x",newline="") as fp:
        writer=csv.writer(fp,lineterminator="\n")
        writer.writerow(FOURIER_HEADER)
        for i,key in enumerate(fkeys):
            for moment in MOMENTS:
                x=final[moment][i]
                if abs(x)>bound or F(x*x)*haar[key]>target_bound:
                    raise ValueError("Fourier exact field norm range")
                if moment=="M" and max(key[:3])>2 and x:
                    raise ValueError("mean Fourier degree")
                reduced=F(x,DF)
                for t,p in enumerate((p_first,p_last)):
                    value=x*pow(DF,-1,p)%p
                    if value!=roundtrip[t][moment][i]:
                        raise ValueError("independent direct map prime roundtrip")
                writer.writerow((*key,moment,reduced.numerator,reduced.denominator,0,1))
    return map_count,column_count


def main(root,budget_path,map_dir,norms,sample_dir,output):
    budget,primes=combined_inventory(budget_path)
    files,raw_hashes,manifest_hashes=verified_files(root,primes)
    labels,groups=label_groups()
    sample=read_exact_samples(sample_dir,labels)
    output.mkdir(exist_ok=False)
    numerators=reduced_crt(files,primes,budget,labels,groups,sample,output)
    print("PASS all480439 exact signed reduced CRT fields, per-moment bounds, "
          "denominator divisibility, matrix symmetry and exact samples",flush=True)
    map_count,column_count=reconstruct_fourier(numerators,budget,labels,groups,files,
                                              primes,map_dir,norms,output)
    receipt={"combined_preflight_sha256":COMBINED_SHA,"primes":primes,
             "prime_raw_sha256":raw_hashes,"prime_manifest_sha256":manifest_hashes,
             "reduced_fields":480439,"exact_sample_fields":344,
             "reduced_symmetry_groups":35,"imaginary_zero_all":True,
             "fourier_fields":8154,"fourier_per_key_norm_bounds":8154,
             "map_nonzeros":map_count,"map_nonempty_columns":column_count,
             "F7_map_sha256":MAP_SHA,"map_roundtrip_primes":[primes[0],primes[-1]],
             "outputs_sha256":{name:digest(output/name) for name in
                    ("reduced-mean.csv","reduced-pairs.csv","fourier.csv")}}
    write_json(output/"manifest.json",receipt)
    print("PASS all8154 exact Fourier fields with final common clearing, "
          "key-specific Haar norm bounds and first/last-prime direct map checks")


if __name__=="__main__":
    if len(sys.argv)!=7:
        sys.exit("usage: f9_independent_combined_crt.py CPU_ROOT COMBINED_BUDGET F7_MAP_DIR HAAR_NORMS SAMPLE_DIR NEW_OUTPUT_DIR")
    main(*map(Path,sys.argv[1:]))
