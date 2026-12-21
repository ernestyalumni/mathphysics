"""Independent combined-54-prime sparse CPU replay and canonical per-prime seals.

No primary GPU output is consumed by replay. The caller must dispatch only
after the first complete GPU/CPU comparison, using its sealed comparison receipt.
"""
import argparse
import json
from math import gcd, prod
from pathlib import Path
import shutil
import subprocess
import time

from canonicalize_cpu_residues import canonicalize
from compare_center_pair_pilot import digest


COMBINED_SHA="7dcaac27853bc4dd2bc8929d88561e77941c056c5dcf379b2a0eeff4eb88569d"
PAIR_SHA="820aae3a7ea63fd0968df18d27123569980ca0890b33cd7d95cbbf76f7a26a51"
MAP_SHA="848b7c729a86d126f9aa0f5010ded7e4928a12c87d856f0d72f36b77a00d7d89"
F6_SHA="c4edd5f2268f5440b949300bf4e30dc10720c27903fc6770344327acec157e29"
E2C_SHA="eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4"
BIN_SHA="058743d09a024f9ccb937fce48497e998bf54fcf6caad5c1769d81e1b4987162"
PILOT_RAW_SHA="395ee2b921bac0a8798272a5c8ff55f2b1c4265a1120799ce7c960913da38e9d"
PILOT_RECEIPT_SHA="6f68a7d76bdb51b999346cfe6922ec5c05e7ace3bc8cb6473a25684d65fcd63e"
MEAN_SAMPLE_SHA="bf620534b3c0e09a0138feff2f0cee96a55d411c273f7b0d370ff9a9f4972846"
PAIR_SAMPLE_SHA="78b430c76532e03060207629de77b230a7f879ad5f35f2a4b414f2f4f47cb58e"
NUM_SLOTS=480439
NBYTES=8*NUM_SLOTS


def sealed_json(path,sha):
    if digest(path)!=sha:
        raise ValueError("sealed JSON fingerprint")
    return json.loads(path.read_text())


def write_json(path,data):
    with path.open("x") as fp:
        json.dump(data,fp,indent=2,sort_keys=True)
        fp.write("\n")


def combined_inventory(path):
    data=sealed_json(path,COMBINED_SHA)
    if data["pair_receipt_sha256"]!=PAIR_SHA or data["pair_map_sha256"]!=MAP_SHA:
        raise ValueError("combined budget dependencies")
    inventory=data["inventories"]["combined"]
    primes=inventory["primes"]
    if len(primes)!=54 or primes!=sorted(set(primes),reverse=True) or (
            primes[0]!=2147483647 or primes[-1]!=2147482481):
        raise ValueError("combined prime order/extent")
    exclusion=int(data["prime_exclusion_lcm"])
    modulus=prod(primes)
    bound=max(int(data["B_red"]),int(data["B_F"]))
    if (modulus!=int(inventory["prime_product"]) or modulus<=2*bound
        or modulus-2*bound!=int(inventory["strict_crt_margin"])
        or any(gcd(p,exclusion)!=1 for p in primes)):
        raise ValueError("combined inventory arithmetic")
    return data,primes


def guard_inputs(f6,e2c,binary,sample):
    manifest=sealed_json(f6/"manifest.json",F6_SHA)
    gmanifest=sealed_json(e2c/"manifest.json",E2C_SHA)
    for block,sha in manifest["block_manifests"].items():
        bm=sealed_json(f6/block/"manifest.json",sha)
        for name in ("center-H.csv","center-PH.csv"):
            if digest(f6/block/name)!=bm["sha256"][name]:
                raise ValueError("center coefficient file hash")
    for k in ("Wy","G","W0","my","mg"):
        name=k+".csv"
        if digest(e2c/name)!=gmanifest["sha256"][name]:
            raise ValueError("local map seal")
    if digest(binary)!=BIN_SHA:
        raise ValueError("CPU program identity")
    if (digest(sample/"reduced-mean.csv")!=MEAN_SAMPLE_SHA
        or digest(sample/"sample-pairs.csv")!=PAIR_SAMPLE_SHA):
        raise ValueError("exact sample file identity")


def prime_directory(root,index,p):
    return root/"primes"/f"{index:06d}-{p}"


def initialize(root,budget,pilot,comparison,comparison_sha):
    _,primes=combined_inventory(budget)
    pilot_receipt=sealed_json(pilot/"receipt.json",PILOT_RECEIPT_SHA)
    compare=sealed_json(comparison,comparison_sha)
    if (pilot_receipt["raw_sha256"]!=PILOT_RAW_SHA
        or digest(pilot/"raw.bin")!=PILOT_RAW_SHA
        or (pilot/"raw.bin").stat().st_size!=NBYTES
        or compare["prime"]!=primes[0]
        or compare["logical_slots"]!=NUM_SLOTS or compare["exact_sample_slots"]!=344
        or compare["primary_bin_sha256"]!=PILOT_RAW_SHA
        or compare["independent_csv_sha256"]!=pilot_receipt["cpu_csv_sha256"]):
        raise ValueError("first GPU/CPU pilot comparison not sealed")
    root.mkdir(exist_ok=False)
    (root/"primes").mkdir()
    d=prime_directory(root,0,primes[0])
    d.mkdir()
    (d/"canonical").mkdir()
    shutil.copyfile(pilot/"raw.bin",d/"canonical"/"raw.bin")
    shutil.copyfile(pilot/"receipt.json",d/"canonical"/"receipt.json")
    write_json(d/"manifest.json",{
        "index":0,"prime":primes[0],"combined_preflight_sha256":COMBINED_SHA,
        "binary_sha256":BIN_SHA,"raw_sha256":PILOT_RAW_SHA,
        "canonical_receipt_sha256":PILOT_RECEIPT_SHA,"bytes":NBYTES,
        "status":0,"pilot_reuse":True,
    })
    write_json(root/"campaign.json",{
        "combined_preflight_sha256":COMBINED_SHA,"primes":primes,
        "pair_preflight_sha256":PAIR_SHA,"binary_sha256":BIN_SHA,
        "F6_manifest_sha256":F6_SHA,"E2c_manifest_sha256":E2C_SHA,
        "pilot_comparison_sha256":comparison_sha,"pilot_raw_sha256":PILOT_RAW_SHA,
        "mean_sample_sha256":MEAN_SAMPLE_SHA,"pair_sample_sha256":PAIR_SAMPLE_SHA,
        "batch_size":9,"logical_slots":NUM_SLOTS,"bytes_per_prime":NBYTES,
    })
    print("sealed CPU pilot reused at combined inventory position zero")


def verify_campaign(root,primes):
    campaign=json.loads((root/"campaign.json").read_text())
    expected={"combined_preflight_sha256":COMBINED_SHA,"primes":primes,
              "pair_preflight_sha256":PAIR_SHA,"binary_sha256":BIN_SHA,
              "F6_manifest_sha256":F6_SHA,"E2c_manifest_sha256":E2C_SHA,
              "mean_sample_sha256":MEAN_SAMPLE_SHA,"pair_sample_sha256":PAIR_SAMPLE_SHA,
              "batch_size":9,"logical_slots":NUM_SLOTS,"bytes_per_prime":NBYTES}
    if any(campaign.get(k)!=v for k,v in expected.items()):
        raise ValueError("independent CPU campaign seal")
    p=prime_directory(root,0,primes[0])
    if digest(p/"canonical"/"raw.bin")!=PILOT_RAW_SHA:
        raise ValueError("changed reused pilot bytes")
    return campaign


def run_batch(root,budget,f6,e2c,binary,sample,batch):
    _,primes=combined_inventory(budget)
    verify_campaign(root,primes)
    if not 0<=batch<6:
        raise ValueError("batch index")
    # Predeclared disjoint contiguous groups. Index zero is immutable pilot reuse.
    indices=tuple(i for i in range(9*batch,9*(batch+1)) if i>0)
    for i in indices:
        if prime_directory(root,i,primes[i]).exists():
            raise FileExistsError("prime directory already exists; no silent replay")
    guard_inputs(f6,e2c,binary,sample)
    batch_manifest=root/f"batch-{batch:02d}.json"
    if batch_manifest.exists():
        raise FileExistsError("batch manifest already exists")
    start=time.monotonic()
    seals={}
    for i in indices:
        p=primes[i]
        d=prime_directory(root,i,p)
        d.mkdir()
        log=d/"cpu.stdout"
        errors=d/"cpu.stderr"
        csv_path=d/"residues.csv"
        t=time.monotonic()
        with log.open("x") as stdout,errors.open("x") as stderr:
            done=subprocess.run(("/usr/bin/time","-v","timeout","300s",str(binary),
                                 str(f6),str(e2c),str(p),str(csv_path)),
                                stdout=stdout,stderr=stderr,check=False)
        (d/"exit-status.txt").write_text(str(done.returncode)+"\n")
        if done.returncode:
            raise RuntimeError(f"independent pair binary failed at index {i}")
        canonicalize(csv_path,p,sample,d/"canonical")
        canonical=d/"canonical"/"receipt.json"
        receipt=json.loads(canonical.read_text())
        if receipt["exact_sample_slots"]!=344 or receipt["logical_slots"]!=NUM_SLOTS:
            raise ValueError("canonical prime count/sample")
        raw_sha=digest(d/"canonical"/"raw.bin")
        if raw_sha!=receipt["raw_sha256"]:
            raise ValueError("canonical prime digest")
        write_json(d/"manifest.json",{
            "index":i,"prime":p,"combined_preflight_sha256":COMBINED_SHA,
            "binary_sha256":BIN_SHA,"raw_sha256":raw_sha,
            "canonical_receipt_sha256":digest(canonical),"bytes":NBYTES,
            "status":0,"pilot_reuse":False,"wall_seconds":time.monotonic()-t,
        })
        seals[str(i)]=digest(d/"manifest.json")
        print(f"combined prime index {i} p={p} sealed",flush=True)
    write_json(batch_manifest,{"batch":batch,"indices":list(indices),
                              "prime_manifests":seals,
                              "combined_preflight_sha256":COMBINED_SHA,
                              "wall_seconds":time.monotonic()-start})


if __name__=="__main__":
    parser=argparse.ArgumentParser(__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    init=sub.add_parser("initialize")
    for name in ("root","budget","pilot","comparison"):
        init.add_argument(name,type=Path)
    init.add_argument("comparison_sha")
    replay=sub.add_parser("batch")
    for name in ("root","budget","f6","e2c","binary","sample"):
        replay.add_argument(name,type=Path)
    replay.add_argument("batch",type=int)
    a=parser.parse_args()
    if a.command=="initialize":
        initialize(a.root,a.budget,a.pilot,a.comparison,a.comparison_sha)
    else:
        run_batch(a.root,a.budget,a.f6,a.e2c,a.binary,a.sample,a.batch)
