"""Independent input/prime guard for the one-prime sparse CPU pilot."""
import hashlib
import json
from math import gcd, prod
from pathlib import Path
import sys

F6="c4edd5f2268f5440b949300bf4e30dc10720c27903fc6770344327acec157e29"
E2C="eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4"


def digest(path):
    d=hashlib.sha256()
    with path.open("rb") as fp:
        while block:=fp.read(1024*1024):
            d.update(block)
    return d.hexdigest()


def load(path,expected):
    if digest(path)!=expected:
        raise ValueError("pinned input hash mismatch")
    return json.loads(path.read_text())


def main(root,bundle,budget,expected,p):
    manifest=load(root/"manifest.json",F6)
    maps=load(bundle/"manifest.json",E2C)
    receipt=load(budget,expected)
    if receipt.get("F6_manifest_sha256")!=F6 or receipt.get("E2c_manifest_sha256")!=E2C:
        raise ValueError("wrong pair budget input seals")
    inventory=receipt["primes"]
    if not inventory or inventory[0]!=p or not 2**30<p<2**31:
        raise ValueError("only first common inventory prime is allowed")
    L,D,B=map(int,(receipt["input_denominator_lcm"],receipt["scalar_lcm_clearing"],
                    receipt["scaled_component_bound"]))
    modulus=prod(inventory)
    if (modulus!=int(receipt["prime_product"]) or modulus<=2*B
        or modulus-2*B!=int(receipt["strict_crt_margin"])
        or gcd(L,p)!=1 or gcd(D,p)!=1):
        raise ValueError("inconsistent preflight inventory")
    for name,seal in manifest["block_manifests"].items():
        block=load(root/name/"manifest.json",seal)
        for kind in ("H","PH"):
            filename="center-"+kind+".csv"
            if digest(root/name/filename)!=block["sha256"][filename]:
                raise ValueError("sealed center array hash mismatch")
    for name in ("Wy","G","W0","my","mg"):
        filename=name+".csv"
        if digest(bundle/filename)!=maps["sha256"][filename]:
            raise ValueError("sealed E2c map hash mismatch")
    print(f"all sealed center arrays and E2c maps verified for common first prime {p}")


if __name__=="__main__":
    if len(sys.argv)!=6:
        sys.exit("usage: cpu_pilot_guard.py F6_DIR E2C_DIR COMMON_BUDGET_JSON BUDGET_SHA256 PRIME")
    main(*map(Path,sys.argv[1:4]),sys.argv[4],int(sys.argv[5]))
