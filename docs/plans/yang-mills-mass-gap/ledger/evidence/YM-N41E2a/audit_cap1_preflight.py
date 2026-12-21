"""Recompute the entire exact scalar denominator, norm and prime inventory."""
import hashlib
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

from verify_cap1_bundle import TENSOR_SHAPES, SHAPES, load_table, magnitude


def denominator(data):
    return math.lcm(*(v.denominator for val in data.values() for v in val))


def component_l1(data):
    return sum(map(magnitude,data.values()))


def max_entry(data):
    return max(map(magnitude,data.values()),default=F(0))


def column_norm(matrix):
    totals = {}
    for (_,col),val in matrix.items():
        totals[col]=totals.get(col,F(0))+magnitude(val)
    return max(totals.values(),default=F(0))


def prime(n):
    if n < 3 or n % 2 == 0:
        return False
    return all(n % k for k in range(3,math.isqrt(n)+1,2))


def main(bundle_path, coefficient_path, preflight_path):
    manifest_path=bundle_path/"manifest.json"
    manifest=json.loads(manifest_path.read_text())
    actual=json.loads(preflight_path.read_text())
    assert actual["manifest_sha256"]==hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    assert actual["coefficient_reference_sha256"]==hashlib.sha256(coefficient_path.read_bytes()).hexdigest()
    names=(*TENSOR_SHAPES,*SHAPES)
    data={name:load_table(bundle_path,name,manifest) for name in names}
    denominators={name:denominator(table) for name,table in data.items()}
    assert denominators=={name:int(value) for name,value in actual["input_denominators"].items()}
    L=math.lcm(*denominators.values())
    assert L==int(actual["input_denominator_lcm"])
    h,ph,wy,g,w0,my,mg=(denominators[name] for name in ("H","PH","Wy","G","W0","my","mg"))
    clear={"M":h*my**3*mg,"Z":(h*my**3)**2*g,"U":(h*mg)**2*wy**3,
           "V":h*h*wy**3*g,"U0":(ph*mg)**2*w0,"V0":ph*ph*w0*g}
    assert clear=={name:int(value) for name,value in actual["scalar_clearings"].items()}
    D=math.lcm(*clear.values())
    assert D==int(actual["scalar_lcm_clearing"])
    h,ph=(component_l1(data[name]) for name in ("H","PH"))
    wy,g,w0=(column_norm(data[name]) for name in ("Wy","G","W0"))
    my,mg=(max_entry(data[name]) for name in ("my","mg"))
    bounds={"M":h*my**3*mg,"Z":(h*my**3)**2*g,"U":(h*mg)**2*wy**3,
            "V":h*h*wy**3*g,"U0":(ph*mg)**2*w0,"V0":ph*ph*w0*g}
    assert bounds=={name:F(value) for name,value in actual["raw_component_bounds"].items()}
    bound=D*max(bounds.values())
    B=math.ceil(bound)
    assert B==int(actual["scaled_component_bound"])
    chosen=[]
    product=1
    for candidate in range(2**31-1,2**30,-2):
        if math.gcd(candidate,L)==1 and math.gcd(candidate,D)==1 and prime(candidate):
            chosen.append(candidate)
            product*=candidate
            if product>2*B:
                break
    assert chosen==actual["primes"]
    assert product==int(actual["prime_product"]) and product>2*B
    assert product-2*B==int(actual["strict_crt_margin"])
    assert actual["source_hashes"]==manifest["sha256"]
    assert actual["support_counts"]==manifest["nonzero_rows"]
    assert 0<actual["explicit_device_bytes"]<=512*2**20
    print(json.dumps({"prime_count":len(chosen),"input_bits":L.bit_length(),"D_bits":D.bit_length(),
                      "B_bits":B.bit_length(),"product_bits":product.bit_length(),
                      "preflight_sha256":hashlib.sha256(preflight_path.read_bytes()).hexdigest()},indent=2))


if __name__=="__main__":
    main(*(Path(p) for p in sys.argv[1:]))
