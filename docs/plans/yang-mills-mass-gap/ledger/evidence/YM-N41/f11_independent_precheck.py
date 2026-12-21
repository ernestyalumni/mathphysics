"""Independent precheck before first physical signed chart is generated."""
import argparse
import json
from pathlib import Path
from f11_independent_certificate import MAP_SHA, HELDOUT_SHA, load_fourier, check_heldout, digest


def main():
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("fourier",type=Path)
    parser.add_argument("conversion",type=Path)
    parser.add_argument("heldout",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    raw, keys=load_fourier(args.fourier,args.conversion)
    check_heldout(raw,args.heldout)
    result={
        "status":"PASS",
        "fourier_sha256":digest(args.fourier),
        "conversion_sha256":MAP_SHA,
        "heldout_moments_sha256":HELDOUT_SHA,
        "full_invariant_columns":len(keys),
        "exact_heldout_matches":6,
    }
    with args.output.open("x") as stream:
        json.dump(result,stream,indent=2,sort_keys=True)
        stream.write("\n")


if __name__=="__main__":
    main()
