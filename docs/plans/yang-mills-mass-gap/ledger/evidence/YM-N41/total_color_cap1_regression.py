"""Cap-one F4 regression of complete metric reconstruction and formula (5).

Uses exact E0 bilinear coefficient-side maps in twice-spin labels.
Outputs independent-of-oracle old/full-metric/central-project Fourier tables.
"""
import argparse
import csv
import json
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb
from pathlib import Path

from common_frame_cap1 import Q0, Q1, Q, gaussian_add, gaussian_mul
from common_frame_recoupled import (
    IDENTITY, EMPTY4, basis, color_forward, color_inverse, insert, scale,
    compact_projection, expand_projection,
)
from su2_rational_recoupling import channels, embedding, dual_entry, symmetric_matrix, q_inverse
from export_common_frame_host import coefficients
from open_ancestor_cap1 import (
    open_rows, map_rows, mean_row, gram_row, pair_contract, linear_fourier,
    paired_fourier,
)
from invariant_fourier_conversion import keys


CAP = 1
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
RAW_NAMES = ("n1","p1","q1","n2","p2","q2","n3","p3","q3")
TOTAL_NAMES = ("n1","n2","n3","r1","r2","r3","ell","R","A")
MAP_HEADER = RAW_NAMES + ("tn1","tn2","tn3","r1","r2","r3","ell","R","A","num","den")
PAIR_HEADER = (("moment",) + tuple("l_"+name for name in TOTAL_NAMES)
               + tuple("r_"+name for name in TOTAL_NAMES)
               + ("re_num","re_den","im_num","im_den"))
FOURIER_HEADER = ("j1","j2","j3","R1","R2","R3","moment",
                  "re_num","re_den","im_num","im_den")


def add_fraction(table, key, value):
    value += table.get(key, F(0))
    if value:
        table[key] = value
    else:
        table.pop(key, None)


def phase(n):
    return -1 if n % 2 else 1


def coupled_entries(n, i, m, j):
    """Embedding coefficients of product values into a coupled value."""
    for R in channels(n,m):
        A = i+j-(n+m-R)//2
        if 0 <= A <= R:
            coefficient = embedding(n,m,R)[A].get((i,j), F(0))
            if coefficient:
                yield R,A,coefficient


@cache
def total_forward(raw):
    result = {}
    for (v1,w1), (v2,w2), (v3,w3) in product(*(color_forward(x) for x in raw)):
        n1,r1,a1 = v1
        n2,r2,a2 = v2
        n3,r3,a3 = v3
        for ell,B,w4 in coupled_entries(r1,a1,r2,a2):
            for R,A,w5 in coupled_entries(ell,B,r3,a3):
                key = n1,n2,n3,r1,r2,r3,ell,R,A
                add_fraction(result,key,w1*w2*w3*w4*w5)
    return tuple(sorted(result.items()))


@cache
def total_inverse(key):
    n1,n2,n3,r1,r2,r3,ell,R,A = key
    result = {}
    for B,a3 in embedding(ell,r3,R)[A]:
        w5 = dual_entry(ell,r3,R,A,B,a3)
        for a1,a2 in embedding(r1,r2,ell)[B]:
            w4 = dual_entry(r1,r2,ell,B,a1,a2)
            factors = (color_inverse((n1,r1,a1)), color_inverse((n2,r2,a2)),
                       color_inverse((n3,r3,a3)))
            for (raw1,w1),(raw2,w2),(raw3,w3) in product(*factors):
                add_fraction(result,(raw1,raw2,raw3),w1*w2*w3*w4*w5)
    return tuple(sorted(result.items()))


def total_keys():
    for ns in product(range(CAP+1),repeat=3):
        for rs in product(*(range(0,2*n+1,2) for n in ns)):
            r1,r2,r3 = rs
            for ell in channels(r1,r2):
                for R in channels(ell,r3):
                    for A in range(R+1):
                        yield ns+rs+(ell,R,A)


def freeze_maps(output):
    raw_keys = tuple(product(basis(CAP),repeat=3))
    totals = tuple(total_keys())
    expected_counts = {0:15,2:21,4:8,6:1}
    centers = [key for key in totals if key[-1] == key[-2]//2]
    observed = {R:sum(key[-2] == R for key in centers) for R in expected_counts}
    if len(raw_keys) != 125 or len(totals) != 125 or observed != expected_counts:
        raise ValueError("incorrect total color dimension")
    if sum(sum(x[1]-x[2] for x in raw) == 0 for raw in raw_keys) != 45:
        raise ValueError("incorrect raw zero-weight count")
    for raw in raw_keys:
        round_trip = {}
        for total,w in total_forward(raw):
            for recovered,v in total_inverse(total):
                add_fraction(round_trip,recovered,w*v)
            if total[-1] - total[-2]//2 != sum(x[1]-x[2] for x in raw):
                raise ValueError("total magnetic weight mismatch")
        if round_trip != {raw:F(1)}:
            raise ValueError("forward/inverse raw identity failed")
    for total in totals:
        round_trip = {}
        for raw,w in total_inverse(total):
            for recovered,v in total_forward(raw):
                add_fraction(round_trip,recovered,w*v)
        if round_trip != {total:F(1)}:
            raise ValueError("inverse/forward total identity failed")
    forward_rows = []
    inverse_rows = []
    for raw in raw_keys:
        flattened = tuple(j for label in raw for j in label)
        for key,value in total_forward(raw):
            forward_rows.append((*flattened,*key,value.numerator,value.denominator))
    for key in totals:
        for raw,value in total_inverse(key):
            flattened = tuple(j for label in raw for j in label)
            inverse_rows.append((*flattened,*key,value.numerator,value.denominator))
    for name,rows in (("forward.csv",forward_rows),("inverse.csv",inverse_rows)):
        with (output/name).open("x",newline="") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(MAP_HEADER)
            writer.writerows(sorted(rows))
    return centers


def verify_metric_and_kernel_zero():
    for R in range(0,6*CAP+1,2):
        D = symmetric_matrix(q_inverse(Q),R)
        invariant = [F(phase(A),comb(R,A)) for A in range(R+1)]
        for i,j in product(range(R+1),repeat=2):
            result = Q0
            for A,value in enumerate(invariant):
                term = gaussian_mul(D[A][i],D[R-A][j])
                result = gaussian_add(result,scale(term,value))
            expected = scale(Q1,invariant[i]) if i+j == R else Q0
            if result != expected:
                raise ValueError("coefficient dual invariant metric failed noncentral rotation")
    a = (IDENTITY,)*3
    b = ((1,0,1),IDENTITY,IDENTITY)
    kernel_zero = {(a,b):Q1,(b,a):scale(Q1,F(-1))}
    if paired_fourier(kernel_zero):
        raise ValueError("antisymmetric tensor should vanish after polynomial multiplication")
    if not any(left[-2] != right[-2] for left,_ in total_forward(a)
               for right,_ in total_forward(b)):
        raise ValueError("kernel-zero control lacks noninvariant component")


def center_rows(rows):
    result = {}
    for raw,row in rows.items():
        if sum(x[1]-x[2] for x in raw):
            continue
        for key,w in total_forward(raw):
            if key[-1] != key[-2]//2:
                raise ValueError("noncentral coordinate from a zero-weight row")
            target = result.setdefault(key,{})
            for output,value in row.items():
                insert(target,output,scale(value,w))
    return {key:row for key,row in result.items() if row}


def reduced_pair_contract(left,right):
    result = {}
    for R in range(0,6*CAP+1,2):
        left_sector = {key:row for key,row in left.items() if key[-2]==R}
        right_sector = {key:row for key,row in right.items() if key[-2]==R}
        result.update(pair_contract(left_sector,right_sector))
    return result


def moment_coefficients(rows,law,contract):
    y_grams = ((0,CAP),(1,CAP),(2,CAP))
    g_gram = ((3,4*CAP),)
    full_grams = y_grams+g_gram
    reduced_y = map_rows(rows,lambda row:mean_row(row,(0,1,2),law))
    mean = {}
    for key,row in reduced_y.items():
        value = mean_row(row,(3,),law).get(EMPTY4,Q0)
        insert(mean,key,value)
    yield "M",mean
    yield "Z",contract(reduced_y,map_rows(reduced_y,lambda row:gram_row(row,g_gram,law)))
    del reduced_y
    reduced_g = map_rows(rows,lambda row:mean_row(row,(3,),law))
    yield "U",contract(reduced_g,map_rows(reduced_g,lambda row:gram_row(row,y_grams,law)))
    del reduced_g
    yield "V",contract(rows,map_rows(rows,lambda row:gram_row(row,full_grams,law)))
    compact = map_rows(rows,compact_projection)
    projected = map_rows(compact,expand_projection)
    del compact
    projected_g = map_rows(projected,lambda row:mean_row(row,(3,),law))
    yield "U0",contract(projected_g,map_rows(projected_g,lambda row:gram_row(row,y_grams,law)))
    del projected_g
    yield "V0",contract(projected,map_rows(projected,lambda row:gram_row(row,full_grams,law)))


def raw_mean(center):
    result = {}
    for key,value in center.items():
        if key[-2] != 0:
            raise ValueError("noninvariant total color in the linear moment")
        for raw,w in total_inverse(key):
            insert(result,raw,scale(value,w))
    return result


def expand_pair(result,left,right,value):
    for a,wa in total_inverse(left):
        for b,wb in total_inverse(right):
            insert(result,(a,b),scale(value,wa*wb))


def metric_reconstruction(center,mutant=False):
    result = {}
    for (left,right),value in center.items():
        R,A0 = left[-2:]
        if right[-2:] != (R,A0) or A0 != R//2:
            raise ValueError("invalid same-color center pair")
        for A in range(R+1):
            weight = F(phase(A-A0)*comb(R,A0), comb(R,A))
            if mutant:
                weight = 1/weight
            expand_pair(result,left[:-1]+(A,),right[:-1]+(R-A,),scale(value,weight))
    return result


def central_project_input(center,mode="correct"):
    result = {}
    for (left,right),value in center.items():
        R,A0 = left[-2:]
        if right[-2:] != (R,A0) or A0 != R//2:
            raise ValueError("invalid total center pair")
        factor = 1 if mode=="missing-dimension" else R+1
        if mode=="wrong-position":
            left,right = left[:-1]+(0,),right[:-1]+(0,)
        expand_pair(result,left,right,scale(value,F(factor)))
    return result


def component_fields(value):
    real,imag = value
    return real.numerator,real.denominator,imag.numerator,imag.denominator


def write_mean(output,center_keys,center):
    with (output/"reduced-mean.csv").open("x",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(TOTAL_NAMES+("re_num","re_den","im_num","im_den"))
        for key in center_keys:
            if key[-2] == 0:
                writer.writerow((*key,*component_fields(center.get(key,Q0))))


def append_pairs(writer,name,center_keys,center):
    for R in range(0,6*CAP+1,2):
        sector = [key for key in center_keys if key[-2]==R]
        for left,right in product(sector,repeat=2):
            writer.writerow((name,*left,*right,*component_fields(center.get((left,right),Q0))))


def write_fourier(output,name,results):
    with (output/name).open("x",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(FOURIER_HEADER)
        for degrees,colors in keys(2*CAP):
            key = degrees+colors
            for moment in MOMENTS:
                writer.writerow((*key,moment,*component_fields(results[moment].get(key,Q0))))


def main(output):
    output.mkdir(parents=True,exist_ok=False)
    centers = sorted(freeze_maps(output))
    # Sort by total color in reduced pair outputs, then lex within each sector.
    verify_metric_and_kernel_zero()
    law = coefficients(CAP)
    old_rows = open_rows(law)
    reduced_rows = center_rows(old_rows)
    old_moments = moment_coefficients(old_rows,law,pair_contract)
    reduced_moments = moment_coefficients(reduced_rows,law,reduced_pair_contract)
    old_fourier,metric_fourier,central_fourier = {},{},{}
    stats = {"grid20_coefficients":[str(a) for a in law],
             "raw_H_rows":len(old_rows), "raw_H_coefficients":sum(map(len,old_rows.values())),
             "central_H_rows":len(reduced_rows),
             "central_H_coefficients":sum(map(len,reduced_rows.values())),
             "raw_pairs":{}, "reduced_pairs":{}}
    with (output/"reduced-pairs.csv").open("x",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(PAIR_HEADER)
        for (name,old),(reduced_name,center) in zip(old_moments,reduced_moments):
            if name != reduced_name:
                raise ValueError("raw and reduced moment ordering mismatch")
            if name == "M":
                write_mean(output,centers,center)
                reconstructed = raw_mean(center)
                if reconstructed != old:
                    raise ValueError("linear total-color reconstruction mismatch")
                old_fourier[name] = linear_fourier(old)
                metric_fourier[name] = linear_fourier(reconstructed)
                central_fourier[name] = linear_fourier(reconstructed)
                continue
            append_pairs(writer,name,centers,center)
            stream.flush()
            stats["raw_pairs"][name] = len(old)
            stats["reduced_pairs"][name] = len(center)
            reconstructed = metric_reconstruction(center)
            if reconstructed != old:
                raise ValueError(f"full metric raw pair reconstruction mismatch in {name}")
            expected = paired_fourier(old)
            old_fourier[name] = expected
            metric_fourier[name] = paired_fourier(reconstructed)
            central_fourier[name] = paired_fourier(central_project_input(center))
            if metric_fourier[name] != expected or central_fourier[name] != expected:
                raise ValueError(f"total coefficient projector formula failed for {name}")
            if name == "V":
                if metric_reconstruction(center,mutant=True) == old:
                    raise ValueError("wrong coefficient-side metric was undetected")
                for mode in ("missing-dimension","wrong-position"):
                    if paired_fourier(central_project_input(center,mode)) == expected:
                        raise ValueError(f"total-color mutation was undetected: {mode}")
    if set(old_fourier) != set(MOMENTS):
        raise ValueError("incomplete six-moment regression")
    write_fourier(output,"old-pair.csv",old_fourier)
    write_fourier(output,"full-metric.csv",metric_fourier)
    write_fourier(output,"central-project.csv",central_fourier)
    with (output/"stats.json").open("x") as stream:
        json.dump(stats,stream,indent=2,sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    main(args.output)
