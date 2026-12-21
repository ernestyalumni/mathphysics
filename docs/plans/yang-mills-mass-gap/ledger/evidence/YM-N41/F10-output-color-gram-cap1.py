"""Pure exact cap-one four-output coupled color/path bilinear Gram check."""
import argparse
import csv
import json
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from pathlib import Path

from su2_rational_recoupling import channels, embedding, dual_entry, norm_scale


HEADER = ("r1","r2","r3","rg",
          "left_ell1","left_ell2","left_R","left_A",
          "right_ell1","right_ell2","right_R","right_A","num","den")


def phase(n):
    return -1 if n % 2 else 1


def coupled_keys(colors):
    r1,r2,r3,rg=colors
    for ell1 in channels(r1,r2):
        for ell2 in channels(ell1,r3):
            for R in channels(ell2,rg):
                for A in range(R+1):
                    yield ell1,ell2,R,A


def dual_row(colors,key):
    r1,r2,r3,rg=colors
    l1,l2,R,A=key
    result={}
    for B,Ag in embedding(l2,rg,R)[A]:
        w3=dual_entry(l2,rg,R,A,B,Ag)
        for P,A3 in embedding(l1,r3,l2)[B]:
            w2=dual_entry(l1,r3,l2,B,P,A3)
            for A1,A2 in embedding(r1,r2,l1)[P]:
                w1=dual_entry(r1,r2,l1,P,A1,A2)
                local=A1,A2,A3,Ag
                value=result.get(local,F(0))+w1*w2*w3
                if value:
                    result[local]=value
                else:
                    result.pop(local,None)
    return result


def path_scale(colors,key):
    r1,r2,r3,rg=colors
    l1,l2,R,_=key
    return norm_scale(r1,r2,l1)*norm_scale(l1,r3,l2)*norm_scale(l2,rg,R)


def paired_value_row(colors,row,wrong_metric=False):
    result={}
    for local,value in row.items():
        complement=tuple(r-a for r,a in zip(colors,local))
        coefficient=prod(phase(a)*comb(r,a) for r,a in zip(colors,local))
        if wrong_metric:
            coefficient=F(1,coefficient)
        result[complement]=value*coefficient
    return result


def dot(left,right):
    if len(left)>len(right):
        left,right=right,left
    return sum((v*right.get(k,F(0)) for k,v in left.items()),F(0))


def expected_value(left,right,s):
    l1,l2,R,A=left
    m1,m2,S,B=right
    if (l1,l2,R)!=(m1,m2,S) or A+B!=R:
        return F(0)
    return F(phase(A)*comb(R,A),1)/s


def main(output):
    output.mkdir(parents=False,exist_ok=False)
    counts={"local_color_tuples":0,"coupled_rows":0,"pair_entries":0,
            "nonzero_pairs":0,"distinct_path_zero_controls":0}
    norm_scale_detected=False
    wrong_metric_detected=False
    with (output/"coupled-gram.csv").open("x",newline="") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow(HEADER)
        for colors in product((0,2),(0,2),(0,2),(0,2,4,6,8)):
            choices=tuple(coupled_keys(colors))
            raw_dim=prod(r+1 for r in colors)
            if len(choices)!=raw_dim:
                raise ValueError("output coupled path dimension mismatch")
            counts["local_color_tuples"]+=1
            counts["coupled_rows"]+=len(choices)
            rows={key:dual_row(colors,key) for key in choices}
            scales={key:path_scale(colors,key) for key in choices}
            for left in choices:
                transformed=paired_value_row(colors,rows[left])
                wrong=(paired_value_row(colors,rows[left],True)
                       if colors==(2,2,2,2) else None)
                for right in choices:
                    result=dot(transformed,rows[right])
                    expected=expected_value(left,right,scales[left])
                    if result!=expected:
                        raise ValueError(f"coupled output Gram mismatch {colors,left,right}")
                    counts["pair_entries"]+=1
                    if result:
                        counts["nonzero_pairs"]+=1
                        writer.writerow((*colors,*left,*right,result.numerator,
                                         result.denominator))
                        if result!=expected_value(left,right,F(1)):
                            norm_scale_detected=True
                    if (left[2]==right[2] and left[3]+right[3]==left[2] and
                            left[:2]!=right[:2]):
                        counts["distinct_path_zero_controls"]+=1
                    if wrong is not None and dot(wrong,rows[right])!=result:
                        wrong_metric_detected=True
            stream.flush()
    expected_counts={"local_color_tuples":40,"coupled_rows":1600,
                     "pair_entries":165000,"nonzero_pairs":1600}
    if any(counts[name]!=value for name,value in expected_counts.items()):
        raise ValueError("incorrect complete coupled output Gram counts")
    if not (norm_scale_detected and wrong_metric_detected and
            counts["distinct_path_zero_controls"]>0):
        raise ValueError("missing norm, metric, or path distinction mutation")
    counts["norm_scale_mutation_detected"]=norm_scale_detected
    counts["coefficient_side_metric_mutation_detected"]=wrong_metric_detected
    with (output/"stats.json").open("x") as stream:
        json.dump(counts,stream,indent=2,sort_keys=True)
        stream.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    main(args.output)
