"""Cap-two all-block zero ancestor weight and total-color center export.

No physical ancestor evaluation or moment pairing. Retain exact raw zero
rows and their exact coefficient-forward total-center transforms.
"""
import argparse
import csv
import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from common_frame_recoupled import basis, compact_projection, insert, scale
from export_common_frame_host import BASIS_NAME, coefficients, projected_basis
from export_common_frame_cap2_streamed import h_rows, ph_rows
from export_open_ancestor_cap2 import (
    CAP, OPEN_HEADER, STATS_HEADER, digest, rim_rows, finish_open_row, flat_ancestor,
)
from open_ancestor_cap1 import eliminate_nonshared
from total_color_cap1_regression import total_forward, total_inverse, MAP_HEADER, add_fraction
from su2_rational_recoupling import channels


CENTER_HEADER = ("center_flat", "flat", "re_num", "re_den", "im_num", "im_den")
CENTER_STATS = ("center_flat", "H_nonzeros", "PH_nonzeros")
EXPECTED_MULTIPLICITIES = {0:99,2:204,4:183,6:99,8:36,10:8,12:1}


def allowed_center_keys():
    for ns in product(range(CAP+1),repeat=3):
        for colors in product(*(range(0,2*n+1,2) for n in ns)):
            r1,r2,r3 = colors
            for ell in channels(r1,r2):
                for R in channels(ell,r3):
                    yield ns+colors+(ell,R,R//2)


def raw_zero_keys(ybasis):
    for raw in product(ybasis,repeat=3):
        if sum(label[1]-label[2] for label in raw) == 0:
            yield raw


def seal_center_maps(directory,ybasis,centers):
    raw_keys = tuple(raw_zero_keys(ybasis))
    if len(raw_keys) != len(centers) or len(centers) != 630:
        raise ValueError("unexpected zero-total-weight dimension")
    multiplicities = {
        R:sum(key[-2]==R for key in centers) for R in EXPECTED_MULTIPLICITIES
    }
    if multiplicities != EXPECTED_MULTIPLICITIES:
        raise ValueError("unexpected cap-two center multiplicities")
    allowed = set(centers)
    forward, inverse = [], []
    for raw in raw_keys:
        raw_flat = tuple(i for x in raw for i in x)
        back = {}
        for key,w in total_forward(raw):
            if key not in allowed:
                raise ValueError("raw zero-weight row maps outside total center")
            forward.append((*raw_flat,*key,w.numerator,w.denominator))
            for other,v in total_inverse(key):
                add_fraction(back,other,w*v)
        if back != {raw:F(1)}:
            raise ValueError("center map inverse on raw zero basis failed")
    for key in centers:
        back = {}
        for raw,w in total_inverse(key):
            if sum(x[1]-x[2] for x in raw):
                raise ValueError("total center expansion has nonzero raw weight")
            raw_flat = tuple(i for x in raw for i in x)
            inverse.append((*raw_flat,*key,w.numerator,w.denominator))
            for other,v in total_forward(raw):
                add_fraction(back,other,w*v)
        if back != {key:F(1)}:
            raise ValueError("center map inverse on total center basis failed")
    counts = {}
    for name,rows in (("center-forward.csv",forward),("center-inverse.csv",inverse)):
        with (directory/name).open("x",newline="") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(MAP_HEADER)
            writer.writerows(sorted(rows))
        counts[name] = len(rows)
    return counts,multiplicities


def grouped_b_entries(b_rows):
    values = defaultdict(list)
    for p,q in b_rows:
        values[p-q].append((p,q))
    return values


def build_partials(a_rows,c_rows,law):
    result = {}
    for a,c in product(a_rows,c_rows):
        if abs(a[0]-a[1]+c[0]-c[1]) <= CAP:
            result[(a,c)] = eliminate_nonshared(a_rows[a],c_rows[c],1,law)
    return result


def add_center_row(table,key,row,weight):
    target = table.setdefault(key,{})
    for output,value in row.items():
        insert(target,output,scale(value,weight))


def write_open_row(writer,anc_flat,table):
    if any(a[0] >= b[0] for a,b in zip(table,table[1:])):
        raise ValueError("unordered output flat keys in coefficient row")
    writer.writerows((anc_flat,*row) for row in table)


def block_export(directory,labels,centers,center_index,partials,b_rows,
                 law,yi,gi,pi,y,g):
    from contextlib import ExitStack
    directory.mkdir(exist_ok=False)
    block_center = [key for key in centers if key[:3]==labels]
    counts = {name:0 for name in
              ("raw-H.csv","raw-PH.csv","center-H.csv","center-PH.csv",
               "raw-row-stats.csv","center-row-stats.csv")}
    grouped_b = grouped_b_entries(b_rows)
    center_h,center_ph = {},{}
    expected_raw = sum(len(grouped_b.get(-a[0]+a[1]-c[0]+c[1],()))
                       for a,c in partials)
    if expected_raw != len(block_center):
        raise ValueError("fixed-label central dimension does not match zero rows")
    headers = {"raw-H.csv":OPEN_HEADER, "raw-PH.csv":OPEN_HEADER,
               "center-H.csv":CENTER_HEADER, "center-PH.csv":CENTER_HEADER,
               "raw-row-stats.csv":STATS_HEADER, "center-row-stats.csv":CENTER_STATS}
    with ExitStack() as stack:
        streams = {name:stack.enter_context((directory/name).open("x",newline=""))
                   for name in counts}
        writers = {name:csv.writer(stream,lineterminator="\n")
                   for name,stream in streams.items()}
        for name,writer in writers.items():
            writer.writerow(headers[name])

        for (a_entry,c_entry),partial in partials.items():
            needed = -a_entry[0]+a_entry[1]-c_entry[0]+c_entry[1]
            for b_entry in grouped_b.get(needed,()):
                ancestor = tuple((n,*entry) for n,entry in
                                 zip(labels,(a_entry,b_entry,c_entry)))
                if sum(x[1]-x[2] for x in ancestor):
                    raise ValueError("nonzero ancestor weight entered export")
                anc_flat = flat_ancestor(ancestor,yi,y)
                h = finish_open_row(partial,b_rows[b_entry],law,labels,ancestor)
                ph = compact_projection(h)
                if any(key[:3]!=labels for key in ph):
                    raise ValueError("physical output projection altered fixed rim labels")
                hf,pf = h_rows(h,yi,gi,y,g),ph_rows(ph,pi,gi,g)
                for name,rows in (("raw-H.csv",hf),("raw-PH.csv",pf)):
                    write_open_row(writers[name],anc_flat,rows)
                    counts[name] += len(rows)
                    streams[name].flush()
                writers["raw-row-stats.csv"].writerow((*a_entry,*c_entry,*b_entry,
                                                       anc_flat,len(partial),len(hf),len(pf)))
                counts["raw-row-stats.csv"] += 1
                streams["raw-row-stats.csv"].flush()
                for key,w in total_forward(ancestor):
                    if key[-1]!=key[-2]//2 or key[:3]!=labels:
                        raise ValueError("zero-weight coefficient transform changed labels or weight")
                    add_center_row(center_h,key,h,w)
                    add_center_row(center_ph,key,ph,w)

        for key in block_center:
            hf = h_rows(center_h.get(key,{}),yi,gi,y,g)
            pf = ph_rows(center_ph.get(key,{}),pi,gi,g)
            index = center_index[key]
            for name,rows in (("center-H.csv",hf),("center-PH.csv",pf)):
                write_open_row(writers[name],index,rows)
                counts[name] += len(rows)
                streams[name].flush()
            writers["center-row-stats.csv"].writerow((index,len(hf),len(pf)))
            counts["center-row-stats.csv"] += 1
            streams["center-row-stats.csv"].flush()

    if set(center_h)-set(block_center) or set(center_ph)-set(block_center):
        raise ValueError("unexpected transformed center key")
    if counts["raw-row-stats.csv"] != expected_raw or counts["center-row-stats.csv"] != expected_raw:
        raise ValueError("incomplete raw/center block row coverage")
    if any(not counts[name] for name in ("raw-H.csv","raw-PH.csv","center-H.csv","center-PH.csv")):
        raise ValueError("unexpected empty complete zero-weight block")
    receipt = {"rim_labels":list(labels), "rows":counts,
               "sha256":{name:digest(directory/name) for name in counts}}
    with (directory/"manifest.json").open("x") as stream:
        json.dump(receipt,stream,indent=2,sort_keys=True)
        stream.write("\n")
    return counts


def export(directory):
    directory.mkdir(parents=True,exist_ok=False)
    law = coefficients(CAP)
    ybasis,gbasis = basis(CAP),basis(4*CAP)
    pbasis = projected_basis(CAP)
    y,g,projected = len(ybasis),len(gbasis),len(pbasis)
    if (y,g,projected)!=(14,285,99):
        raise ValueError("unexpected cap-two basis")
    yi = {label:i for i,label in enumerate(ybasis)}
    gi = {label:i for i,label in enumerate(gbasis)}
    pi = {label:i for i,label in enumerate(pbasis)}
    centers = tuple(sorted(allowed_center_keys()))
    center_index = {key:i for i,key in enumerate(centers)}
    map_counts,multiplicities = seal_center_maps(directory,ybasis,centers)
    rims = {(rim,n):rim_rows(n,rim,law)
            for rim,n in product(range(3),range(CAP+1))}
    block_manifests = {}
    all_counts = defaultdict(int)
    for a,c in product(range(CAP+1),repeat=2):
        partials = build_partials(rims[(0,a)],rims[(2,c)],law)
        for b in range(CAP+1):
            labels = a,b,c
            block = "".join(map(str,labels))
            block_dir = directory/block
            counts = block_export(block_dir,labels,centers,center_index,partials,
                                  rims[(1,b)],law,yi,gi,pi,y,g)
            block_manifests[block] = digest(block_dir/"manifest.json")
            for name,count in counts.items():
                all_counts[name] += count
        del partials
    if len(block_manifests)!=27:
        raise ValueError("incomplete fixed-label blocks")
    if all_counts["raw-row-stats.csv"]!=630 or all_counts["center-row-stats.csv"]!=630:
        raise ValueError("incomplete cap-two zero-weight/center rows")
    manifest = {
        "basis":BASIS_NAME, "pairing":"bilinear", "cap":CAP, "shared_cap":4*CAP,
        "y":y, "g":g, "projected":projected, "projected_labels":list(map(list,pbasis)),
        "center_labels":list(map(list,centers)), "multiplicities":multiplicities,
        "raw_ancestor_order":"a-entry,c-entry,b-entry,flat",
        "center_order":"global lex center_flat,flat",
        "block_order":list(block_manifests),
        "block_manifests":block_manifests, "rows":dict(all_counts),
        "map_rows":map_counts, "map_sha256":{name:digest(directory/name) for name in map_counts},
        "regime":"physical-grid20", "coefficients":list(map(str,law)),
    }
    with (directory/"manifest.json").open("x") as stream:
        json.dump(manifest,stream,indent=2,sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    export(args.output)
