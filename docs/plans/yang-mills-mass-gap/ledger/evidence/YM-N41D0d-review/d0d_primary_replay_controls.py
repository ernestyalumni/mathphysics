"""Synthetic adapter and leaf-polarization controls. No physical data."""
import json
from fractions import Fraction as Q
from itertools import product

import d0d_signed_chart_review as c
import d0d_primary_replay as r


def rejected(f, *args):
    try:
        f(*args)
    except (KeyError, ValueError):
        return
    raise AssertionError("invalid synthetic record accepted")


def run():
    # All six dyadic cuts, retain a different half on alternating coordinates.
    poly = {c.ZERO:Q(2,7), (4,0,0,0,0,0):Q(-1,3), (1,0,0,1,0,1):Q(-3,4),
            (0,3,1,0,0,0):Q(4,5), (0,0,0,0,4,0):Q(2,9)}
    terms, scale = r.integer_terms(poly)
    arr, factor = c.bernstein(poly)
    box = list(r.ROOT)
    for axis in range(6):
        side = axis%2
        arr = c.bisect(arr,axis)[side]
        factor *= 16
        lo, hi = box[axis]
        mid = (lo+hi)/2
        box[axis] = (mid, hi) if side else (lo, mid)
        assert r.leaf_minimum(terms,scale,box) == Q(min(arr), factor)
    assert r.leaf_minimum([],1,box) == 0

    # Constant rounded moments equal one. All true test lower envelopes have slack.
    ident = (0,)*7
    table = {name:{ident:Q(1)} for name in c.RAW}
    rec = dict(budget="N38k", target="closed", chart="-++", tape="0PP", status="PASS", witness=None)
    key = ("N38k","-++","closed")
    for obj in (rec,[rec]):
        assert r.select_record(json.dumps(obj),key)==rec
    rejected(r.select_record,json.dumps([rec,rec]),key)
    rejected(r.select_record,json.dumps(rec),("D0d","-++","closed"))
    rejected(r.select_record,'{"status":"PASS","status":"FAIL"}',key)
    rejected(r.verify,table,rec)  # Positive raw slack does not certify this coarse tape.
    tape = "P"
    for axis in reversed((1,3,4,5)):
        tape = str(axis)+tape+tape
    rec = dict(rec,tape=tape)
    assert r.verify(table,rec)["status"]=="PASS"
    open_rec = dict(rec,tape=tape.replace("P","?",1),status="UNRESOLVED")
    assert r.verify(table,open_rec)["status"]=="UNRESOLVED"
    rejected(r.verify,table,dict(open_rec,status="PASS"))
    rejected(r.verify,table,dict(rec,tape="0P"))
    rejected(r.verify,table,dict(rec,tape="PP"))
    rejected(r.verify,table,dict(rec,tape="6??"))
    rejected(r.verify,table,dict(rec,tape="0"*19 + "?"*20))

    table["U0"][ident]=Q(2)
    t = ["1/2","0","0","0","0","0"]
    upper = (1+Q(".045"))*(1+c.EPS)**2-2+c.EPS
    witness = dict(parameters=t,upper_signed=str(upper))
    bad = dict(rec,tape="?",status="FAIL",witness=witness)
    assert r.verify(table,bad)["upper_signed"]==str(upper)
    rejected(r.verify,table,dict(rec,tape="P"))
    rejected(r.verify,table,dict(bad,status="UNRESOLVED"))
    rejected(r.verify,table,dict(bad,witness=None))
    rejected(r.verify,table,dict(bad,witness=dict(witness,upper_signed="-1")))
    rejected(r.verify,table,dict(bad,witness=dict(witness,parameters=["2"]+t[1:])))
    rejected(r.verify,table,dict(bad,witness=dict(witness,parameters=[0.5]+t[1:])))
    assert set(r.CHARTS) == {"".join(s) for s in product("+-", repeat=3)}
    print("Synthetic direct leaf polarization, primary object/array, tree, witness, and verdict checks passed.")


if __name__ == "__main__":
    run()
