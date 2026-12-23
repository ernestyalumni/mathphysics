#!/usr/bin/env python3
"""PAIR1fp primary signed root reducer; independent comparison required."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import re
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path
from statistics import fmean, stdev

NAMES = ("L_C", "U_C", "L_S", "U_S", "V_a")
PLUG = ("E_L", "E_U", "delta", "V_L", "V_U", "ratio_lower", "ratio_upper")
ROLE = ("u", "S_eq0", "S_eq1", "S_reset00", "S_reset01", "S_reset10", "S_reset11",
        "C_eq0", "C_eq1", "C_reset0", "C_reset1")
H = ("H_middle_attempts", "H_middle_max", "H_endpoint_attempts", "H_endpoint_max",
     "H_vmf_max", "H_ambiguous", "H_cap_fail")
HEADER = ("cell", "chain", "root", "checkpoint", *ROLE, *H, "outer_plaquette",
          "H_field_error_max", "H_logZ_width_max")
H_HEADER = ("cell","chain","root","column","middle_attempts","left_attempts","right_attempts",
            "vmf_max","ambiguous","failed","field_error","logZ_width")
SYN_HEADER = ("fixture", "method", "trial", "y0", "y0sq", "dot3", "dot5", "enddot",
              "mid_attempts", "endpoint_attempts", "vmf_max", "field_error", "logZ_width",
              "ambiguous", "cap_fail")

def require(ok, why):
    if not ok:
        raise ValueError(why)

def digest(path):
    with Path(path).open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(65536), b""):
            h.update(block)
    return h.hexdigest()

def table(path, sha, header):
    require(digest(path) == sha, "raw seal")
    with Path(path).open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == header, "raw header")
        count = 0
        for row in reader:
            if row and row[0] == "# END":
                require(row == ["# END", str(count)] and next(reader, None) is None,
                        "END marker or count")
                return
            require(len(row) == len(header), "raw row width")
            count += 1
            yield row
    raise ValueError("missing complete END marker")

def finite(x):
    y = float(x)
    require(math.isfinite(y), "nonfinite field")
    return y

def integer(x):
    y = int(x)
    require(str(y) == x, "noncanonical integer")
    return y

def signs():
    return tuple(itertools.product((-1, 1), repeat=2))

def fixture_law():
    law = {}
    for c, z in signs():
        for u in (-1, 1):
            weight = F(1, 4)*(F(int(u == c)) if c == z else F(1, 2))
            if weight:
                law[c, z, u] = weight
    return law

def conditional(law, selector, value, outcome):
    result = {}
    denominator = sum(p for state, p in law.items() if selector(state) == value)
    for state, p in law.items():
        if selector(state) == value:
            key = outcome(state)
            result[key] = result.get(key, F(0))+p/denominator
    return result

def controls():
    law = fixture_law()
    ps = {(c,z): conditional(law,lambda s:s[:2],(c,z),lambda s:s[2]) for c,z in signs()}
    pc = {c:conditional(law,lambda s:s[0],c,lambda s:s[2]) for c in (-1,1)}
    ph = {(c,u):conditional(law,lambda s:(s[0],s[2]),(c,u),lambda s:s[1]) for c,u in signs()}
    g = {s:sum(u*p for u,p in ptab.items()) for s,ptab in ps.items()}
    a = F(0)
    for s, probs in ps.items():
        for x,y in itertools.product(probs,repeat=2):
            a += F(1,4)*probs[x]*probs[y]*x*y
    d = F(0)
    for c, probs in pc.items():
        for x,y in itertools.product(probs,repeat=2):
            d += F(1,2)*probs[x]*probs[y]*x*y
    b=v=leak=shared=F(0)
    for (c,z,u),weight in law.items():
        for z1,p1 in ph[c,u].items():
            for x,y in itertools.product(ps[c,z],ps[c,z1]):
                b += weight*p1*ps[c,z][x]*ps[c,z1][y]*x*y
            for x0,x1,y0,y1 in itertools.product(ps[c,z],ps[c,z],ps[c,z1],ps[c,z1]):
                v += weight*p1*ps[c,z][x0]*ps[c,z][x1]*ps[c,z1][y0]*ps[c,z1][y1]*F((x0-y0)*(x1-y1),2)
            leak += weight*p1*u*g[c,z1]
        shared += weight*g[c,z]**2
    require((a,b,d,a-d,a-b,v,leak,a-shared)==
            (F(1,2),F(1,3),F(1,4),F(1,4),F(1,6),F(1,6),F(1,2),F(0)),
            "nested exact fixture")
    # Explicit conditional lazy-refresh pair products, not just formulas.
    bracket = {}
    for name, selector, marginals in (("S",lambda s:s[:2],ps),("C",lambda s:s[0],pc)):
        L=U=W=bias=F(0)
        for state, probability in law.items():
            probs=marginals[selector(state)]
            u=state[2];mean=sum(x*p for x,p in probs.items())
            W += probability*(u-mean)**2
            reset={x:probs.get(x,F(0))/2+F(int(x==1),2) for x in (-1,1)}
            eq={x:probs.get(x,F(0))/2+F(int(x==u),2) for x in (-1,1)}
            for x,y in itertools.product((-1,1),repeat=2):
                L += probability*eq[x]*eq[y]*F((x-y)**2,2)
                U += probability*reset[x]*reset[y]*(u-x)*(u-y)
            bias += probability*(sum(x*p for x,p in reset.items())-mean)**2
        bracket[name] = (W,L,U,bias)
    require(bracket["S"]==(F(1,2),F(3,8),F(7,8),F(3,8)) and
            bracket["C"]==(F(3,4),F(9,16),F(17,16),F(5,16)), "lazy refresh brackets")
    result={"A":a,"B":b,"D":d,"E":a-d,"V":v,"ratio":v/(a-d),
            "leaked_B":leak,"leaked_V":a-leak,"same_slice_V":a-shared,
            "shared_observed_A":F(1),"lazy_V_a":v/4,
            "lazy_delta":bracket["S"][2]-bracket["S"][1],
            "lazy_E_L":max(F(0),bracket["C"][1]-bracket["S"][2]),
            "lazy_E_U":bracket["C"][2]-bracket["S"][1],
            "complete_E":a-d,"complete_V":v}
    for key, values in bracket.items():
        result.update({f"lazy_{key}_{n}":x for n,x in zip(("W","L","U","bias"),values)})
    return {"values":{k:str(x) for k,x in result.items()},"passed":True}

def mean_vector(rows):
    return {name:fmean(row[i] for row in rows) for i,name in enumerate(NAMES)}

def components(x):
    u,s0,s1,s00,s01,s10,s11,c0,c1,cr0,cr1=x
    return ((c0-c1)**2/2,(u-cr0)*(u-cr1),
            (s0-s1)**2/2,(u-s00)*(u-s01),
            (s00-s10)*(s01-s11)/2)

def combine(erange, delta, va_range):
    e_l,e_u=erange;lo,hi=va_range
    out=dict.fromkeys(PLUG)
    out["delta"]=delta
    if e_l<=e_u and e_u>=0:
        out["E_L"],out["E_U"]=e_l,e_u
    if out["E_U"] is not None and delta>=0 and 0<=lo<=hi:
        vl=max(0,math.sqrt(lo)-math.sqrt(delta))**2
        vu=min(e_u,(math.sqrt(hi)+math.sqrt(delta))**2)
        if vl<=vu:
            out["V_L"],out["V_U"]=vl,vu
            if e_u>0 and (e_l>0 or vl>0):
                out["ratio_lower"]=vl/e_u
            if e_l>0:
                out["ratio_upper"]=min(1,vu/e_l)
    return out

def plugin(m):
    lc,uc,ls,us,va=(m[n] for n in NAMES)
    return combine((max(0,lc-us),min(1,uc-ls)),us-ls,(va,va))

def display(m,se):
    bounds = {}
    for name,cap in zip(NAMES,(1,4,1,4,1)):
        lo=max(0,m[name]-3*se[name])
        hi=min(cap,m[name]+3*se[name])
        if hi<lo:
            return dict.fromkeys(PLUG)
        bounds[name]=(lo,hi)
    lc,uc,ls,us,va=(bounds[n] for n in NAMES)
    return combine((max(0,lc[0]-us[1]),min(1,uc[1]-ls[0])),
                   us[1]-ls[0],va)

def jk(values):
    if any(x is None for x in values):
        return None
    avg=fmean(values)
    return math.sqrt((len(values)-1)/len(values)*sum((x-avg)**2 for x in values))

def checkpoint(rows,which,cell):
    data=[components(r) for r in rows]
    require(len(data)==64,"full checkpoint size")
    m=mean_vector(data)
    cov=[[sum((v[i]-m[NAMES[i]])*(v[j]-m[NAMES[j]]) for v in data)/63
          for j in range(5)] for i in range(5)]
    jack=[mean_vector(data[:4*b]+data[4*b+4:]) for b in range(16)]
    se={k:jk([q[k] for q in jack]) for k in NAMES}
    p=plugin(m);pj=[plugin(q) for q in jack]
    p_se={k:None if p[k] is None else jk([v[k] for v in pj]) for k in PLUG}
    shown=display(m,se)
    decision="UNRESOLVED"
    if cell=="haar":
        expect=(.25,.25,.25,.25,0)
        widths=(2,8,2,8,4)
        radius=math.sqrt(math.log(10000)/128)
        decision="HAAR_PASS" if all(abs(m[k]-e)<=w*radius
                  for k,e,w in zip(NAMES,expect,widths)) else "HAAR_FAIL"
    if cell=="benchmark" and which==64 and shown["E_L"] is not None and shown["E_L"]>0 and shown["V_L"] is not None and shown["V_L"]>0:
        decision="PROMISING_AUXILIARY"
    return {"checkpoint":which,"means":m,"se":se,"covariance":cov,
            "chain_means":[mean_vector(data[16*c:16*c+16]) for c in range(4)],
            "plugin":p,"plugin_se":p_se,"display_3se":shown,"decision":decision}

def timing_log(path):
    require(path is not None,"timing receipt required")
    text=Path(path).read_text()
    observed={}
    for k in ("outer_seconds","H_seconds","inner_seconds"):
        matches=re.findall(r"^"+k+r"=([0-9.]+)$",text,re.M)
        require(len(matches)==1,"timing receipt field")
        observed[k]=finite(matches[0])
        require(observed[k]>=0,"negative timing")
    estimate=3*observed["outer_seconds"]+16*(observed["H_seconds"]+observed["inner_seconds"])+30
    observed.update(estimate_seconds=estimate,passed=estimate<=600)
    return observed

def validate_sidecar(path,sha,cell,per,metas):
    rows=list(table(path,sha,H_HEADER))
    keys=[(cell,c,r,k) for c in range(4) for r in range(per) for k in range(32)]
    require(len(rows)==len(keys),"H sidecar count")
    groups={}
    for row,key in zip(rows,keys):
        require((row[0],*(integer(x) for x in row[1:4]))==key,"H sidecar ordering")
        _,c,r,_=key
        m,a,b,vmf,amb,fail=map(integer,row[4:10])
        err,width=map(finite,row[10:])
        require(1<=m<=128 and 1<=a<=8 and 1<=b<=8 and 1<=vmf<=4096 and
                amb==fail==0 and 0<=err<=2**-30 and width>=0,"H sidecar values")
        if cell=="haar":
            require(m==a==b==1,"Haar column attempts")
        groups.setdefault((c,r),[]).append((m,a,b,vmf,err,width))
    for key,columns in groups.items():
        m,a,b,vmf,err,width=zip(*columns)
        h=(sum(m),max(m),sum(a)+sum(b),max(max(a),max(b)),max(vmf),0,0)
        info=metas[key]
        require(h==info[1:8] and max(err)==info[9] and max(width)==info[10],
                "H sidecar aggregate mismatch")


def reduce_cell(path,sha,log,hcolumns,hsha):
    rows=list(table(path,sha,HEADER))
    require(rows,"empty raw cell")
    cell=rows[0][0]
    require(cell in ("haar","timing","benchmark"),"cell")
    per=1 if cell=="timing" else 16
    levels=(1,) if cell=="haar" else (16,64)
    expected=[(cell,c,r,t) for t in levels for c in range(4) for r in range(per)]
    require(len(rows)==len(expected),"row count")
    metas={}
    grouped={t:[] for t in levels}
    for row,key in zip(rows,expected):
        require((row[0],*(integer(x) for x in row[1:4]))==key,"raw key/order")
        _,c,r,t=key
        x=tuple(map(finite,row[4:15]))
        require(all(-1<=z<=1 for z in x),"probe range")
        h=tuple(map(integer,row[15:22]))
        m,mm,e,em,vmf,amb,cap=h
        require(32<=m<=4096 and 1<=mm<=128 and 64<=e<=512 and 1<=em<=8 and
                1<=vmf<=4096 and amb==cap==0,"H counters")
        require(mm<=m and em<=e,"H max consistency")
        if cell=="haar":
            require((m,mm,e,em)==(32,1,64,1),"Haar H attempts")
        plaq,err,width=map(finite,row[22:])
        require(-1<=plaq<=1 and 0<=err<=2**-30 and width>=0,"H/outer metadata")
        info=(x[0],*h,plaq,err,width)
        if (c,r) in metas:
            require(metas[c,r]==info,"changed shared H or root metadata")
        else:
            metas[c,r]=info
        grouped[t].append(x)
    report={"cell":cell,"raw_sha256":sha,"rows":len(rows)}
    require((hcolumns is None)==(hsha is None),"H sidecar seal pair")
    if hcolumns is not None:
        validate_sidecar(hcolumns,hsha,cell,per,metas)
        report["hcolumns_sha256"]=hsha
    if cell=="timing":
        timings=timing_log(log)
        report.update(timing=timings,decision="TIMING_PASS" if timings["passed"] else "TIMING_FAIL")
    else:
        result=[checkpoint(grouped[t],t,cell) for t in levels]
        report.update(checkpoints=result,decision=result[-1]["decision"])
    return report

def axial(beta):
    with localcontext() as ctx:
        ctx.prec=80
        r=Decimal(beta);w=r*r/4
        term=Decimal(1);total=term;weighted=Decimal(0)
        for k in range(1,80):
            term*=w/(k*(k+1));total+=term;weighted+=k*term
        return float(2*weighted/(r*total))

def synthetic(path,sha):
    rows=list(table(path,sha,SYN_HEADER))
    N=4096
    keys=(("zero","chord"),("tilted","chord"),("tilted","direct"))
    require(len(rows)==3*N,"synthetic rows")
    groups=[]
    for n,(fixture,method) in enumerate(keys):
        data=[]
        for trial,row in enumerate(rows[n*N:(n+1)*N]):
            require((row[0],row[1],integer(row[2]))==(fixture,method,trial),"synthetic key")
            vals=tuple(map(finite,row[3:8]))
            require(all(-1-1e-12<=x<=1+1e-12 for x in vals) and
                    0<=vals[1]<=1+1e-12,"synthetic observable")
            mid,end,vmf=map(integer,row[8:11])
            err,width=map(finite,row[11:13])
            require(1<=vmf<=4096 and 0<=err<=2**-30 and width>=0 and
                    tuple(map(integer,row[13:]))==(0,0),"synthetic controls")
            if method=="direct":
                require(1<=mid<=2**20 and end==0,"direct attempts")
            else:
                require(1<=mid<=128 and 2<=end<=16,"chord attempts")
            data.append(vals)
        columns=list(zip(*data))
        groups.append({"fixture":fixture,"method":method,"means":[fmean(v) for v in columns],
                       "se":[stdev(v)/math.sqrt(N) for v in columns]})
    a=axial("2.3898")
    zero=[0,.25,a,a,a*a]
    widths=(2,1,2,2,2)
    r0=[w*math.sqrt(math.log(10000)/(2*N)) for w in widths]
    rd=[w*math.sqrt(math.log(10000)/N) for w in widths]
    delta=[x-y for x,y in zip(groups[1]["means"],groups[2]["means"])]
    zp=all(abs(x-y)<=r for x,y,r in zip(groups[0]["means"],zero,r0))
    dp=all(abs(x)<=r for x,r in zip(delta,rd))
    return {"raw_sha256":sha,"rows":len(rows),"groups":groups,"zero_target":zero,
            "zero_radius":r0,"zero_pass":zp,"tilted_delta":delta,
            "tilted_radius":rd,"tilted_pass":dp,"passed":zp and dp}

def save(path,result):
    with Path(path).open("x") as stream:
        json.dump(result,stream,indent=2,sort_keys=True,allow_nan=False)
        stream.write("\n")

def main():
    parser=argparse.ArgumentParser(__doc__)
    sub=parser.add_subparsers(dest="mode",required=True)
    c=sub.add_parser("controls");c.add_argument("output")
    for name in ("synthetic","cell"):
        p=sub.add_parser(name)
        p.add_argument("raw");p.add_argument("sha");p.add_argument("output")
        if name=="cell":
            p.add_argument("--timing-log");p.add_argument("--hcolumns");p.add_argument("--hcolumns-sha")
    args=parser.parse_args()
    if args.mode=="controls":result=controls()
    elif args.mode=="synthetic":result=synthetic(args.raw,args.sha)
    else:result=reduce_cell(args.raw,args.sha,args.timing_log,args.hcolumns,args.hcolumns_sha)
    save(args.output,result)
    print(result.get("decision","PASS" if result.get("passed") else "FAIL"))
    if result.get("passed") is False or result.get("decision") in ("HAAR_FAIL","TIMING_FAIL"):
        raise SystemExit(1)

if __name__=="__main__":
    main()
