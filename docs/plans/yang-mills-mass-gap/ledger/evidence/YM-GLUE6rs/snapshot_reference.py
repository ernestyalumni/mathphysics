#!/usr/bin/env python3
"""Independent structural and raw-integrity reader for GLUE6r's held-out collar."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = (1, 0, 0, 0, 3)
SCHEDULE = tuple((mu, parity) for mu in range(4) for parity in range(2))
FILES = {"geometry.txt", "geometry.json", "collar.txt", "vertices.csv"}
SNAP_HEADER = ["trial","round","link","tail","head"] + [
    f"{side}{i}" for side in ("u","v") for i in range(4)]
START_HEADER = ["trial","round","seed","beta","mode","start","initial_link"] + [
    f"initial_{side}{i}" for side in ("x","y") for i in range(4)] + [
    "initial_chord","terminal_raw_hamming","terminal_raw_chord"]


def demand(ok, message):
    if not ok:
        raise ValueError(message)


def shift(point, axis, amount=1):
    return tuple(value + (amount if i == axis else 0) for i, value in enumerate(point))


def link(point, direction):
    return point + (direction,)


def endpoint(edge):
    return shift(edge[:4], edge[4])


def class_of(edge):
    return edge[4], sum(edge[:4]) % 2


def partners(edge):
    x, mu = edge[:4], edge[4]
    out = []
    for nu in range(4):
        if nu == mu:
            continue
        xmu, xnu, back = shift(x, mu), shift(x, nu), shift(x, nu, -1)
        out += [link(x, nu), link(xnu, mu), link(xmu, nu),
                link(back, nu), link(back, mu), link(shift(back, mu), nu)]
    demand(len(set(out)) == 18, "non-distinct partners")
    return tuple(out)


def endpoints(edges):
    return {v for edge in edges for v in (edge[:4], endpoint(edge))}


def derive():
    for mu in range(4):
        origin = (0, 0, 0, 0, mu)
        for p in partners(origin):
            demand(origin in partners(p), "partner relation not symmetric")
            demand(class_of(origin) != class_of(p), "same-stage partner")
    forward = [{ROOT}]
    for stage_class in SCHEDULE:
        old = forward[-1]
        carry = {e for e in old if class_of(e) != stage_class}
        reached = {f for e in old for f in partners(e) if class_of(f) == stage_class}
        forward.append(carry | reached)
    free = endpoints(forward[-1])
    collar = {link(p, mu) for v in free for mu in range(4)
              for p in (v, shift(v, mu, -1))}
    vertices = sorted(endpoints(collar))
    needed = set(collar)
    all_links = set(needed)
    events = []
    for stage in range(8, 0, -1):
        needed |= forward[stage]
        all_links |= needed
        stage_class = SCHEDULE[stage-1]
        targets = sorted(e for e in needed if class_of(e) == stage_class)
        events.append(targets)
        target_set = set(targets)
        inputs = {p for e in targets for p in partners(e)}
        needed = (needed - target_set) | inputs | forward[stage-1]
        all_links |= needed
    events.reverse()
    links = sorted(all_links)
    vertex_box = endpoints(links)
    lo = [min(v[i] for v in vertex_box) for i in range(4)]
    hi = [max(v[i] for v in vertex_box) for i in range(4)]
    period = [2*((b-a)//2+1) for a,b in zip(lo,hi)]
    info = {"links":len(links), "forward_counts":[len(f) for f in forward],
            "events":[len(e) for e in events], "events_total":sum(map(len,events)),
            "collar":len(collar), "vertices":len(vertices), "free":len(free),
            "endpoint_min":lo, "endpoint_max":hi, "period":period}
    demand(len(links) < 500000, "registered link cap exceeded")
    demand((info["links"],info["forward_counts"][-1],info["collar"],
            info["vertices"],info["free"]) == (66409,1549,7159,2504,1414),
           "independently derived counts disagree with supplied sealed receipt")
    return links, forward, events, collar, vertices, free, info


def check_seals(directory, manifest):
    data = manifest.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    demand(digest.startswith("725d8f63"), "pre-acquisition inventory digest")
    seen = {}
    for line in data.decode().splitlines():
        h, name = line.split(maxsplit=1)
        base = Path(name.lstrip("*")).name
        demand(base in FILES and base not in seen, "manifest entry")
        actual = hashlib.sha256((directory/base).read_bytes()).hexdigest()
        demand(actual == h, f"file digest {base}")
        seen[base] = actual
    demand(set(seen) == FILES, "manifest coverage")
    return digest, seen


def check_geometry(directory, derived):
    links, forward, events, collar, vertices, free, info = derived
    lid = {edge:i for i,edge in enumerate(links)}
    vid = {v:i for i,v in enumerate(vertices)}
    with (directory/"geometry.txt").open() as f:
        def words():
            return f.readline().split()
        header = words()
        demand(header == ["GLUE6R1","1","3","1",str(len(links)),str(lid[ROOT])],
               "geometry header")
        for i,edge in enumerate(links):
            demand(tuple(map(int,words())) == (i,)+edge, f"link row {i}")
        for j,targets in enumerate(events,1):
            mu,par = SCHEDULE[j-1]
            fs = sorted(lid[e] for e in forward[j])
            demand(words() == ["STAGE",str(j),str(mu),str(par),str(len(targets)),str(len(fs))],
                   f"stage header {j}")
            for e in targets:
                expected=(lid[e],)+tuple(lid[p] for p in partners(e))
                demand(tuple(map(int,words())) == expected, f"event stage {j} link {lid[e]}")
            row=words()
            demand(row[:1] == ["FORWARD"] and list(map(int,row[1:])) == fs,
                   f"forward row {j}")
        demand(words() == ["END"] and not f.read().strip(), "geometry trailer")
    ordered = sorted(collar)
    ordered_ids = []
    with (directory/"collar.txt").open() as f:
        demand(f.readline().split() == ["GLUE6R_COLLAR1",str(len(ordered)),str(len(vertices))],
               "collar header")
        for edge in ordered:
            row=(lid[edge],vid[edge[:4]],vid[endpoint(edge)])
            demand(tuple(map(int,f.readline().split())) == row, f"collar row {row[0]}")
            ordered_ids.append(row)
        demand(f.readline().split() == ["END"] and not f.read().strip(), "collar trailer")
    with (directory/"vertices.csv").open(newline="") as f:
        rows=csv.reader(f)
        demand(next(rows) == ["vertex","x0","x1","x2","x3","gauge_free"],"vertex header")
        for i,v in enumerate(vertices):
            demand(tuple(map(int,next(rows))) == (i,)+v+(int(v in free),),
                   f"vertex row {i}")
        demand(next(rows,None) is None,"extra vertex row")
    return ordered, ordered_ids, lid


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def product(q,r,sign):
    a,b=q[1:],r[1:]
    c=cross(a,b)
    return (q[0]*r[0]-sum(x*y for x,y in zip(a,b)),)+tuple(
        q[0]*b[i]+r[0]*a[i]+sign*c[i] for i in range(3))


def native_to_hamilton(q):
    return (q[0],-q[1],-q[2],-q[3])


def convention_check():
    basis=[tuple(int(i==j) for i in range(4)) for j in range(4)]
    for q in basis:
        for r in basis:
            demand(native_to_hamilton(product(q,r,-1)) ==
                   product(native_to_hamilton(q),native_to_hamilton(r),1),
                   "negative-cross to Hamilton transformation")
    # Bilinearity extends the exact basis check to arbitrary quaternions.
    demand(product(basis[1],basis[2],-1)==(0,0,0,-1),"native i*j")
    return 16


def strict_rows(path, header):
    with path.open(newline="") as f:
        rows=csv.DictReader(f)
        demand(rows.fieldnames == header, f"header {path.name}")
        for row in rows:
            demand(set(row) == set(header) and all(v is not None for v in row.values()),
                   "missing/extra CSV field")
            yield row


def quaternion(row, names):
    u=tuple(float(row[k]) for k in names)
    demand(len(u)==4 and all(math.isfinite(x) for x in u),"nonfinite quaternion")
    demand(abs(math.fsum(x*x for x in u)-1) <= 1e-12, "quaternion squared norm")
    return u


def near(value, expected, message):
    # Numeric chord sum tolerance covers >7000 ordinary double additions.
    demand(math.isfinite(value) and abs(value-expected)<=5e-12*max(1,abs(expected)),message)


def check_raw(raw, start, derived, geometry):
    links, forward, _, _, _, _, _ = derived
    ordered, ordered_ids, lid = geometry
    starts=list(strict_rows(start, START_HEADER))
    demand(len(starts)==1,"one start row")
    row=starts[0]
    trial, rnd=int(row["trial"]),int(row["round"])
    demand((trial,rnd)==(0,1),"trial/round indices")
    demand(int(row["seed"])==7326060600 and row["mode"]=="mixture" and row["start"]=="haar",
           "held-out cell")
    demand(abs(float(row["beta"])-2.3898)<=1e-14,"beta")
    demand(int(row["initial_link"])==lid[ROOT],"initial-link ID")
    x=quaternion(row,[f"initial_x{i}" for i in range(4)])
    y=quaternion(row,[f"initial_y{i}" for i in range(4)])
    demand(y==tuple(-a for a in x),"central-negative replacement")
    initial=math.dist(x,y)
    near(float(row["initial_chord"]),initial,"initial chord")
    demand(abs(initial-2)<=1e-12,"initial chord magnitude")
    rows=strict_rows(raw,SNAP_HEADER)
    chords=[]
    hamming=0
    forward_hamming=0
    for edge,expected in zip(ordered,ordered_ids):
        try:
            sample=next(rows)
        except StopIteration as error:
            raise ValueError("missing snapshot row") from error
        demand((int(sample["trial"]),int(sample["round"]))==(trial,rnd),"snapshot indices")
        demand(tuple(int(sample[k]) for k in ("link","tail","head"))==expected,
               f"snapshot collar ID/orientation {expected[0]}")
        u=quaternion(sample,[f"u{i}" for i in range(4)])
        v=quaternion(sample,[f"v{i}" for i in range(4)])
        different=(u!=v)
        if edge not in forward[-1]:
            demand(not different,"mismatch outside forward cone")
        hamming+=int(different)
        forward_hamming+=int(different and edge in forward[-1])
        chords.append(math.dist(u,v))
    demand(next(rows,None) is None,"extra snapshot row")
    demand(hamming == forward_hamming == int(row["terminal_raw_hamming"]),
           "terminal exact raw Hamming")
    chord=math.fsum(chords)
    near(float(row["terminal_raw_chord"]),chord,"terminal raw chord")
    return {"raw_rows":len(ordered),"trial":trial,"round":rnd,"initial_chord":initial,
            "terminal_raw_hamming":hamming,"terminal_raw_chord":chord,
            "raw_chord_ratio":chord/initial,"outside_F_equal":True,
            "raw_sha256":hashlib.sha256(raw.read_bytes()).hexdigest(),
            "start_sha256":hashlib.sha256(start.read_bytes()).hexdigest()}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("geometry",type=Path)
    cli.add_argument("--manifest",type=Path,required=True)
    cli.add_argument("--raw-csv",type=Path)
    cli.add_argument("--start-csv",type=Path)
    args=cli.parse_args()
    demand(bool(args.raw_csv)==bool(args.start_csv),"provide both raw and start")
    derived=derive()
    digests=check_seals(args.geometry,args.manifest)
    geometry=check_geometry(args.geometry,derived)
    report={"geometry":derived[-1],"file_sha256":digests[1],"manifest_sha256":digests[0],
            "convention_basis_pairs":convention_check(),
            "metadata":json.loads((args.geometry/"geometry.json").read_text())}
    if args.raw_csv:
        report["raw"]=check_raw(args.raw_csv,args.start_csv,derived,geometry)
    print(json.dumps(report,sort_keys=True))
    print("PASS")

if __name__=="__main__":
    main()
