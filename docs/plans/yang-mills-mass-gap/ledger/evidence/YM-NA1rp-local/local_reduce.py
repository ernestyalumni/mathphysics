"""Read the frozen prototype schema without inspecting the producer."""
import json
import math
import sys
from hashlib import sha256
from pathlib import Path
from qwen_core import calculate

LABELS = ("equilibrium_1", "equilibrium_2", "exterior_1", "exterior_2")
COMPONENTS = ("center","broad","momentum0","momentum1","momentum2","momentum3")


def main(path):
    h = {}
    data = []
    with open(path) as stream:
        assert next(stream).strip() == "# YM-NA1r forks v1"
        for line in stream:
            line = line.strip()
            if line == "# END":
                assert not stream.read().strip()
                break
            if line.startswith("#"):
                if not line.startswith("# columns:"):
                    tokens = line[1:].split()
                    assert len(tokens)%2==0
                    for i in range(0,len(tokens),2):
                        assert tokens[i] not in h
                        h[tokens[i]]=tokens[i+1]
                continue
            rec = line.split()
            n,W,L,N,C = map(int,(h["n"],h["window"],h["side"],h["configs"],h["cubes"]))
            steps = list(map(int,h["steps"].split(",")))
            assert int(h["tests"])==6
            m=6*len(steps)
            if rec[0]=="O":
                assert len(rec)==8+m and rec[2]=="observed"
                idx=int(rec[1])
                assert idx==len(data)
                shift=tuple(map(int,rec[4:8]))
                assert all(0<=x<L for x in shift)
                vals=tuple(map(float,rec[8:]))
                assert math.isfinite(float(rec[3])) and all(math.isfinite(x) for x in vals)
                if data:
                    assert len(data[-1][1])==C
                data.append((vals,[]))
            elif rec[0]=="Z":
                assert data and len(rec)==11+m
                idx,cid=map(int,rec[1:3])
                assert idx==len(data)-1
                z=tuple(map(int,rec[3:7]))
                assert all(1-n<=a<=W-1 for a in z)
                q,w=map(float,rec[7:9])
                assert 0<q<=1 and math.isclose(w,1/(n**4*q),rel_tol=1e-12)
                label=rec[9]
                lab=LABELS.index(label)
                assert int(rec[10])==1+(4*idx+lab)*C+cid
                vals=tuple(map(float,rec[11:]))
                assert all(math.isfinite(x) for x in vals)
                cubes=data[-1][1]
                if lab==0:
                    assert cid==len(cubes) and cid<C
                    cubes.append(((z,q,w),[]))
                assert cid==len(cubes)-1
                key,items=cubes[cid]
                assert key==(z,q,w) and len(items)==lab
                items.append(vals)
            else:
                raise ValueError("unknown record")
        else:
            raise ValueError("missing END")
    assert len(data)==N
    assert all(len(cubes)==C and all(len(vals)==4 for _,vals in cubes) for _,cubes in data)
    assert int(h["inner_seed"])==int(h["seed"])+1
    if int(h["inner"])==0:
        for observed,cubes in data:
            for _,vals in cubes:
                assert vals[0]==vals[1]==observed and vals[2]==vals[3]
    stats=[]
    for j in range(m):
        rows=[(obs[j],[(key[2],*(fork[j] for fork in vals)) for key,vals in cubes])
              for obs,cubes in data]
        out=calculate(rows)
        out.update(level=j//6,steps=steps[j//6],component=COMPONENTS[j%6])
        stats.append(out)
    digest=sha256()
    with open(path,"rb") as stream:
        for chunk in iter(lambda:stream.read(1048576),b""):
            digest.update(chunk)
    print(json.dumps({"header":h,"sha256":digest.hexdigest(),"stats":stats},indent=2))


if __name__=="__main__":
    main(Path(sys.argv[1]))
