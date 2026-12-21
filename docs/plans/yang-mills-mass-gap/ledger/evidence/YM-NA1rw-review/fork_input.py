"""Streaming reader for the sealed NA1rv confirmation, from the public writer format."""
from hashlib import sha256
from itertools import product
from math import comb, cos, exp, isclose, isfinite, pi, prod, sin

import numpy as np

SEAL = "02048a9ead49ee0228db8e9f9a28c654bc9de45c17084c77157ede39b869ac8d"
FEATURES = ["center", "broad", *(f"half_wave_{i}" for i in range(4))]
LABELS = ("equilibrium_1", "equilibrium_2", "exterior_1", "exterior_2")
HEADER = ("group su2 beta 2.3235 n 2 window 8 side 24",
          "configs 1775 cubes 64 therm 500 separation 5 outer_or 4",
          "inner 80 inner_or 2 eps 0.25 steps 5 tests 6",
          "seed 7311001300 inner_seed 7311001301 real_bytes 4 gpu 1", "device 0")
COLUMNS = "# columns: O config observed plaquette shift0 shift1 shift2 shift3 X... | Z config cube_id z0 z1 z2 z3 q weight label replica X..."


def demand(condition, message):
    if not condition:
        raise ValueError(message)


def geometry(n, width):
    coords = range(1-n, width)
    mass = {k:exp(-0.5*((k-(width-n)/2)/(width/5))**2) for k in coords}
    total = sum(mass.values())
    return {z:0.05/len(coords)**4 + 0.95*prod(mass[k]/total for k in z)
            for z in product(coords, repeat=4)}


def bounds(width, directions):
    low, high = np.zeros(len(directions)), np.zeros(len(directions))
    for x in product(range(width), repeat=4):
        phase = [pi*(k+0.5)/width for k in x]
        broad = prod(sin(a)**2 for a in phase)
        center = all(k in (width//2-1, width//2) for k in x)
        weights = [int(center), broad, *(broad*cos(a) for a in phase)]
        twice_faces = 2*comb(sum(k < width-1 for k in x), 2)
        contribution = twice_faces*(directions @ weights)
        low += np.minimum(0, contribution)
        high += np.maximum(0, contribution)
    return low, high


def header(read):
    demand(read() == "# YM-NA1r forks v1", "wrong format")
    fields = {}
    for expected in HEADER:
        line = read()
        demand(line == "# "+expected, "unexpected confirmation header")
        tokens = line[2:].split()
        fields.update(zip(tokens[::2],tokens[1::2]))
    demand(read() == COLUMNS, "wrong record columns")
    return fields


def configurations(read, count, cubes, width, side, n):
    density = geometry(n,width)
    for i in range(count):
        row = read().split()
        demand(len(row)==14 and row[:3]==["O",str(i),"observed"], "observation order or shape")
        demand(isfinite(float(row[3])) and all(0<=int(k)<side for k in row[4:8]), "bad observed geometry")
        obs = np.array(row[8:],dtype=float)
        samples = np.empty((4,cubes,6))
        weights = np.empty(cubes)
        for j in range(cubes):
            for k,label in enumerate(LABELS):
                row = read().split()
                demand(len(row)==17 and row[:3]==["Z",str(i),str(j)], "cube order or shape")
                demand(row[9:11]==[label,str(1+(4*i+k)*cubes+j)], "fork label or replica")
                if k==0:
                    spec = row[3:9]
                    z = tuple(map(int,spec[:4]))
                    q, weight = map(float,spec[4:])
                    demand(z in density and isclose(q,density[z],rel_tol=1e-12,abs_tol=0), "proposal")
                    demand(isclose(weight,1/(n**4*q),rel_tol=1e-12,abs_tol=0), "importance weight")
                    weights[j] = weight
                else:
                    demand(row[3:9]==spec, "fork quartet geometry differs")
                samples[k,j] = row[11:]
        demand(np.isfinite(obs).all() and np.isfinite(samples).all(), "nonfinite observable")
        yield obs, samples, weights
    demand(read()=="# END", "missing end marker")


def ingest(path, consume):
    digest = sha256()
    with path.open("rb") as stream:
        def read():
            line = stream.readline()
            demand(line.endswith(b"\n"), "truncated raw record")
            digest.update(line)
            return line[:-1].decode("ascii")
        hdr = header(read)
        for i, row in enumerate(configurations(read,1775,64,8,24,2)):
            consume(i,*row)
        demand(stream.read(1)==b"", "trailing bytes")
    demand(digest.hexdigest()==SEAL, "confirmation seal mismatch")
    return hdr
