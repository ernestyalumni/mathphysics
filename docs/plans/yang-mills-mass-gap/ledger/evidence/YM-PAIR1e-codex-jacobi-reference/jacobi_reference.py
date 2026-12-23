#!/usr/bin/env python3
"""PAIR1e analytic Jacobi-disk reference; registered exploratory grid only."""
import os

# The registered process uses one BLAS thread. Set before importing NumPy.
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
import csv
import hashlib
import json
import math
import platform
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

BETA = Fraction(11949, 5000)
RADIUS = tuple([k * BETA / 4 for k in range(11)] + [BETA + 4])
ANGLES = tuple(Fraction(k, 4) for k in range(-4, 5))
TIERS = {1: (8, 16, 48), 2: (10, 24, 72), 3: (12, 32, 96)}
ZERO_KEY = (0, 0, "1")
CONTROL_KEY = (3, 7, "-3/4")
HEADER = ["tier", "i", "j", "c", "control", "m", "index", "multiplicity", "singular"]


def need(condition, message):
    if not condition:
        raise ValueError(message)


def grid_keys():
    return [
        (i, j, str(c))
        for i in range(len(RADIUS))
        for j in range(i, len(RADIUS))
        for c in ([Fraction(1)] if i == 0 else ANGLES)
    ]


def strictly_parse_json(path):
    def hook(items):
        out = {}
        for key, value in items:
            need(key not in out, "duplicate selection key")
            out[key] = value
        return out

    def reject(value):
        raise ValueError("nonfinite selection value: " + value)

    data = path.read_bytes()
    return data, json.loads(data, object_pairs_hook=hook, parse_constant=reject)


def is_sha256(text):
    return type(text) is str and len(text) == 64 and all(c in "0123456789abcdef" for c in text)


def selected_keys(path, expected_sha):
    raw, data = strictly_parse_json(path)
    digest = hashlib.sha256(raw).hexdigest()
    if expected_sha is not None:
        need(digest == expected_sha and is_sha256(expected_sha), "selection seal")
    need(type(data) is dict and set(data) ==
         {"schema", "tier1_primary_sha256", "tier1_independent_sha256", "keys"},
         "selection envelope")
    need(data["schema"] == "PAIR1e-selection-v1", "selection schema")
    need(is_sha256(data["tier1_primary_sha256"]) and is_sha256(data["tier1_independent_sha256"]),
         "Tier 1 seals")
    keys = data["keys"]
    need(type(keys) is list and len(keys) in (8, 9), "selected count")
    converted = []
    for key in keys:
        need(type(key) is dict and set(key) == {"i", "j", "c"}, "key fields")
        i, j, c = key["i"], key["j"], key["c"]
        need(type(i) is int and type(j) is int and type(c) is str and str(Fraction(c)) == c,
             "canonical selection key")
        converted.append((i, j, c))
    allowed = grid_keys()
    expected = [key for key in allowed if key in converted]
    need(converted == expected and ZERO_KEY in converted, "unique ordered selected subsequence")
    return converted, digest


def series_factor(r, nu):
    """I_nu(r)/(r/2)^nu, evaluated by its positive factorial series."""
    z = r*r/4
    term = 1.0/math.factorial(nu)
    terms = [term]
    for k in range(1, 257):
        term *= z/(k*(nu+k))
        terms.append(term)
        total = math.fsum(terms)
        next_ratio = z/((k+1)*(nu+k+1))
        if next_ratio < 1 and term*next_ratio/(1-next_ratio) < 2e-17*total:
            return total
    raise ArithmeticError("positive Bessel series limit")


def tilt_data(radius, J):
    Z = series_factor(radius, 1)
    ratios = [1.0]
    if radius == 0:
        return 1.0, np.array([1.0] + [0.0]*J, dtype=float)
    for j in range(1, J+1):
        ratio = (radius/2)**j * series_factor(radius, j+1)/Z
        ratios.append(ratio)
    return Z, np.asarray(ratios, dtype=float)


def jacobi(k, m, ell, u):
    """P_k^(m,ell)(2u-1), with the Jacobi endpoint normalization."""
    out = np.zeros_like(u)
    for p in range(k+1):
        coefficient = math.comb(k+m, p) * math.comb(k+ell, k-p)
        out += coefficient * (u-1)**(k-p) * u**p
    return out


def harmonic_block(m, J, u, angle):
    columns = []
    degrees = []
    w = 1-u
    for ell in range(J-m+1):
        for k in range((J-m-ell)//2+1):
            j = m+ell+2*k
            norm_inverse = math.sqrt(
                (2*k+m+ell+1)*math.factorial(k)*math.factorial(k+m+ell) /
                (math.factorial(k+m)*math.factorial(k+ell))
            )
            radial = norm_inverse * w**(m/2) * u**(ell/2) * jacobi(k,m,ell,u)
            if ell == 0:
                columns.append(radial)
                degrees.append(j)
            else:
                columns.append(math.sqrt(2)*radial*np.cos(ell*angle))
                degrees.append(j)
                columns.append(math.sqrt(2)*radial*np.sin(ell*angle))
                degrees.append(j)
    H = np.column_stack(columns)
    expected = (J-m+1)*(J-m+2)//2
    need(H.shape[1] == expected and len(degrees) == expected, "harmonic block dimension")
    return H,np.asarray(degrees,dtype=int)


def chebyshev_U(argument, J):
    yield np.ones_like(argument)
    if J == 0:
        return
    previous,current = np.ones_like(argument),2*argument
    yield current
    for _ in range(2,J+1):
        previous,current = current,2*argument*current-previous
        yield current


def field_vectors(key, control):
    i,j,cstring=key
    c=float(Fraction(cstring))
    b=(float(RADIUS[i]),0.0)
    d=(float(RADIUS[j])*c,float(RADIUS[j])*math.sqrt(1-c*c))
    if control == "swap":
        return d,b
    if control == "reverse":
        return tuple(-x for x in b),tuple(-x for x in d)
    need(control == "main","control type")
    return b,d


class DiskReference:
    def __init__(self, J, n, N):
        self.J = J
        nodes, weights = np.polynomial.legendre.leggauss(n)
        u = np.repeat((nodes+1)/2,N)
        angle = np.tile(2*math.pi*np.arange(N)/N,n)
        self.points = np.column_stack((np.sqrt(u)*np.cos(angle),np.sqrt(u)*np.sin(angle)))
        self.weights = np.repeat(weights/(2*N),N)
        need(np.all(self.weights>0) and abs(float(np.sum(self.weights))-1)<1e-13,
             "positive disk quadrature")
        self.rho = tilt_data(float(BETA),J)[1]
        self.blocks = []
        self.orthogonality_error = 0.0
        for m in range(J+1):
            H,degree=harmonic_block(m,J,u,angle)
            gram=H.T @ (self.weights[:,None]*H)
            error=float(np.max(np.abs(gram-np.eye(H.shape[1]))))
            self.orthogonality_error=max(self.orthogonality_error,error)
            self.blocks.append((H,degree))
        need(self.orthogonality_error <= 1e-10,"Haar harmonic orthogonality")
        self.cache = {}

    def field_data(self, field):
        if field in self.cache:
            return self.cache[field]
        radius=math.hypot(*field)
        Z,onsite=tilt_data(radius,self.J)
        linear=self.points @ np.asarray(field)
        # Probability linear-tilt reference and central cap normalized by Z(beta).
        reference=np.exp(linear)/Z
        argument=linear/radius if radius else np.zeros_like(linear)
        F=np.zeros_like(linear)
        for j,U in enumerate(chebyshev_U(argument,self.J)):
            F+=(j+1)*self.rho[j]*onsite[j]*U
        need(np.all(np.isfinite(F)) and np.all(F>0),"positive cap rows")
        self.cache[field]=(reference,F)
        return reference,F

    @staticmethod
    def gram_eig(H, weights):
        G=H.T @ (weights[:,None]*H)
        G=(G+G.T)/2
        eigenvalues,eigenvectors=np.linalg.eigh(G)
        need(np.all(np.isfinite(eigenvalues)) and np.all(eigenvalues>0),
             "strictly positive finite Gram")
        return np.sqrt(eigenvalues),eigenvectors

    def spectrum(self, key, control):
        b,d=field_vectors(key,control)
        Ab,Fb=self.field_data(b)
        Ad,Fd=self.field_data(d)
        wx=self.weights*Ab/Fd
        wy=self.weights*Ad/Fb
        results=[]
        for m,(H,degree) in enumerate(self.blocks):
            sx,Vx=self.gram_eig(H,wx)
            sy,Vy=self.gram_eig(H,wy)
            # G eigendecompositions in the Haar basis, followed by SVD of
            # an orthogonally equivalent cap matrix. No monomial Cholesky.
            core=(Vx.T @ (self.rho[degree,None]*Vy))
            core=(sx[:,None]*core)*sy[None,:]
            singular=np.linalg.svd(core,compute_uv=False)
            need(np.all(np.isfinite(singular)) and np.all(singular>=0),"finite singular spectrum")
            need(len(singular)==H.shape[1],"frequency singular count")
            results.append(np.sort(singular)[::-1])
        return results


def full_sorted(blocks):
    expanded=[float(value) for m,block in enumerate(blocks) for value in block
              for _ in range(1 if m==0 else 2)]
    return sorted(expanded,reverse=True)


def run(args):
    J,n,N=TIERS[args.tier]
    all_keys=grid_keys()
    need(len(RADIUS)==12 and len(set(RADIUS))==12,"radius list")
    need(len(all_keys)==606 and len(set(all_keys))==606,"fixed grid count")
    if args.tier==1:
        need(args.selection is None and args.selection_sha256 is None,"no selection in tier 1")
        keys=all_keys
        seal=None
        cases=[(key,"main") for key in keys]+[(CONTROL_KEY,"swap"),(CONTROL_KEY,"reverse")]
    else:
        need(args.selection is not None and args.selection_sha256 is not None,
             "frozen selection and seal required")
        keys,seal=selected_keys(args.selection,args.selection_sha256)
        cases=[(key,"main") for key in keys]
    reference=DiskReference(J,n,N)
    rank=(J+1)*(J+2)*(2*J+3)//6
    rows_per_key=(J+1)*(J+2)*(J+3)//6
    failures=[]
    main={}
    control_scores={}
    max_top_error=0.0
    zero_spectrum_error=None
    total_rows=0
    start=time.monotonic()
    with args.output.open("x",newline="",encoding="ascii") as file:
        writer=csv.writer(file,lineterminator="\n")
        writer.writerow(HEADER)
        for key,control in cases:
            blocks=reference.spectrum(key,control)
            expanded=full_sorted(blocks)
            need(len(expanded)==rank and sum(map(len,blocks))==rows_per_key,"full rank")
            largest,second=expanded[:2]
            top_error=abs(largest-1)
            max_top_error=max(max_top_error,top_error)
            if top_error>1e-6:
                failures.append([*key,control,"top singular",largest])
            if not 0 <= second <= .62:
                failures.append([*key,control,"second singular",second])
            if key==ZERO_KEY and control=="main":
                expected=[np.sort(reference.rho[degree])[::-1] for _,degree in reference.blocks]
                zero_spectrum_error=max(float(np.max(np.abs(a-b))) for a,b in zip(blocks,expected))
                if abs(second-float(reference.rho[1]))>1e-8 or zero_spectrum_error>1e-8:
                    failures.append([*key,control,"zero-field spectrum",zero_spectrum_error])
            if control=="main":
                main[key]=second
            else:
                control_scores[control]=second
            for m,values in enumerate(blocks):
                mult=1 if m==0 else 2
                for index,value in enumerate(values):
                    writer.writerow((args.tier,*key,control,m,index,mult,format(float(value),".17g")))
                    total_rows+=1
            file.flush()
    need(total_rows==rows_per_key*len(cases),"CSV coverage")
    need(zero_spectrum_error is not None,"zero-field control present")
    if args.tier==1:
        for control in ("swap","reverse"):
            error=abs(control_scores[control]-main[CONTROL_KEY])
            if error>1e-8:
                failures.append([*CONTROL_KEY,control,"symmetry",error])
    ranked=sorted(keys,key=lambda key:(-main[key],all_keys.index(key)))
    report={
        "schema":"PAIR1e-jacobi-reference-receipt-v1",
        "status":"PASS" if not failures else "REVIEW",
        "tier":args.tier,"J":J,"n":n,"N":N,"keys":len(keys),
        "rows":total_rows,"rank":rank,"zero_field_full_spectrum_max_error":zero_spectrum_error,
        "max_top_error":max_top_error,"haar_block_orthogonality_error":reference.orthogonality_error,
        "most_correlated_sampled_keys":[[*key,main[key]] for key in (ranked[:8] if args.tier==1 else ranked)],
        "all_selected_scores_in_grid_order":[[*key,main[key]] for key in keys] if args.tier!=1 else None,
        "candidates_above_half":[[*key,main[key]] for key in keys if main[key]>.5] if args.tier==3 else None,
        "zero_field_expected":float(reference.rho[1]),
        "zero_field_observed":main[ZERO_KEY],
        "manufactured_controls":control_scores,
        "selection_sha256":seal,
        "failures":failures,
        "wall_seconds":time.monotonic()-start,
        "python":platform.python_version(),"numpy":np.__version__,
        "source_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "csv_sha256":hashlib.sha256(args.output.read_bytes()).hexdigest(),
    }
    print(json.dumps(report,sort_keys=True,indent=2,allow_nan=False))
    return 0 if not failures else 1


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tier",type=int,choices=sorted(TIERS),required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--selection",type=Path)
    parser.add_argument("--selection-sha256")
    args=parser.parse_args()
    return run(args)


if __name__=="__main__":
    sys.exit(main())
