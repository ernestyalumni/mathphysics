"""YM-R428c multiplet-preserving contraction. Use single-threaded BLAS."""
import argparse
import ctypes as C
import gc
import json
import math
import os
from pathlib import Path
import resource
import sys
import time
import numpy as np
from multiplets import Pair, choose, dim, errors, leg_tensor

BETAS=(.6,1.2,1.4,1.5,1.6,2.)
WIDTHS=(2,4,8,16,32,64)
CAPS=(32,64,96)
TOL=1e-8


class Device:
    def __init__(self,lib):
        self.lib=C.CDLL(str(Path(lib).resolve()))
        arr=np.ctypeslib.ndpointer(dtype=np.float64,flags=("C_CONTIGUOUS","ALIGNED"))
        self.lib.pair_matrix.argtypes=[C.c_int]*3+[arr,arr]
        self.lib.project_face.argtypes=[C.c_int]*3+[arr,arr,arr]

    def pair(self,a,kind):
        d,_,s,_=a.shape
        z=np.empty((s*s,s*s))
        if self.lib.pair_matrix(kind,d,s,a,z):
            raise RuntimeError("device pair")
        return z

    def merge(self,a,u):
        d,_,s,_=a.shape
        o=u.shape[-1]
        z=np.empty((d,d,o,o))
        if self.lib.project_face(d,s,o,a,u,z):
            raise RuntimeError("device merge")
        return z


def check(probe):
    for beta,ell,cap in [(1.2,1,16),(1.4,3,32)]:
        a,rep,kmin=leg_tensor(beta,ell)
        d=len(a)
        # Explicit open products, independent of the reshuffled Gram and projection paths.
        b=np.einsum('lkac,krbd->lrabcd',a,a,optimize=True).reshape(d,d,d*d,d*d)
        k=sum(b[i,i] for i in range(d))
        gram=np.zeros_like(k)
        for t in b.reshape(-1,d*d,d*d):
            gram+=t@t.T
        kg=probe.pair(a,0)
        gg=probe.pair(a,1)
        pair=Pair(rep)
        kr,e1,e2=pair.reduce(kg)
        gr,e3,e4=pair.reduce(gg)
        nxt,u=pair.isometry(choose(kr,gr,1,cap))
        err=errors(rep,nxt,u)
        z=probe.merge(a,u)
        w=u.reshape(d*d,cap)
        direct=w.T@b@w
        rel=lambda x,y:np.linalg.norm(x-y)/np.linalg.norm(x)
        vals=[rel(k,kg),rel(gram,gg),rel(direct,z)]
        missing=rel(k,kg-b[0,0])
        damaged=u.copy()
        damaged[:,:,1]=0
        broken=max(errors(rep,nxt,damaged))
        print("ell",ell,"K G A",vals,"symmetry",e1,e2,e3,e4,err,
              "mutants",missing,broken,flush=True)
        assert max(e1,e2,e3,e4,*err)<=TOL
        assert max(vals)<1e-10 and min(missing,broken)>TOL
        if ell==1:
            r=np.einsum('abij,bckl,cdmn,daop->ikmojlnp',a,a,a,a,optimize=True).reshape(256,256)
            ev=np.linalg.eigvalsh(r)
            found=np.linalg.eigvalsh(probe.pair(z,0))
            err=np.max(abs(ev-found))/max(abs(ev))
            print("width-four error",err)
            assert err<1e-9
    print("controls passed",flush=True)


def run(probe,beta,ell,D,j):
    start=time.monotonic()
    a,desc,kmin=leg_tensor(beta,ell)
    shift=0.
    for L in WIDTHS:
        s=dim(desc)
        assert s==(len(a) if L==2 else D)
        pair=Pair(desc)
        K,asym,normerr=pair.reduce(probe.pair(a,0))
        blocks=[]
        for (J,pi),mat in K.items():
            ev=np.linalg.eigvalsh(mat)
            blocks.append((J,pi,ev.tolist()))
        assert sum((2*J+1)*len(e) for J,p,e in blocks)==s*s
        lo=min(e[0] for J,p,e in blocks)
        hi=max(e[-1] for J,p,e in blocks)
        assert hi>0 and (kmin<0 or lo>=-TOL*hi)
        gramerr=isoerr=roterr=parerr=0.
        if L!=WIDTHS[-1]:
            G,ga,ge=pair.reduce(probe.pair(a,1))
            gramerr=max(ga,ge)
            nxt,u=pair.isometry(choose(K,G,j,D))
            isoerr,roterr,parerr=errors(desc,nxt,u)
        assert max(asym,normerr,gramerr,isoerr,roterr,parerr)<=TOL
        rec=dict(beta=beta,ell=ell,D=D,j=j,L=L,s=s,log_scale=2*shift,kmin=kmin,
                 blocks=blocks,asym=asym,normerr=normerr,gramerr=gramerr,isoerr=isoerr,
                 roterr=roterr,parerr=parerr)
        print(json.dumps(rec,separators=(',',':'),allow_nan=False),flush=True)
        if L!=WIDTHS[-1]:
            a=probe.merge(a,u)
            r=np.linalg.norm(a)
            assert math.isfinite(r) and r>0
            a/=r
            shift=2*shift+math.log(r)
            desc=nxt
            del u,G
        del K,pair
        gc.collect()
        rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        print(f"beta={beta} ell={ell} cap={D} j={j} L={L} rssKiB={rss} "
              f"elapsed={time.monotonic()-start:.3f}",file=sys.stderr,flush=True)
        assert rss<2.8*1024*1024


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("lib")
    parser.add_argument("action",choices=["control","repeat","scan"])
    parser.add_argument("--ell",type=int,choices=[3,4])
    parser.add_argument("--cap",type=int,choices=CAPS)
    parser.add_argument("--beta",type=float,choices=BETAS)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("assertions required")
    gpu=Device(args.lib)
    if args.action=="control":
        check(gpu)
    elif args.action=="repeat":
        run(gpu,1.4,3,32,1)
    else:
        assert args.ell
        for D in ([args.cap] if args.cap else CAPS):
            for b in ([args.beta] if args.beta else BETAS):
                for j in [0,1]:
                    run(gpu,b,args.ell,D,j)


if __name__=="__main__":
    main()
