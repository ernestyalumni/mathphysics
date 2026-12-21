"""Exact paired midpoint de Casteljau via sparse FLINT integer matrices."""
import struct
import subprocess
from functools import lru_cache
from math import comb
import product_simplex_bernstein as psb


def require(ok, message):
    if not ok:
        raise ValueError(message)


@lru_cache(maxsize=10)
def split_matrix(group,i,j):
    degree=8
    _,_,widths,_=psb.index_layout(degree)
    width=widths[group]
    matrix=[0]*(2*width*width)
    for line in psb.edge_lines(degree,group,i,j):
        n=len(line)-1
        for k,row in enumerate(line):
            for t in range(k+1):
                matrix[row*width+line[t]]=comb(k,t) << (degree-k)
            for t in range(k,n+1):
                matrix[(width+row)*width+line[t]]=comb(n-k,t-k) << (degree-n+k)
    require(all(sum(matrix[i*width:(i+1)*width])==256 for i in range(2*width)),
            "scaled split matrix row sums")
    return struct.pack("<"+"I"*len(matrix),*matrix)


def bisect(controls,group,i,j,helper):
    require(controls.degree==8,"registered split degree")
    _,_,widths,strides=psb.index_layout(8)
    width,stride=widths[group],strides[group]
    values=controls.values
    size=len(values)
    require(size==66825,"registered split array")
    other=size//width
    block=width*stride
    word=max(1,(max(abs(x).bit_length() for x in values)+7)//8)
    require(2*size*(word+2)<=128*1024*1024,"bounded magnitude payload")
    payload=bytearray(struct.pack("<III",width,other,word))
    payload.extend(split_matrix(group,i,j))
    for k in range(width):
        for base in range(0,size,block):
            for offset in range(stride):
                value=values[base+k*stride+offset]
                payload.append(int(value<0))
                payload.extend(abs(value).to_bytes(word,"little"))
    result=subprocess.run([str(helper)],input=payload,capture_output=True,timeout=120,check=False)
    require(result.returncode==0,f"native split exit {result.returncode}: {result.stderr[:200]}")
    output=result.stdout
    require(len(output)==2*size*(word+2),"native split output size")
    children=[]
    cursor=0
    for child in range(2):
        target=[0]*size
        for k in range(width):
            for base in range(0,size,block):
                for offset in range(stride):
                    sign=output[cursor]
                    require(sign in (0,1),"native sign")
                    value=int.from_bytes(output[cursor+1:cursor+word+2],"little")
                    target[base+k*stride+offset]=-value if sign else value
                    cursor+=word+2
        children.append(psb.Controls(8,tuple(target),controls.scale*256))
    require(cursor==len(output),"native split complete")
    return tuple(children)
