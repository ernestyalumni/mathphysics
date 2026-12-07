from pathlib import Path
from decimal import Decimal
import numpy as np,sys
from collections import defaultdict
bins,means,results=map(Path,sys.argv[1:])
vec={}
for line in results.read_text().splitlines():
    terms=line.split()
    if terms[0]=='beta': beta=terms[1]
    if terms[0]=='frozen': vec[beta]=np.array(terms[3:7],float)
aver={}
for line in means.read_text().splitlines():
    seed,block,count,*fields=line.split()
    aver[int(seed),int(block)]=np.array(fields,float)/int(count)
cos=np.array([[1 if t==0 else (-1)**k if t==8 else 2*np.cos(np.pi*k*t/8) for t in range(9)] for k in range(9)])
stats=defaultdict(list)
for line in bins.read_text().splitlines():
    beta,seed,block,count,*fields=line.split()
    seed,block,count=map(int,(seed,block,count))
    if seed%2:continue
    sign=np.sign(np.outer(vec[beta],vec[beta])); i,j=np.triu_indices(4)
    unit=np.array([10.**Decimal(x).as_tuple().exponent/2/count for x in fields]).reshape(10,9).T
    vals=np.array(fields,float).reshape(10,9).T/count
    m=aver[seed,block]
    for direction in (-1,0,1):
        corr=np.zeros((9,4,4))
        shifted=vals.copy()
        weights=np.array([1.,-1,1,-1])
        shifted[1:5]+=0.99*direction*weights[:,None]*sign[i,j][None,:]*unit[1:5]
        corr[:,i,j]=shifted;corr[:,j,i]=shifted
        spec=(cos@corr.reshape(9,16)).reshape(9,4,4)
        spec[0]-=16*np.outer(m,m)
        eig=np.linalg.eigvalsh(spec)[:,0]
        stats[beta,direction].append(eig)
for key,rows in stats.items():
    a=np.array(rows)
    print(key,'bins',len(a),'failing bins',np.sum(a.min(axis=1)<=0),'global minimum',a.min(),'by frequency',a.min(axis=0))
