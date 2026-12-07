"""Independent centered covariance replay, with a directed decimal-cell check."""
from pathlib import Path
import re
import sys
import numpy as np

V = np.array([-0.0045446272046650235,0.1428564777598028,-0.4706939946221983,0.8706425997803182])
LEVEL = np.array([0.,0.,0.,1.])
TESTS = [('learned-q.5-s1',V,.5,1),('learned-q.75-s1',V,.75,1),
         ('level16-q.5-s1',LEVEL,.5,1),('level16-q.5-s2',LEVEL,.5,2)]


def main(directory, integer_log):
    records=Path(integer_log).read_text().splitlines()
    checks=0
    errors=[]
    for path in sorted(Path(directory).glob('t-32x16-*-plaq.tsv')):
        match=[i for i,line in enumerate(records) if line.startswith(path.name+' SHA256 ')]
        if not match: continue
        a=np.loadtxt(path)
        cycles=len(a)//4
        a=a[:4*cycles].reshape(cycles,4,17)
        assert np.all(a[:,:,0]==np.arange(4))
        vals=a[:,:,1:].astype(np.longdouble)
        for j,(label,v,q,s) in enumerate(TESTS):
            # Work around the cancellation among distinct smearings explicitly.
            centered=vals-vals.mean(axis=2,keepdims=True)
            x=np.einsum('bct,c->bt',centered,v.astype(np.longdouble))
            cov=[np.mean(x*np.roll(x,-t,axis=1)) for t in range(s,s+4)]
            four=q*cov[0]-(2*q+1)*cov[1]+(q+2)*cov[2]-cov[3]
            row=records[match[0]+1+j]
            assert row.strip().startswith(label+' mean ')
            target=float(re.search(r' mean (\S+)',row)[1])
            err=abs(float(four)-target)
            tol=8e-13*abs(target)+5e-21
            assert err<tol,(path.name,label,err,tol)
            errors.append(err)
            checks+=1
    assert checks==32
    print('independent centered covariance replay:',checks,'stream contrasts; largest absolute deviation',f'{max(errors):.4e}')


if __name__=='__main__':
    main(*sys.argv[1:])
