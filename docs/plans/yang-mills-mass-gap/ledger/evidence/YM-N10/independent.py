"""Independent NumPy calculation of the central free energy and its paired batch errors."""
from pathlib import Path
import sys
import numpy as np

Z = np.array([-.09, -.06, -.03, -.01, .01, .03, .06, .09])
BETA = 2.3898
BOUNDARIES = np.r_[Z[0], (Z[:-1]+Z[1:])/2, Z[-1]]
LABELS = ["g_int_z001","g_int_z003","g_int_z006","g_int_z009","L","P","I","L_minus_P","L_minus_I","minimum_ess_fraction"]

def statistics(node):
    # Axes are resample, node, and observable. Raw exponential moments precede squaring.
    plain, integ, left, right, left2, right2 = node.transpose(2,0,1)
    exact = np.log(left/right).sum(axis=1)
    w = np.diff(BOUNDARIES)
    trap_p = -BETA*(plain*w).sum(axis=1)
    trap_i = -BETA*(integ*w).sum(axis=1)
    ess = np.minimum(left**2/left2,right**2/right2).min(axis=1)
    return np.vstack([*(integ[:,j]+integ[:,7-j] for j in range(4,8)),exact,trap_p,trap_i,exact-trap_p,exact-trap_i,ess]).T

def analyze(b):
    means=b.mean(axis=2)
    node=means.mean(axis=1)
    base=statistics(node[None,:])[0]
    n=b.shape[2]
    var=np.zeros(len(base))
    for k,r in np.ndindex(8,2):
        tmp=np.tile(node[None,:],(n,1,1))
        tmp[:,k,:]+=(means[k,r]-b[k,r])/(2*(n-1))
        var+=(n-1)*statistics(tmp).var(axis=0)
    return base,np.sqrt(var)

def main():
    roots = [Path(i) for i in sys.argv[1:3]]
    b=np.empty((8,2,100,6))
    for k,r in np.ndindex(8,2):
        path=roots[int(r!=k%2)]/f"k{k}-r{r}.tsv"
        data=np.loadtxt(path,skiprows=2)
        assert data.shape==(1050000,3)
        assert np.array_equal(data[:,0],np.arange(len(data)))
        p,i=data[:,1],data[:,2]
        left=np.exp(BETA*(BOUNDARIES[k]-Z[k])*p)
        right=np.exp(BETA*(BOUNDARIES[k+1]-Z[k])*p)
        measurements=np.array([p,i,left,right,left**2,right**2])
        b[k,r]=measurements.reshape(6,100,10500).mean(axis=2).T
    v,se=analyze(b)
    v2,se2=analyze(b.reshape(8,2,50,2,6).mean(axis=3))
    assert np.max(np.abs(v-v2))<1e-11
    print("statistic\tvalue\tse_10500\tse_21000")
    for name,m,s,t in zip(LABELS,v,se,se2): print(f"{name}\t{m:.10f}\t{s:.10f}\t{t:.10f}")
if __name__=="__main__":
    main()
