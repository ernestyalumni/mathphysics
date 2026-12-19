"""Tangential coefficient substitution; candidate generation and exact checker unchanged."""
from fractions import Fraction as F
import bound
import weights

original=bound.parameters

def tangential(beta):
    lam,A,M,osc,s,C=original(beta)
    exp=1+osc+osc**2
    Lt=F(11,96)*beta+(F(25,768)+F(5,576)+F(1,1536))*beta**3
    C_t=beta*s*A+F(5,3)*beta**3*Lt*exp
    assert C_t<C and 2*C_t<1
    return lam,A,Lt,osc,s,C_t

bound.parameters=tangential
weights.parameters=tangential

def main():
    codes="0000:0 0000:1 0000:2 0000:3 1100:0 1100:2 1010:2 1010:3 0110:1 1001:3 0101:1 0011:1 1011:1 0111:0 1111:2".split()
    w4={(tuple(map(int,p[:4])),int(p[-1])) for p in codes}
    ids,rows,start=bound.gauge_geometry("W4F",w4)
    for beta in map(F,(".3162",".3163",".3164",".3165",".317")):
        lam,A,Lt,osc,s,C=tangential(beta)
        w=weights.generation(beta,rows,start)
        print("candidate weights",float(beta),",".join(bound.text(k)+"="+str(v) for k,v in zip(ids,w)),flush=True)
        alpha,i,_=bound.calc(beta,rows,w)
        print("W4F",float(beta),"L_t",float(Lt),"C_t",float(C),"exact_upper",alpha,
              "alpha",float(alpha),"worst",bound.text(ids[i]),"passes",alpha<1,flush=True)

if __name__=="__main__":
    main()
