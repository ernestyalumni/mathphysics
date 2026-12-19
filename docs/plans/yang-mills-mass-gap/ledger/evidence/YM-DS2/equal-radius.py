"""Refined equal-radius coefficient with the previous frozen checker."""
from fractions import Fraction as F
import bound
import weights

original_parameters=bound.parameters

def refined(beta):
    lam,A,M,osc,s,C=original_parameters(beta)
    exp=1+osc+osc**2
    eq=F(13,96)*beta+(F(25,384)+F(5,288)+F(1,768))*beta**3
    C_eq=beta*s*A+F(5,3)*beta**3*eq*exp
    assert C_eq<C and 2*C_eq<1
    return lam,A,eq,osc,s,C_eq

bound.parameters=refined
weights.parameters=refined

def main():
    codes="0000:0 0000:1 0000:2 0000:3 1100:0 1100:2 1010:2 1010:3 0110:1 1001:3 0101:1 0011:1 1011:1 0111:0 1111:2".split()
    w4={(tuple(map(int,p[:4])),int(p[-1])) for p in codes}
    ids,rows,start=bound.gauge_geometry("W4F",w4)
    for beta in map(F,(".3162",".317",".318",".32")):
        lam,A,eq,osc,s,C=refined(beta)
        w=weights.generation(beta,rows,start)
        print("candidate weights",float(beta),",".join(bound.text(k)+"="+str(v) for k,v in zip(ids,w)),flush=True)
        alpha,i,_=bound.calc(beta,rows,w)
        print("W4F",float(beta),"L_*",float(eq),"C_eq",float(C),"exact_upper",alpha,
              "alpha",float(alpha),"worst",bound.text(ids[i]),"passes",alpha<1,flush=True)

if __name__=="__main__":
    main()
