# YM-R552optc exact arithmetic review design (unrun)

Independent reducer input: integer R=14,15,16, the rational d0=381/500, and M=221/10,223/10,112/5, respectively. Define r=R-1, p(z)=z(R-z) on integers z=1,...,r, zero elsewhere; normalize its correlation a_j=sum p(z)p(z+j)/sum p(z)^2. Set delta=5/(R^2+1), c=a_1, C_d=product_mu a_|d_mu|, B=M delta, B_s=(1-c^s)/d0^s for s=1,...,4 and B_0=B. On e in {+-1}^4 define

    p_e=2^(-4) sum_(S subset of [4]) B_|S| product_(i in S) e_i.

Let T_0=1, T_1=d0, T_(j+1)=2d0 T_j-T_(j-1). For d in Z^4 let s be its number of odd coordinates and b_d=B_s product_mu T_|d_mu|. Define kappa=((sum p)^2/(r sum p^2))^4.

Decision rules (exact integer/rational arithmetic, no tolerance):
- All 48 p_e are nonnegative, and their masses at each R sum to B.
- All first-to-fourth distinct-sign products of the masses equal B_s. For every nonzero adjacent offset, b_d=1-C_d.
- For each R, all far offsets with each absolute coordinate <=r-1 satisfy b_d<=1-C_d. Sign and permutation symmetry allow canonical nondecreasing absolute coordinates. Outside this range C_d=0; a positive measure gives |b_d|<=B<1, covering every omitted offset without a finite-support restriction on G.
- The computed kappa agrees with the displayed exact expression kappa=[(5/6)R(R+1)/(R^2+1)]^4, and B/kappa<1 in all three cases.
- Report the exact B/kappa and minimum listed mass and finite far slack at each R, together with any violating index. In any positive claim, strict >0 of a margin kappa*g-B must be checked on the specified gate value; no actual-law g is supplied here.

Predictions fixed by the paper certificate: all comparisons pass, and at R=14 the threshold is less than 901/1000. The independent paper source audit should separately derive the weak-defect projector calculation and coefficient identity.

This is a review design; no code was executed, and no measured result is claimed. A source written independently by another model family is to be frozen before any numerical run; coordinate and register hardware only if needed. The symbolic proof in the note is the author's evidence pending that independent review.
