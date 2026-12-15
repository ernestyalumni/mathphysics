# YM-R428b. Longer time in a fixed subspace

Use exact integer arithmetic in the degree-one isotropic harmonic O(3)
model. Divide every link weight by i0(beta), leaving f(t)=1+3 r t with
r=i1/i0. Choose exact r=p/q in {1/10,1/4,1/3,1/2}. Each corresponds
to a unique positive beta by strict monotonicity of the mean spin in a field.
Use L=2,4,8,16,32,64 and m=1,2. No fitted inputs. At r=1/2 the polynomial
changes sign, so use only even powers and singular values there.

The four real bond features are 1 and sqrt(3r) times each Cartesian component.
A local entry with no vector legs is 1. Two vector legs give r times their
Kronecker delta. Four give (3/5) r^2 times the sum of the three delta pairings.
Odd moments vanish. The periodic T_L has one tensor per site, horizontal
indices traced cyclically. Keep the coordinate space of the all-zero row
and the 3L rows with one vector index. Its compression is C. The all-zero
entry is a=1+3r^L. Each of three identical one-vector circulants has
diagonal r a and off-diagonal displacement d entry r^(1+d)+r^(1+L-d).
Require direct elementwise agreement on T_2,T_4. The retained spectral
maximum u is the larger of a and the circulant row sum. It includes a
positive uniform vector. Verify strict vacuum bias in magnitude by a nonzero
matrix element from a maximizing vector to its complement (allow a tie).
For L=2 the single-vector sector can already be complete, so report any
exception instead of assuming strictness.

For each cell output CSV with header p,q,L,m,S,A,B,X,scale. Let scale=q^(2m*(L+1)) * 5^(2m*L) * q^(2m*L).
All integers S,A,X are multiplied by scale, B by scale^2.
S=Tr(T_L^(2m))=Tr(T_(2m)^L), A=Tr(C^(2m)), B=Tr(C^(4m)), X=u^(2m).
Compute rotated moments from full two- and four-site transfers. Independently
reduce every row, using integer comparisons. Require S>=A>=X>0,
X^2<=B<=X*A, A^2<=(1+3L)*B. Test B(m=1)=A(m=2) after rescaling.
Let eta=S-A. Report delta=eta/S, lower=B/S^2 and
upper=(B+2 X eta+eta^2)/S^2, and at each L the exact period-two purity
S(m=2)/S(m=1)^2. Require containment. At L=2,4 check the period-four
interval too using actual eighth powers. A missing cell and a 1% change
in A(m=2) must be detected. Retain all verdicts.

Predict (P1) at r=1/10 L=4 the omitted fraction falls at m=2,
(P2) at r=1/2 L=32 at least 90% is missing at m=2,
(P3) at least one cell pair has a higher omitted fraction at m=2, and
(P4) at least one period-two purity interval is narrower than 1/100.
Report the sign count for the change in delta and interval width. These
are rational finite-model enclosures. No interval claim for the exponential
action, 4D Wilson model or physical mass gap.
