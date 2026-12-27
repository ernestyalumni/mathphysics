# YM-GLUE6k. An analytic obstruction to the two-site framed shell test

## Result

For the SU(2) Wilson kernel of GLUE6h (1) at \(\beta=11949/5000\) and cell widths \(s=2\), a reachable child mask satisfies
\[
 \tanh(\Delta/4)\ \ge\ A(\beta)^3[1-A(4\beta)^2]
       > (9/20)^3\,13/49 > 1/55.                               \tag{1}
\]
Here \(A(r)\) is the mean axial coordinate on the unit quaternion sphere with tilt \(r\). Thus the uniform \(1/16\) log cross-ratio test fails, even allowing changes only on the inherited source shell. The proof integrates out four chosen boundary links against independent Haar to test a pointwise inequality. No truncation, sampling, numerical denominator or assumption on typical exteriors enters.

## Labels

**Conjectured** pending independent paper review. Finite analytic calculation on the ordinary Wilson kernel. The conclusion concerns a sufficient uniform input. Other cell sizes, weighted propagation, the actual exterior under the Wilson law and the continuum question remain separate.

## Evidence

I checked the local kernel, masks and constants in GLUE6h at 57f45f1c2 and the spherical tilt series in GLUE6e. The argument below includes the needed comparisons.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 57f45f1c2:"$N/YM-GLUE6h-framed-shells.md" | head -113
sed -n '70,80p' "$N/YM-GLUE6e-site-posterior.md"
~~~

### 1. Reachability

Coordinates in order are \(t,x,u,v\) with positive unit steps denoted by the same letters in sums of sites. Each cell of index \(j\) has sites \(2j+\{0,1\}^4\). Use any sufficiently large regular torus, for example at least 32 cells per axis. Place the initial pinned time band at **cell** time 2 by translation. Choose the following successive source centers in cell coordinates with the last two components zero.
\[
 (2,1),\ (1,2),\ (0,2),\ (-1,2),\ (-2,1),\ (-1,0),\ C=(0,0).
\]
Consecutive maximum distances are one and all nonconsecutive distances are at least two. Only the first center lies in the initial band. Thus each next center was free in the current box before that box was pinned, as required by GLUE6h (4). A test on slice cell time 13 stays outside every box, so no distance stop intervenes. One can increase the time period arbitrarily and put the test still farther out.

At the final call \(Q=(1,0,0,0)\) is pinned by the first box, \(Y=(1,-1,0,0)\) is free since its distance to every preceding center is at least two, and the parent \((-1,0,0,0)\) pins every neighbor at cell time zero. In particular at site time one the source is on the parent's upper outer layer. The argument needs just this local configuration. Additional cells can remain free.

### 2. A product reference on two arguments

Write \(K\) for the GLUE6h integral of the Wilson factors touching at least one hidden link, with outermost anchors removed from the free buffer to form the separator. Keep all common pins equal to the identity. The full geometric box has sites in \([-2,3]^4\). Put
\[
 h=(2,-1,1,1),\quad b=h-t+x=(1,0,1,1),\qquad
 X=U_x(h),\quad T=U_t(h).
\]
Both \(X,T\) are hidden links in \(Y\). The only varying source link is \(D=U_t(b)\) in \(C\), on the inherited separator. The varying current separator links are
\[
 S=U_t(h-x),\quad V=U_x(h+t),\qquad
 L_{k,+}=U_k(h+t),\quad L_{k,-}=U_k(h+t-k)
                 \quad(k=u,v).
\]
They all belong to \(Y\), with anchor \(x=-2\) or \(t=3\). All other source and separator links are identity. Give \(D\) and the six separator variables independent Haar reference measures and weight by \(K\), normalizing once. Denote the full separator argument by \(J=(S,V,L)\).

This auxiliary joint law tests the supremum in GLUE6h (2). It need not be the actual marginal in the surrounding torus. If the log cross ratio is at most \(\Delta\), every two rows of the conditional law of \(J\) given \(D\) have variation distance at most \(\epsilon=\tanh(\Delta/4)\) by GLUE6h §2. The same holds in the reverse direction since the bound is symmetric. This use of independent references is valid precisely because the proposed bound is pointwise on the four arguments with a common pin configuration.

For clarity, let \(B\) take a centered function of \(J\) to its conditional expectation given \(D\). Its adjoint is reverse conditional expectation. Each map contracts oscillation according to \(\operatorname{osc}(Bf)\le\epsilon\operatorname{osc}f\). The joint kernel is positive continuous on compact spaces and its marginals are bounded away from zero. Thus \(B\) is compact on the centered probability \(L^2\) spaces and maps into continuous functions. If its norm is nonzero, a top eigenfunction of \(B^*B\) has a continuous nonconstant version, so its eigenvalue is at most \(\epsilon^2\) by oscillation. In particular \(\|B\|\le\epsilon\). Applying the bound to each real coordinate and then Cauchy gives, for any unit quaternion function \(F(J)\),
\[
 E[(D-ED)\cdot(F-EF)]\le
 \epsilon\sqrt{(1-|ED|^2)(1-|EF|^2)}\le\epsilon.               \tag{2}
\]

### 3. The three surviving factors

Use oriented squares \(U_i(a)U_j(a+i)U_i(a+j)^{-1}U_j(a)^{-1}\) and their real parts. The following checks refer only to squares in \(K\).

* For \(D\), the neighbors at site time one in the relevant squares are fixed. At time two the forward partner anchors are \(b+t\) and \(b+t-k\) for \(k=x,u,v\). All are in pinned \(Q\) except \(b+t-x=h\). Hence \(D\) occurs only in the \(xt\) square at \(h-t\), giving \(\operatorname{Re}(D X^{-1})\).
* Each \(L_{k,\pm}\) at time three occurs only in its backward time square. All other squares through it have anchors at time at least three, outside the hidden set. These four distinct squares are exactly the \(tu,tv\) squares through \(T\). Each integrates to the constant \(Z(\beta)=\int e^{\beta\operatorname{Re} q}\,dq\) by Haar invariance, even conditional on all other links. This step uses the upper transverse corner of \(Y\), so both backward transverse partners of the top links are on the free separator.
* The same sole backward time incidence for \(V\) gives the \(xt\) square at \(h\), with \(U_t(h+x)=1\) in \(Q\). Its real part is \(\operatorname{Re}(X V^{-1}T^{-1})\). The only square through \(S\) reaching a hidden anchor is the positive \(x\) square at \(h-x\), giving \(\operatorname{Re}(T S^{-1})\) since the two other links there are fixed on the shell. All other anchors for squares through \(S\) have \(x\le-2\).

These exhaust the six squares through \(T\). Thus given the remaining hidden links including \(X\), after the four \(L\) integrations the dependence on \(D,T,S,V\) is proportional to
\[
 \exp\!\left\{\beta\left[D\cdot X + T\cdot S
                              + V\cdot(T^{-1}X)\right]\right\}. \tag{3}
\]
Here \(q\cdot r=\operatorname{Re}(q r^{-1})\). Integrating \(D,S,V\) gives three constant factors and leaves \(T\) uniform. Given \(X,T\), these three variables are independent spherical tilts. In particular with \(F=SV\) in this order and \(a=A(\beta)\),
\[
 E[D\mid X,T]=aX,\qquad E[SV\mid X,T]=a^2 T(T^{-1}X)=a^2X.
\]
Conditional independence and the unit norm of \(X\) give the exact left side of (2) as
\[
                         a^3(1-|EX|^2).                          \tag{4}
\]
This argument preserves the endpoint frames. Replacing \(SV\) by \(VS\) or by separate traces would lose the cancellation.

### 4. A bound independent of the remaining integral

Two of the six squares through \(X\) have disappeared in (3) after integration. Conditional on the other remaining hidden links, the law of \(X\) has tilt length at most \(4\beta\) by the triangle inequality on the remaining unit staples. Thus \(|EX|\le A(4\beta)\) by monotonicity, since \(A'=(\log Z)''\) is a positive variance.

Here are rational controls on both axial means. For \(r>0\) the series
\[
 Z(r)=\sum_{j\ge0}\frac{(r^2/4)^j}{j!(j+1)!}
\]
gives \(A(r)/r=E[1/(4+2j)]\) with normalized summand weights, and \(2Ej=r A(r)\). Jensen yields \(A(r)(4+r A(r))\ge r\). At \(r=\beta\), substituting \(9/20\) gives a strictly smaller left side than \(r\). Also the series gives \(Z''+3Z'/r=Z\), hence \(1-A(r)^2-3A(r)/r=A'(r)>0\). At \(r=4\beta<48/5\), even replacing \(r\) by \(48/5\) makes this expression negative at \(A=6/7\). Thus \(A(\beta)>9/20\) and \(A(4\beta)<6/7\). Equations (2)–(4) now give (1). In particular \(\Delta>4/55>1/16\). All estimates use exact integration or rational comparisons.

## Not done / not checked

**GAP:** this does not exclude an improved estimate using the specific outside weight, suppression on later path steps, a different cell width, or the physical mass gap. The path realizes a mask in a supremum recursion. It makes no probability claim about the occurrence of an exact pin assignment under the full law. No measurement or independent audit is claimed.

## Resume here

Check the path and the six incidences of \(T\) first. Redo the \(S,V\) product with reversed square orientations as a convention check. For a larger cell test, track which transverse plaquettes would remain on a longer hidden path. The one-layer Haar removals in §3 do not automatically extend.
