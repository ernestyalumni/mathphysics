# YM-R114r. Independent derivation

Recorded after reading the Result and the predecessors, before reading the proof in YM-R114.

Fix the transverse sides. For a nonzero ordinary trace of positive powers, put
$H_e(x,y)=\log A_e(x,y)/(xy)$. Each $H_e$ is nonincreasing in each side.
Indeed, in one slice $A(s)^{1/s}$ is the $\ell^s$ norm of the eigenvalues
listed with multiplicity. The norm decreases with $s$, as follows by normalizing
$\sum\lambda_i^s=1$ and comparing terms at the larger exponent.
The ordinary log-convexity of $A$ also follows from Hölder. Exchange of the
two plane sides gives the same comparisons in the second direction.

Write $B=(n,2n)$, $B_j=2^j B$, $d=2n^2$, $h=p_1(F_0;B)$. In
`YMR107.area_law_at` use the identically zero reference function,
$k=0$, $q=12h/5$ and $v=F_0(B)$. Both functions satisfy `TwoDir`, and
$0\le h\le\kappa\le1/19$. Hence
$H_0(B_j)\ge (F_0(B)-17h/25)/d$. For any fixed $(x,y)$ choose $j$ so
$B_j$ dominates it coordinatewise. Then $H_0(x,y)\ge H_0(B_j)$.
For $(x,y)\ge B$, also $H_1(x,y)\le H_1(B)$. Subtract to obtain
$U(x,y)/(xy)\ge[U(B)-17h/25]/d$, and interchange the axes.
This retains at least the dyadic coefficient everywhere in the two cones.

One can optimize even this uniform bound. Put $p=e^{-\kappa}$ and
$r=A_1(B)/A_0(B)<1$ by the seed floor. The trace square bound in sector one gives
$e^{-h}\ge D(r)=p(1+r)^2-r^2$. Since $e^{-h}\le1$, the seed obeys
$r\le r_*=(e^\kappa-1)/(1+\sqrt{1-(e^\kappa-1)^2})$, the smaller root
of $D(r)=1$. Now $-\log r-(17/25)h\ge -\log r+(17/25)\log D(r)$.
The last function decreases on $(0,r_*]$ since $D>0$, $rD'<D$
($D-rD'=p+(1-p)r^2$), and $17/25<1$. Its minimum is $-\log r_*$.
Equality holds for $A_0=1$, $A_1(x,y)=r_*^{xy/d}$, at every box in the
cones and for each allowed $\kappa$. Thus the coefficient $-\log(r_*)/d$
is sharp over ordinary traces at fixed total seed cost.

A positive weighted exponential sum as written in the Result need not be an
ordinary trace. In particular a constant in $(0,1)$ has negative doubling
cost and increasing normalized logarithm. Take $n=2$, $A_0=1+2^{-xy}$
and $A_1$ a very small positive constant. The vacuum is an ordinary trace,
the total seed cost is near $\log((1+2^{-8})^2/(1+2^{-16}))$ and increases
upon adding a sufficiently small constant. The seed floor holds for small
enough constant, but $U$ remains bounded on arbitrarily large planes.
Thus the claimed positive slope fails for the literal finite weighted sums,
even under the global sign. The finite constant can be made explicit.
