# YM-R138 | Exact interval certificate design

## Decision and predictions

Use exact rational arithmetic to verify the inequalities in the proposed sharp envelope. No lattice observations or fitted parameters enter. The predicted threshold variable is the unique root in \((0,1/4)\) of
\[
 L(w)=3b(w),\quad L(w)=-\log w,\qquad
 b(w)=\frac{(1+w)(1+w^2)}{w(1-w)}\log(1+w)+\frac{w(1+w)}{1-w}L(w).
\]
Expect a positive left-minus-right difference at \(3063/100000\) and a negative one at \(3066/100000\). Expect \(593/10000<\phi(w_*)<596/10000\), where \(\phi(w)=2\log(1+w)-\log(1+w^2)\).

For an integer theorem set
\[
 u=61/2000,\quad W=153/5000,\quad M=2048,\quad
 A=3488/1000,\quad D=591/10000,\quad C=169/10.
\]
Expect \(D>1/17,\ D<\phi(u),\ CD<1,\ A<L(u)\), and
\[
 3b(W)/M<\log(W/u),\quad 3b(W)(1+1/M)<A,\quad
 A+(u+u^2)(1+L(u)-A)<\log(2C).
\]

Use two rational enclosures independently. The first uses \(\log x=2\operatorname{atanh}((x-1)/(x+1))\) with a geometric tail bound for \(x\ge1\). The second uses the trapezoid upper sum and midpoint lower sum for the integral of \(1/x\), splitting off powers of two first. Reverse bounds for inverses. Require strictly positive lower bounds for every gap, and intersecting intervals between methods. If any fails, report the exact failing quantity and adjust only with an explicit new forecast. These calculations certify constants alone. The envelope, the sharpness construction and the Wilson application still require separate reasoning and independent review.
